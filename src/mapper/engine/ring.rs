use super::candidates::{Repeats, Rescue, State, Table};
use super::certificate::{Certificate, Model, Schedule};
use super::keys::{Keys, Status};
use super::verify::{Evidence, Outcome, Prepared};
use super::ChemistryComparison;
use crate::reference::CanonicalReference;
use crate::search::meth::{MethIndex, TagRun};
use crate::search::SearchIndex;
use std::ops::Range;

pub(crate) const RING_SLOTS: usize = 64;
/// A mate can make an otherwise lower-ranking DNA copy concordant.
pub(super) const DNA_PAIR_SLACK: i32 = 16;

#[derive(Clone, Copy)]
pub(crate) struct Config {
    pub(crate) model: Model,
    pub(crate) repeat_cap: usize,
    pub(crate) probe_budget: usize,
    pub(crate) candidate_cap: usize,
    pub(crate) high_q: u8,
    pub(crate) neutral: bool,
    pub(crate) isolated_errors: usize,
}

#[derive(Default)]
enum Stage {
    #[default]
    IssueDir,
    ResolveDir,
    ResolveTag,
    Verify,
    Decide,
}

#[repr(align(64))]
#[derive(Default)]
struct Header {
    stage: Stage,
    read: usize,
    key: usize,
    bucket: Range<usize>,
    best: Option<i32>,
    second: Option<i32>,
    high_residual: bool,
    complete: bool,
    finished_keys: bool,
    rescue: Rescue,
}

#[derive(Default)]
struct Slot {
    header: Header,
    keys: Keys,
    schedule: Schedule,
    table: Table,
    repeats: Repeats,
    winner: Option<(i64, Evidence)>,
    #[cfg(feature = "diagnostics")]
    occurrences: [usize; 2],
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Decision {
    pub(crate) certificate: Certificate,
    pub(crate) rescue: Rescue,
    pub(crate) overflow: bool,
    pub(crate) tied: bool,
    pub(crate) intersected: bool,
    pub(crate) capped: bool,
    pub(crate) repeat_count: usize,
    #[cfg(feature = "diagnostics")]
    pub(crate) words: [usize; 3],
    pub(crate) exhausted_cost: i32,
    pub(crate) residual: bool,
    pub(crate) winner: Option<(i64, Evidence)>,
}

fn prefetch_window(reference: &CanonicalReference, start: i64, len: usize) {
    if let Ok(start) = u64::try_from(start) {
        for delta in (0..len).step_by(128) {
            reference.prefetch(start + delta as u64);
        }
        reference.prefetch(start + len as u64 - 1);
    }
}

// Score short terminal clips before opening affine alignment. A tail
// long enough to support another origin still needs the split resolver.
const MAX_CLIP: usize = super::residual::MIN_LOCAL_ARM - 1;
fn terminal_clip(query: &Prepared, ev: &Evidence) -> (i32, i8) {
    let mut best = (0, 0);
    let n = query.bases().len();
    for side in 0..2 {
        let mut gain = -super::residual::CLIP_OPEN;
        for offset in 0..MAX_CLIP {
            let i = if side == 0 { offset } else { n - 1 - offset };
            gain -= 2;
            if ev.mismatches[i / 64] & (1 << (i % 64)) != 0 {
                gain += i32::from(query.penalties()[i]);
                if gain > best.0 {
                    let k = (offset + 1) as i8;
                    let trim = if side == 0 { k } else { -k };
                    best = (gain, trim);
                }
            }
        }
    }
    best
}

impl Slot {
    fn reset(&mut self, read: usize, query: &Prepared, neutral: bool) {
        self.header = Header {
            read,
            ..Header::default()
        };
        self.table.clear();
        self.winner = None;
        #[cfg(feature = "diagnostics")]
        {
            self.occurrences = [0; 2];
        }
        self.repeats = Repeats::default();
        self.keys.prepare(query.arm, query.bases(), query.quality());
        self.schedule.prepare(
            self.keys.items(),
            &query.disruption_penalties(neutral)[..query.bases().len()],
        );
    }

    fn step(
        &mut self,
        index: &MethIndex,
        reference: &CanonicalReference,
        query: &Prepared,
        incumbent: Option<(i32, ChemistryComparison)>,
        config: Config,
    ) -> Option<Decision> {
        let h = &mut self.header;
        let len = query.bases().len();
        let used = self.table.len();
        let mut add = |start| {
            if self.table.insert(start, query.arm, config.candidate_cap) {
                prefetch_window(reference, start, len);
            }
        };
        h.stage = match h.stage {
            Stage::IssueDir => {
                if let Some(i) = self.keys.next(query.arm, len) {
                    h.key = i;
                    index.prefetch_dir(self.keys.items()[i].permuted());
                    Stage::ResolveDir
                } else {
                    h.finished_keys = true;
                    if !h.complete {
                        h.rescue = self.repeats.rescue(
                            index,
                            config.probe_budget,
                            config.candidate_cap,
                            add,
                        );
                    }
                    Stage::Verify
                }
            }
            Stage::ResolveDir => {
                h.bucket = index.bucket_range(self.keys.items()[h.key].permuted());
                index.prefetch_bucket(&h.bucket);
                Stage::ResolveTag
            }
            Stage::ResolveTag => {
                let key = self.keys.items()[h.key];
                let range = index.isolate_tag_range(h.bucket.clone(), index.tag(key.permuted()));
                #[cfg(feature = "diagnostics")]
                {
                    self.occurrences[0] += range.len();
                    if range.len() <= config.repeat_cap {
                        self.occurrences[1] += range.len();
                    }
                }
                if range.is_empty() {
                    self.keys.mark(h.key, Status::BrokenZeroHits);
                    Stage::Decide
                } else if range.len() > config.repeat_cap
                    || (used != 0 && range.len() > config.candidate_cap - used)
                {
                    // Preserve room for a later, rarer run. A partially
                    // inserted bucket would end the entire arm as overflow.
                    self.repeats.consider(TagRun {
                        range,
                        read_offset: key.start(),
                    });
                    self.keys.mark(h.key, Status::CappedRepeat);
                    Stage::Decide
                } else {
                    for coordinate in index.iter_coords(range) {
                        add(coordinate as i64 - key.start() as i64);
                    }
                    Stage::Verify
                }
            }
            Stage::Verify => {
                for candidate in self.table.pending() {
                    // The second-best score suffices for a single arm. DNA
                    // pairing also needs the near-best coordinate list.
                    let clip = !config.neutral
                        && query.arm.chemistry != super::ChemistryComparison::Dna
                        && config.isolated_errors != 0
                        && len >= 100;
                    let limit = h
                        .second
                        .map_or(u32::MAX, |s| config.model.perfect_score.abs_diff(s));
                    let limit = if clip {
                        limit.saturating_add(6 * MAX_CLIP as u32)
                    } else if query.arm.chemistry == ChemistryComparison::Dna
                        && let Some(best) = h.best
                    {
                        limit.max(
                            config
                                .model
                                .perfect_score
                                .abs_diff(best)
                                .saturating_add(DNA_PAIR_SLACK as u32),
                        )
                    } else {
                        limit
                    };
                    match query.verify(reference, candidate.projected_start, limit) {
                        Outcome::OutsideContig => candidate.state = State::OutsideContig,
                        Outcome::OverLimit => candidate.state = State::Pruned,
                        Outcome::Complete(evidence) => {
                            let (gain, trim) = if clip && evidence.cost > 8 {
                                terminal_clip(query, &evidence)
                            } else {
                                (0, 0)
                            };
                            candidate.trim = trim;
                            let score = config.model.perfect_score - evidence.cost as i32 + gain;
                            candidate.score = score;
                            candidate.state = State::Scored;
                            if h.best.is_none_or(|best| score > best) {
                                self.winner = Some((candidate.projected_start, evidence));
                                h.second = h.best;
                                h.best = Some(score);
                                let mut errors = 0;
                                let mut last = None;
                                h.high_residual =
                                    query.quality().iter().enumerate().any(|(i, &q)| {
                                        if i < usize::from(trim.max(0) as u8)
                                            || i >= len - usize::from((-trim).max(0) as u8)
                                            || q < config.high_q
                                            || evidence.mismatches[i / 64] & (1 << (i % 64)) == 0
                                        {
                                            return false;
                                        }
                                        errors += 1;
                                        let adjacent = last.is_some_and(|j| i - j < 8);
                                        last = Some(i);
                                        errors > config.isolated_errors
                                            || adjacent
                                            || i == 0
                                            || i + 1 == len
                                    });
                            } else if h.second.is_none_or(|second| score > second) {
                                h.second = Some(score);
                            }
                        }
                    }
                }
                if !h.finished_keys {
                    if self.table.unresolved {
                        self.keys.mark(h.key, Status::CappedRepeat);
                    } else {
                        self.keys.mark(h.key, Status::ExaminedComplete);
                        h.complete = true;
                    }
                }
                Stage::Decide
            }
            Stage::Decide => {
                let losses = self.schedule.losses(self.keys.items(), config.model);
                let capped = self.table.unresolved || self.repeats.rarest_count() != 0;
                let prior = incumbent.map(|(score, _)| score);
                let cross_chemistry = config.neutral
                    && incumbent.is_some_and(|(_, chemistry)| query.arm.chemistry != chemistry);
                let best = h.best.max(prior);
                let second = if h.best > prior {
                    h.second.max(prior)
                } else {
                    h.best
                };
                // A poor alignment on a losing arm does not invalidate the
                // incumbent. A tied or close hit still blocks certification.
                let mut certificate = config.model.decide(
                    losses,
                    best,
                    second,
                    (h.best >= prior && h.high_residual)
                        || h.rescue.uncertain
                        || (config.isolated_errors != 0 && losses.1 <= 8)
                        || (cross_chemistry && losses.1 < 24),
                    self.table.unresolved,
                );
                // Keep probing through the one-edit margin when a capped
                // repeat could still be resolved by independent keys.
                if certificate.certified && capped && self.keys.has_pending() {
                    certificate.certified = best.is_some_and(|score| {
                        i64::from(score) - certificate.gapped_or_split
                            >= i64::from(config.model.threshold.max(16))
                    });
                }
                if certificate.certified || h.finished_keys || self.table.unresolved {
                    // A key proof can stop probing, but does not bound a
                    // gapped path through an already discovered coordinate.
                    // Leave that competition to the pipeline, including
                    // candidates pruned by the ungapped score limit.
                    if self.table.len() != 0
                        && best.is_some_and(|s| {
                            super::banded_sw::competitive(
                                config.model.perfect_score,
                                s,
                                config.model.threshold as i32,
                            )
                        })
                    {
                        certificate.certified = false;
                    }
                    #[cfg(feature = "diagnostics")]
                    let probed = self
                        .keys
                        .items()
                        .iter()
                        .filter(|k| k.status != Status::Pending)
                        .count();
                    return Some(Decision {
                        residual: h.high_residual,
                        winner: self.winner,
                        capped,
                        repeat_count: self.repeats.rarest_count(),
                        #[cfg(feature = "diagnostics")]
                        words: [probed, self.occurrences[0], self.occurrences[1]],
                        intersected: h.rescue.uncertain && self.repeats.has_pair(),
                        exhausted_cost: if self.table.unresolved { 0 } else { losses.1 },
                        certificate,
                        rescue: h.rescue,
                        overflow: self.table.unresolved,
                        tied: h.best.is_some() && h.best == h.second,
                    });
                }
                Stage::IssueDir
            }
        };
        None
    }
}

/// Per-worker hot state. Immutable read profiles live with the caller.
/// Each visit issues one dependency stage before rotating to the next arm.
pub(crate) struct Ring {
    slots: [Slot; RING_SLOTS],
}

impl Default for Ring {
    fn default() -> Self {
        Self {
            slots: std::array::from_fn(|_| Slot::default()),
        }
    }
}

impl Ring {
    pub(super) fn heap_bytes(&self) -> usize {
        self.slots
            .iter()
            .map(|s| s.keys.heap_bytes() + s.table.heap_bytes())
            .sum()
    }

    pub(crate) fn run(
        &mut self,
        search: &SearchIndex,
        reference: &CanonicalReference,
        reads: &[Prepared],
        incumbents: &[Option<(i32, ChemistryComparison)>],
        config: Config,
        mut emit: impl FnMut(usize, &Table, Decision, &[super::keys::Key]),
    ) {
        assert!(config.candidate_cap > 0);
        assert!(incumbents.is_empty() || incumbents.len() == reads.len());
        // Every possible penalized score must fit the compact candidate.
        assert!(config.model.perfect_score >= i32::MIN + super::MAX_BASES as i32 * 255);
        assert!(reads.iter().all(|r| r.arm.space() == search.space()));
        let mut next = reads.len().min(RING_SLOTS);
        for (i, read) in reads[..next].iter().enumerate() {
            self.slots[i].reset(i, read, config.neutral);
        }
        let mut remaining = reads.len();
        while remaining > 0 {
            for slot in &mut self.slots[..reads.len().min(RING_SLOTS)] {
                let i = slot.header.read;
                let Some(query) = reads.get(i) else { continue };
                let incumbent = incumbents.get(i).copied().flatten();
                if let Some(decision) = slot.step(search, reference, query, incumbent, config) {
                    emit(i, &slot.table, decision, slot.keys.items());
                    remaining -= 1;
                    if let Some(new_read) = reads.get(next) {
                        slot.reset(next, new_read, config.neutral);
                        next += 1;
                    } else {
                        slot.header.read = reads.len();
                    }
                }
            }
        }
    }
}

#[cfg(test)]
#[test]
fn hot_state_fits_per_worker() {
    use super::keys::Key;
    eprintln!(
        "header {} B, key {} B, slot {} B, ring {} B",
        size_of::<Header>(),
        size_of::<Key>(),
        size_of::<Slot>(),
        size_of::<Ring>()
    );
    assert_eq!(size_of::<Header>(), 64);
    assert_eq!(size_of::<Key>(), 8);
    assert_eq!(align_of::<Slot>(), 64);
    assert!(size_of::<Ring>() < 100_000);
}
