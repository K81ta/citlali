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

impl Config {
    pub(super) fn early_clip(&self, query: &Prepared) -> bool {
        // A joint representative cannot price the two clip openings or
        // the lost observations. Keep its full diagonal for competition
        // with affine and residual paths on the original reads.
        !self.neutral
            && query.joint_priority.is_none()
            && query.arm.chemistry != ChemistryComparison::Dna
            && self.isolated_errors != 0
            && query.bases().len() >= 100
    }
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
    pub(crate) intersected: bool,
    pub(crate) capped: bool,
    pub(crate) keyless: bool,
    pub(crate) repeat_count: usize,
    #[cfg(feature = "diagnostics")]
    pub(crate) words: [usize; 3],
    pub(crate) exhausted_cost: i32,
    pub(crate) residual: bool,
    pub(crate) winner: Option<(i64, Evidence)>,
}

pub(super) fn prefetch_window(reference: &CanonicalReference, start: i64, len: usize) {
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
pub(super) fn terminal_clip(query: &Prepared, ev: &Evidence) -> (i32, i8) {
    let mut best = (0, 0);
    let n = query.bases().len();
    let suffix = n - MAX_CLIP;
    let mut last = ev.mismatches[suffix / 64] >> (suffix % 64);
    if (n - 1) / 64 > suffix / 64 {
        last |= ev.mismatches[(n - 1) / 64] << (64 - suffix % 64);
    }
    let left = ev.mismatches[0] & ((1 << MAX_CLIP) - 1);
    let right = last.reverse_bits() >> (64 - MAX_CLIP);
    for (side, mut bits) in [left, right].into_iter().enumerate() {
        // Only a mismatch can increase the saving from a longer clip.
        let mut refunded = -super::residual::CLIP_OPEN;
        while bits != 0 {
            let offset = bits.trailing_zeros() as usize;
            bits &= bits - 1;
            let i = if side == 0 { offset } else { n - 1 - offset };
            refunded += i32::from(query.penalties()[i]);
            let k = (offset + 1) as i8;
            let gain = refunded - 2 * i32::from(k);
            if gain > best.0 {
                best = (gain, if side == 0 { k } else { -k });
            }
        }
    }
    best
}

fn high_residual(query: &Prepared, evidence: &Evidence, trim: i8, config: Config) -> bool {
    let n = query.bases().len();
    let lo = usize::from(trim.max(0) as u8);
    let hi = n - usize::from((-trim).max(0) as u8);
    let mut errors = 0;
    let mut last = None;
    for (block, &bits) in evidence.mismatches[..n.div_ceil(64)].iter().enumerate() {
        let mut mask = bits;
        while mask != 0 {
            let i = block * 64 + mask.trailing_zeros() as usize;
            mask &= mask - 1;
            if i < lo || i >= hi || query.quality()[i] < config.high_q {
                continue;
            }
            errors += 1;
            if errors > config.isolated_errors
                || i == 0
                || i + 1 == n
                || last.is_some_and(|j| i - j < 8)
            {
                return true;
            }
            last = Some(i);
        }
    }
    false
}

fn verification_limit(best: Option<i32>, second: Option<i32>, query: &Prepared, clip: bool) -> u32 {
    let (Some(first), Some(next)) = (best, second) else {
        return u32::MAX;
    };
    if query.joint_priority.is_some() {
        return u32::MAX;
    }
    let mut limit = next.unsigned_abs();
    if let Some(slack) = query.pair_slack {
        limit = limit.max(first.unsigned_abs().saturating_add(slack));
    } else if query.arm.chemistry == ChemistryComparison::Dna {
        limit = limit.max(first.unsigned_abs().saturating_add(DNA_PAIR_SLACK as u32));
    }
    if clip {
        limit.saturating_add(6 * MAX_CLIP as u32)
    } else {
        limit
    }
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
        let priority = match &query.joint_priority {
            Some(p) => &p[..query.bases().len()],
            None if neutral => query.penalties(),
            None => query.quality(),
        };
        self.keys.prepare(query.arm, query.bases(), priority);
        if neutral {
            self.keys.neutral_weights(query);
        }
        // Joint priorities are signed off again with the physical path
        // recurrence. Their independent weights can also reject an
        // inadmissible representative-only stop here.
        self.schedule.prepare(
            self.keys.items(),
            (!neutral && query.joint_priority.is_none()).then(|| query.penalties()),
        );
    }

    fn step(
        &mut self,
        index: &MethIndex,
        reference: &CanonicalReference,
        query: &Prepared,
        cursor: &mut crate::search::ContigCursor<'_>,
        incumbent: Option<i32>,
        config: Config,
    ) -> crate::search::Result<Option<Decision>> {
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
                if let Some(i) = self.keys.next(query.arm) {
                    h.key = i;
                    index.prefetch_dir(self.keys.items()[i].permuted());
                    Stage::ResolveDir
                } else {
                    h.finished_keys = true;
                    // Decide already finishes a complete arm at its last key.
                    debug_assert!(!h.complete);
                    // A separated mate can bound these runs once both
                    // searches are visible. Preserve its entire probe budget.
                    if !query.defer_repeats {
                        h.rescue = self.repeats.rescue(
                            index,
                            config.probe_budget,
                            config.candidate_cap,
                            add,
                        )?;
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
                }
                if range.is_empty() {
                    self.keys.mark(h.key, Status::BrokenZeroHits);
                    Stage::Decide
                } else if range.len() > config.repeat_cap
                    || (used != 0 && range.len() > config.candidate_cap - used)
                {
                    // Preserve room for a later, rarer run. A partially
                    // inserted bucket would end the entire arm as overflow.
                    self.keys.deferred.push((h.key, range.clone()));
                    self.repeats.consider(TagRun {
                        range,
                        read_offset: key.start(),
                    });
                    self.keys.mark(h.key, Status::CappedRepeat);
                    Stage::Decide
                } else {
                    #[cfg(feature = "diagnostics")]
                    {
                        self.occurrences[1] += range.len();
                    }
                    for i in range {
                        add(index.projected_at(i, key.start())?);
                    }
                    Stage::Verify
                }
            }
            Stage::Verify => {
                for candidate in self.table.pending() {
                    // The second-best score suffices for a single arm. DNA
                    // pairing also needs the near-best coordinate list.
                    let clip = config.early_clip(query);
                    let limit = verification_limit(h.best, h.second, query, clip);
                    match query.verify_with_cursor(
                        reference,
                        candidate.projected_start,
                        limit,
                        cursor,
                    ) {
                        Outcome::OutsideContig => candidate.state = State::OutsideContig,
                        Outcome::OverLimit => {
                            candidate.state = State::Pruned;
                            // Preserve the coordinate and its best possible net
                            // score even after the maximum early-clip refund.
                            let refund = if clip { 6 * MAX_CLIP as u32 } else { 0 };
                            candidate.score = -(limit.saturating_sub(refund) as i32);
                        }
                        Outcome::Complete(evidence) => {
                            let (gain, trim) = if clip && evidence.cost > 8 {
                                terminal_clip(query, &evidence)
                            } else {
                                (0, 0)
                            };
                            candidate.trim = trim;
                            let score = gain - evidence.cost as i32;
                            candidate.score = score;
                            candidate.state = State::Scored;
                            if h.best.is_none_or(|best| score > best) {
                                self.winner = Some((candidate.projected_start, evidence));
                                h.second = h.best;
                                h.best = Some(score);
                                h.high_residual = high_residual(query, &evidence, trim, config);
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
                let loss = self.schedule.update(self.keys.items(), h.key, config.model);
                let capped = self.table.unresolved || self.repeats.rarest_count() != 0;
                let prior = incumbent;
                let best = h.best.max(prior);
                let second = if h.best > prior {
                    h.second.max(prior)
                } else {
                    h.best
                };
                // A poor alignment on a losing arm does not invalidate the
                // incumbent. A tied or close hit still blocks certification.
                let mut certificate = config.model.decide(
                    loss,
                    best,
                    second,
                    (h.best >= prior && h.high_residual)
                        || h.rescue.uncertain
                        || (config.isolated_errors != 0 && loss <= 8),
                    self.table.unresolved,
                );
                // Keep probing through the one-edit margin when a capped
                // repeat could still be resolved by independent keys.
                let joint = query.joint_priority.is_some();
                if certificate.certified && (capped || joint) && self.keys.has_pending() {
                    certificate.certified = best.is_some_and(|score| {
                        i64::from(score) - certificate.gapped_or_split
                            >= i64::from(config.model.threshold.max(if joint { 18 } else { 16 }))
                    });
                }
                if certificate.certified
                    || h.finished_keys
                    || self.table.unresolved
                    || (h.complete && !self.keys.has_pending())
                {
                    // A discovered rival may still tie via a deletion.
                    if self.table.len() > 1
                        && best.is_some_and(|s| super::banded_sw::competitive(0, s))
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
                    return Ok(Some(Decision {
                        residual: h.high_residual,
                        winner: self.winner,
                        capped,
                        keyless: self.keys.items().is_empty(),
                        repeat_count: self.repeats.rarest_count(),
                        #[cfg(feature = "diagnostics")]
                        words: [probed, self.occurrences[0], self.occurrences[1]],
                        intersected: h.rescue.uncertain && self.repeats.has_pair(),
                        exhausted_cost: if self.table.unresolved { 0 } else { loss },
                        certificate,
                        rescue: h.rescue,
                        overflow: self.table.unresolved,
                    }));
                }
                Stage::IssueDir
            }
        };
        Ok(None)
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
        incumbents: &[Option<i32>],
        config: Config,
        mut emit: impl FnMut(usize, &Table, Decision, &Keys),
    ) -> crate::search::Result<()> {
        assert!(config.candidate_cap > 0);
        assert!(incumbents.is_empty() || incumbents.len() == reads.len());
        // Every possible penalized score must fit the compact candidate.
        const { assert!(super::MAX_BASES <= i32::MAX as usize / 255) };
        assert!(reads.iter().all(|r| r.arm.space() == search.space()));
        let mut next = reads.len().min(RING_SLOTS);
        for (i, read) in reads[..next].iter().enumerate() {
            self.slots[i].reset(i, read, config.neutral);
        }
        let mut cursor = crate::search::ContigCursor::new(reference);
        let mut remaining = reads.len();
        while remaining > 0 {
            for slot in &mut self.slots[..reads.len().min(RING_SLOTS)] {
                let i = slot.header.read;
                let Some(query) = reads.get(i) else { continue };
                let incumbent = incumbents.get(i).copied().flatten();
                if let Some(decision) =
                    slot.step(search, reference, query, &mut cursor, incumbent, config)?
                {
                    emit(i, &slot.table, decision, &slot.keys);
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
        // A retry has at most two reads. Larger batches only need the
        // additional heaps while searching, never during placement.
        for slot in self.slots.iter_mut().take(reads.len()).skip(2) {
            *slot = Slot::default();
        }
        Ok(())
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

#[cfg(test)]
#[test]
fn sparse_clip_refunds_match_both_terminal_scans() {
    use super::{Arm, GenomicOrientation, MAX_BASES};
    let mut seed = 5231_u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 32) as u8
    };
    for n in 100..=MAX_BASES {
        let quality: Vec<_> = (0..n).map(|_| next() % 41).collect();
        let arm = Arm {
            orientation: GenomicOrientation::Forward,
            chemistry: ChemistryComparison::C2T,
        };
        let penalties = std::array::from_fn(|i| (i / 5 + 2).min(8) as u8);
        let query = Prepared::new(arm, &vec![b'C'; n], &quality, &penalties);
        for density in [0, 1, 15, 64, 128, 255] {
            let mut ev = Evidence::default();
            for i in 0..n {
                if next() < density {
                    ev.mismatches[i / 64] |= 1 << (i % 64);
                }
            }
            let mut best = (0, 0);
            for suffix in [false, true] {
                let mut gain = -super::residual::CLIP_OPEN;
                for k in 1..=MAX_CLIP {
                    let i = if suffix { n - k } else { k - 1 };
                    gain -= 2;
                    if ev.mismatches[i / 64] & (1 << (i % 64)) != 0 {
                        gain += i32::from(query.penalties()[i]);
                    }
                    if gain > best.0 {
                        best = (gain, if suffix { -(k as i8) } else { k as i8 });
                    }
                }
            }
            assert_eq!(terminal_clip(&query, &ev), best);
        }
    }
}

#[test]
fn paired_verification_retains_competitive_nonleaders_and_clip_refunds() {
    use super::{Arm, GenomicOrientation};
    let mut read = Prepared::new(
        Arm {
            orientation: GenomicOrientation::Forward,
            chemistry: ChemistryComparison::C2T,
        },
        &[b'A'; 100],
        &[40; 100],
        &super::pipeline::COSTS,
    );
    read.pair_slack = Some(64);
    for (first, next, want) in [(0, 0, 64), (-8, -12, 72), (-8, -90, 90)] {
        for clip in [false, true] {
            let refund = if clip { 6 * MAX_CLIP as u32 } else { 0 };
            assert_eq!(
                verification_limit(Some(first), Some(next), &read, clip),
                want + refund
            );
        }
    }
    assert_eq!(verification_limit(Some(0), None, &read, true), u32::MAX);
}
