use super::candidates::{Repeats, Rescue, State, Table};
use super::certificate::{Certificate, Model, Schedule};
use super::keys::{Keys, Status};
use super::verify::{Evidence, Outcome, Prepared};
use crate::reference::CanonicalReference;
use crate::search::meth::{MethIndex, TagRun};
use crate::search::SearchIndex;
use std::ops::Range;

pub(crate) const RING_SLOTS: usize = 64;

#[derive(Clone, Copy)]
pub(crate) struct Config {
    pub(crate) model: Model,
    pub(crate) repeat_cap: usize,
    pub(crate) probe_budget: usize,
    pub(crate) candidate_cap: usize,
    pub(crate) high_q: u8,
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

impl Slot {
    fn reset(&mut self, read: usize, query: &Prepared) {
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
        self.schedule.prepare(self.keys.items(), query.penalties());
    }

    fn step(
        &mut self,
        index: &MethIndex,
        reference: &CanonicalReference,
        query: &Prepared,
        config: Config,
    ) -> Option<Decision> {
        let h = &mut self.header;
        let len = query.bases().len();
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
                } else if range.len() > config.repeat_cap {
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
                    // Worse than the current runner-up cannot change either rank.
                    let limit = h
                        .second
                        .map_or(u32::MAX, |s| config.model.perfect_score.abs_diff(s));
                    match query.verify(reference, candidate.projected_start, limit, true) {
                        Outcome::OutsideContig => candidate.state = State::OutsideContig,
                        Outcome::OverLimit => candidate.state = State::Pruned,
                        Outcome::Complete(evidence) => {
                            let score = config.model.perfect_score - evidence.cost as i32;
                            candidate.score = score;
                            candidate.state = State::Scored;
                            if h.best.is_none_or(|best| score > best) {
                                self.winner = Some((candidate.projected_start, evidence));
                                h.second = h.best;
                                h.best = Some(score);
                                h.high_residual =
                                    query.quality().iter().enumerate().any(|(i, &q)| {
                                        let bad =
                                            evidence.mismatches[i / 64] | evidence.veto[i / 64];
                                        q >= config.high_q && bad & (1 << (i % 64)) != 0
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
                let certificate = config.model.decide(
                    self.schedule.disjoint_cost(self.keys.items()),
                    h.best,
                    h.second,
                    h.high_residual || h.rescue.uncertain,
                    self.table.unresolved,
                );
                if certificate.certified || h.finished_keys || self.table.unresolved {
                    // An empty run cannot seed a candidate. Once the arm is done,
                    // its absence still proves an edit on any unvisited full diagonal.
                    let capped = self
                        .keys
                        .items()
                        .iter()
                        .any(|k| k.status == Status::CappedRepeat);
                    #[cfg(feature = "diagnostics")]
                    let mut probed = 0;
                    for i in 0..self.keys.items().len() {
                        let status = self.keys.items()[i].status;
                        #[cfg(feature = "diagnostics")]
                        if status != Status::Pending {
                            probed += 1;
                        }
                        if status == Status::BrokenZeroHits {
                            self.keys.mark(i, Status::ExaminedComplete);
                        }
                    }
                    return Some(Decision {
                        residual: h.high_residual,
                        winner: self.winner,
                        capped,
                        repeat_count: self.repeats.rarest_count(),
                        #[cfg(feature = "diagnostics")]
                        words: [probed, self.occurrences[0], self.occurrences[1]],
                        intersected: h.rescue.uncertain && self.repeats.has_pair(),
                        exhausted_cost: if self.table.unresolved {
                            0
                        } else {
                            self.schedule.disjoint_cost(self.keys.items())
                        },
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
    pub(crate) fn run(
        &mut self,
        search: &SearchIndex,
        reference: &CanonicalReference,
        reads: &[Prepared],
        config: Config,
        mut emit: impl FnMut(usize, &Table, Decision),
    ) {
        let index = search.meth().expect("Format-5 index required");
        assert!(config.candidate_cap > 0);
        // Every possible penalized score must fit the compact candidate.
        assert!(config.model.perfect_score >= i32::MIN + super::MAX_BASES as i32 * 255);
        assert!(reads.iter().all(|r| r.arm.space() == search.space()));
        let mut next = reads.len().min(RING_SLOTS);
        for (i, read) in reads[..next].iter().enumerate() {
            self.slots[i].reset(i, read);
        }
        let mut remaining = reads.len();
        while remaining > 0 {
            for slot in &mut self.slots[..reads.len().min(RING_SLOTS)] {
                let i = slot.header.read;
                let Some(query) = reads.get(i) else { continue };
                if let Some(decision) = slot.step(index, reference, query, config) {
                    emit(i, &slot.table, decision);
                    remaining -= 1;
                    if let Some(new_read) = reads.get(next) {
                        slot.reset(next, new_read);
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
