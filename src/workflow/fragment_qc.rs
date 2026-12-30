//! Placement confidence and unresolved paired spans before duplicate grouping.
use crate::fragment_record::{FragmentRecord, GenomicOrientation, MappingState};
use crate::input::ReadRole;
use crate::report::{FRAGMENT_MAPQ_BINS, OUTER_5P_BINS, OUTER_5P_BIN_WIDTH};
use crate::runtime::memory::{btree_bytes, MemoryAccount, MemoryError};

use std::collections::BTreeMap;

pub(super) struct Counts {
    pub(super) resolved: BTreeMap<u64, u64>,
    pub(super) insert_sizes: BTreeMap<u64, u64>,
    pub(super) mapq: Vec<u64>,
    pub(super) spans: Option<Vec<u64>>,
}

impl Counts {
    pub(super) fn new(paired: bool) -> Self {
        Self {
            resolved: BTreeMap::new(),
            insert_sizes: BTreeMap::new(),
            mapq: vec![0; FRAGMENT_MAPQ_BINS],
            spans: paired.then(|| vec![0; OUTER_5P_BINS]),
        }
    }

    pub(super) fn admit(&self, bins: &Bins, credit: &mut MemoryAccount) -> Result<(), MemoryError> {
        let Some(bp) = bins.length else { return Ok(()) };
        let projected = |map: &BTreeMap<u64, u64>, add: bool| {
            btree_bytes::<u64, u64>(map.len() + usize::from(add && !map.contains_key(&bp)))
        };
        credit.ensure(
            projected(&self.insert_sizes, true)
                .saturating_add(projected(&self.resolved, bins.resolved)),
        )
    }

    pub(super) fn add(&mut self, bins: Bins) {
        if let Some(score) = bins.mapq {
            self.mapq[usize::from(score)] += 1;
        }
        if let Some(bp) = bins.length {
            if bins.resolved {
                *self.resolved.entry(bp).or_default() += 1;
            } else if let Some(counts) = &mut self.spans {
                counts[usize::from(span_bin(bp))] += 1;
            }
            *self.insert_sizes.entry(bp).or_default() += 1;
        }
    }
}

#[derive(Default)]
pub(super) struct Bins {
    mapq: Option<u8>,
    length: Option<u64>,
    resolved: bool,
}

impl Bins {
    pub(super) fn prepare(
        record: &FragmentRecord<impl std::ops::Deref<Target = [u8]>>,
    ) -> Result<Self, String> {
        if record.state() == MappingState::Unmapped {
            return Ok(Self::default());
        }
        if usize::from(record.mapq) >= FRAGMENT_MAPQ_BINS {
            return Err(format!(
                "fragment {} has MAPQ {} outside 0..={}",
                record.ordinal,
                record.mapq,
                FRAGMENT_MAPQ_BINS - 1
            ));
        }
        Ok(Self {
            mapq: Some(record.mapq),
            length: record
                .physical
                .fragment_length
                .or_else(|| outer_span(record)),
            resolved: record.physical.fragment_length.is_some(),
        })
    }
}

fn span_bin(bp: u64) -> u8 {
    ((bp - 1) / OUTER_5P_BIN_WIDTH as u64).min((OUTER_5P_BINS - 1) as u64) as u8
}

fn outer_span(record: &FragmentRecord<impl std::ops::Deref<Target = [u8]>>) -> Option<u64> {
    let [source] = record.sources.as_slice() else {
        return None;
    };
    if record.r2.is_none()
        || record.physical.fragment_length.is_some()
        || record.equal_best_distinct_identity
        || source.tied
    {
        return None;
    }
    let [left, right] = match source.orientation {
        GenomicOrientation::Forward => [ReadRole::R1, ReadRole::R2],
        GenomicOrientation::Reverse => [ReadRole::R2, ReadRole::R1],
    };
    let single_piece = |role| {
        let mut pieces = source.mate_alignments(role);
        let piece = pieces.next()?;
        pieces.next().is_none().then_some(piece)
    };
    if single_piece(left)?.last()?.reference_end() > single_piece(right)?.first()?.reference_start {
        return None;
    }
    let start = record.molecule_endpoint(left)?.unclipped_5p;
    let end = record.molecule_endpoint(right)?.unclipped_5p;
    (start < end).then(|| end.abs_diff(start))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment_record::{
        AlignedInterval, AlignedOp, AlignedSource, ChemistryComparison, RawTemplateRead,
    };

    fn aligned(pos: u64, starts: [Option<u32>; 2]) -> AlignedInterval {
        AlignedInterval {
            op: AlignedOp::Match { certain: true },
            length: 5,
            read_start: starts,
            reference_start: pos,
        }
    }

    fn pair() -> FragmentRecord {
        let read = RawTemplateRead {
            sequence: vec![b'A'; 20],
            quality: vec![b'I'; 20],
            template_end: 20,
        };
        FragmentRecord {
            ordinal: 7,
            qname: b"pair".to_vec(),
            r1: read.clone(),
            r2: Some(read),
            physical: Default::default(),
            equal_best_distinct_identity: false,
            search_limited: true,
            mapq: 0,
            sources: vec![AlignedSource {
                contig_id: 0,
                orientation: GenomicOrientation::Forward,
                chemistry: ChemistryComparison::G2A,
                mapq: 37,
                tied: false,
                state_dependent: false,
                has_shared_coordinates: false,
                acceptance: None,
                intervals: vec![aligned(0, [Some(3), None]), aligned(5, [None, Some(6)])],
            }],
        }
    }

    #[test]
    fn failed_histogram_admission_and_retry_count_only_the_new_fragment() {
        let node = btree_bytes::<u64, u64>(1);
        let memory = crate::runtime::memory::MemoryBudget::new(4 * node).unwrap();
        let mut credit = MemoryAccount::new(&memory, 0);
        let mut counts = Counts::new(true);
        let bins = |length| {
            let mut record = pair();
            record.physical.fragment_length = Some(length);
            Bins::prepare(&record).unwrap()
        };
        for length in 20..25 {
            let next = bins(length);
            counts.admit(&next, &mut credit).unwrap();
            counts.add(next);
        }
        // The sixth distinct length grows both trees.
        let held = memory.reserve_now(node).unwrap();
        let next = bins(25);
        assert!(matches!(
            counts.admit(&next, &mut credit),
            Err(MemoryError::MemoryUnavailable { .. })
        ));
        assert_eq!(counts.mapq[0], 5);
        assert!(!counts.insert_sizes.contains_key(&25));
        assert!(!counts.resolved.contains_key(&25));
        drop(held);
        counts.admit(&next, &mut credit).unwrap();
        counts.add(next);
        assert_eq!(counts.mapq[0], 6);
        assert_eq!(counts.insert_sizes, counts.resolved);
        assert_eq!(counts.resolved.values().sum::<u64>(), 6);
    }

    #[test]
    fn mapped_scores_count_once_per_fragment_and_invalid_scores_fail() {
        let mut counts = Counts::new(true);
        let mut record = pair();
        counts.add(Bins::prepare(&record).unwrap());
        record.equal_best_distinct_identity = true;
        counts.add(Bins::prepare(&record).unwrap());
        record.equal_best_distinct_identity = false;
        record.mapq = 60;
        record.sources.push(record.sources[0].clone());
        counts.add(Bins::prepare(&record).unwrap());
        record.mapq = 61;
        assert!(Bins::prepare(&record).is_err());
        record.mapq = 255;
        assert!(Bins::prepare(&record).is_err());
        record.sources.clear();
        counts.add(Bins::prepare(&record).unwrap());
        assert_eq!(counts.mapq.len(), 61);
        assert_eq!(counts.mapq.iter().sum::<u64>(), 3);
        assert_eq!((counts.mapq[0], counts.mapq[60]), (2, 1));
        let spans = counts.spans.unwrap();
        assert_eq!(spans.len(), 101);
        assert_eq!(spans.iter().sum::<u64>(), 1);
        assert_eq!(spans[1], 1);

        let mut single = pair();
        single.r2 = None;
        single.sources[0].intervals.pop();
        single.mapq = 19;
        let mut counts = Counts::new(false);
        counts.add(Bins::prepare(&single).unwrap());
        assert_eq!(counts.mapq[19], 1);
        assert!(counts.spans.is_none());
    }

    #[test]
    fn touching_mates_use_unclipped_ends_in_both_orientations() {
        let mut record = pair();
        // The aligned intervals meet at 5, but the raw ends are -3 and 12.
        assert_eq!(outer_span(&record), Some(15));
        record.sources[0].orientation = GenomicOrientation::Reverse;
        for interval in &mut record.sources[0].intervals {
            interval.read_start.swap(0, 1);
        }
        assert_eq!(outer_span(&record), Some(15));
        record.sources[0].intervals[1].reference_start = 1 << 40;
        assert_eq!(
            Bins::prepare(&record).unwrap().length.map(span_bin),
            Some(100)
        );
    }

    #[test]
    fn insert_sizes_preserve_exact_spans_and_never_double_count() {
        let mut counts = Counts::new(true);
        let mut record = pair();
        counts.add(Bins::prepare(&record).unwrap());
        record.sources[0].intervals[1].reference_start += 1;
        counts.add(Bins::prepare(&record).unwrap());
        record.physical.fragment_length = Some(15);
        counts.add(Bins::prepare(&record).unwrap());
        record.sources.clear();
        counts.add(Bins::prepare(&record).unwrap());
        assert_eq!(counts.insert_sizes, BTreeMap::from([(15, 2), (16, 1)]));
        assert_eq!(counts.resolved, BTreeMap::from([(15, 1)]));
        assert_eq!(counts.spans.unwrap()[1], 2);
    }

    #[test]
    fn worker_cycles_reserve_both_mates_before_resizing() {
        let record = pair();
        let base = 4096;
        let bytes = base + 40 * size_of::<[u64; 7]>();
        let budget = crate::runtime::memory::MemoryBudget::new(bytes).unwrap();
        let mut credit = MemoryAccount::new(&budget, 0);
        let mut qc = crate::report::ReadQc::default();
        assert!(qc.observe(&record, &mut credit, base + 1).is_err());
        assert_eq!(qc.heap_bytes(), 0);
        qc.observe(&record, &mut credit, base).unwrap();
        assert_eq!(budget.snapshot().current_bytes, base + qc.heap_bytes());
        assert_eq!(budget.snapshot().current_bytes, bytes);
    }

    #[test]
    fn histogram_growth_charges_distinct_keys_before_insertion() {
        let limit = btree_bytes::<u64, u64>(11) + btree_bytes::<u64, u64>(1);
        let budget = crate::runtime::memory::MemoryBudget::new(limit).unwrap();
        let mut credit = MemoryAccount::new(&budget, 0);
        let mut counts = Counts::new(true);
        for bp in (1..=15).chain([1, 15]) {
            let bins = Bins {
                length: Some(bp),
                resolved: bp == 1,
                ..Default::default()
            };
            counts.admit(&bins, &mut credit).unwrap();
            counts.add(bins);
            assert_eq!(
                budget.snapshot().current_bytes,
                btree_bytes::<u64, u64>(counts.insert_sizes.len())
                    + btree_bytes::<u64, u64>(counts.resolved.len())
            );
        }
        assert!(counts
            .admit(
                &Bins {
                    length: Some(16),
                    ..Default::default()
                },
                &mut credit
            )
            .is_err());
        assert_eq!(counts.insert_sizes.len(), 15);
    }

    #[test]
    fn span_bins_include_their_upper_boundary_and_saturate() {
        assert_eq!(
            [1, 10, 11, 20, 21, 990, 991, 1000, 1001, u64::MAX].map(span_bin),
            [0, 0, 1, 1, 2, 98, 99, 99, 100, 100]
        );
    }

    #[test]
    fn spans_require_unresolved_untied_disjoint_inward_pairs() {
        let excluded = |change: fn(&mut FragmentRecord)| {
            let mut record = pair();
            change(&mut record);
            assert_eq!(outer_span(&record), None);
        };
        excluded(|r| r.physical.fragment_length = Some(15));
        excluded(|r| r.equal_best_distinct_identity = true);
        excluded(|r| r.sources[0].tied = true);
        excluded(|r| r.r2 = None);
        excluded(|r| r.sources[0].intervals.truncate(1));
        excluded(|r| r.sources[0].intervals[1].reference_start = 4);
        excluded(|r| {
            r.sources[0].intervals[0].read_start = [None, Some(6)];
            r.sources[0].intervals[1].read_start = [Some(3), None];
        });
        excluded(|r| {
            let mut other = r.sources[0].clone();
            other.contig_id = 1;
            r.sources.push(other);
        });
    }

    #[test]
    fn deletion_before_the_other_mate_does_not_extend_the_first_piece() {
        let mut record = pair();
        let source = &mut record.sources[0];
        source.intervals[1].reference_start = 7;
        source.intervals.insert(
            1,
            AlignedInterval {
                op: AlignedOp::Deletion,
                length: 2,
                read_start: [None; 2],
                reference_start: 5,
            },
        );
        let mut pieces = source.mate_alignments(ReadRole::R1);
        assert_eq!(pieces.next(), Some(&source.intervals[..1]));
        assert_eq!(pieces.next(), None);
    }

    #[test]
    fn internal_deletions_preserve_a_piece_but_raw_or_reference_gaps_split_it() {
        let mut record = pair();
        record.sources[0].intervals = vec![
            aligned(0, [Some(3), None]),
            AlignedInterval {
                op: AlignedOp::Deletion,
                length: 2,
                read_start: [None; 2],
                reference_start: 5,
            },
            aligned(7, [Some(8), None]),
            aligned(15, [None, Some(6)]),
        ];
        assert_eq!(outer_span(&record), Some(25));
        record.sources[0].intervals[2].read_start[0] = Some(9);
        assert_eq!(outer_span(&record), None);
        record.sources[0].intervals[2].read_start[0] = Some(8);
        record.sources[0].intervals.remove(1);
        assert_eq!(outer_span(&record), None);
    }
}
