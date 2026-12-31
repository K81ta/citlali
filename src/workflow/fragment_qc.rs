//! Placement confidence and unresolved paired spans before duplicate grouping.
use crate::fragment_record::{FragmentRecord, GenomicOrientation, MappingState};
use crate::input::ReadRole;
use crate::report::{
    qc::{add, Counters},
    Histogram, MappingReport,
};
use crate::report::{FRAGMENT_MAPQ_BINS, OUTER_5P_BINS, OUTER_5P_BIN_WIDTH};
use crate::runtime::{
    external_sort::{ExternalSortConfig, SpillDiskTracker},
    memory::Capacity,
};

pub(super) struct Counts<'a> {
    lengths: Counters<'a, 2, 1>,
    mapq: Vec<u64>,
    spans: Option<Vec<u64>>,
}

impl<'a> Counts<'a> {
    pub(super) fn new(
        paired: bool,
        config: &ExternalSortConfig,
        memory: &Capacity,
        tracker: &'a SpillDiskTracker,
    ) -> Result<Self, String> {
        let fixed = FRAGMENT_MAPQ_BINS + usize::from(paired) * OUTER_5P_BINS;
        Ok(Self {
            lengths: Counters::new(config, &memory.after(fixed * size_of::<u64>())?, tracker)?,
            mapq: vec![0; FRAGMENT_MAPQ_BINS],
            spans: paired.then(|| vec![0; OUTER_5P_BINS]),
        })
    }
    pub(super) fn add(&mut self, bins: Bins) -> Result<(), String> {
        if let Some(score) = bins.mapq {
            add(&mut self.mapq[usize::from(score)], 1)?;
        }
        if let Some(bp) = bins.length {
            if !bins.resolved
                && let Some(counts) = &mut self.spans
            {
                add(&mut counts[usize::from(span_bin(bp))], 1)?;
            }
            self.lengths.observe(0, bp, [u64::from(bins.resolved), 1])?;
        }
        Ok(())
    }
    pub(super) fn finish(self, report: &mut MappingReport) -> Result<(), String> {
        let [rows] = self.lengths.finish()?;
        report.fragment_lengths = Histogram::new(rows.clone(), 0)?.into();
        report.insert_sizes = Histogram::new(rows, 1)?;
        report.fragment_mapq = self.mapq;
        report.outer_5p_spans = self.spans;
        Ok(())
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
    fn sparse_lengths_count_each_observation_once() {
        let (_dir, config, memory, tracker) = crate::report::qc::test_config();
        let mut counts = Counts::new(true, &config, &memory, &tracker).unwrap();
        for length in (20..25).chain([u64::MAX]) {
            let mut record = pair();
            record.physical.fragment_length = Some(length);
            counts.add(Bins::prepare(&record).unwrap()).unwrap();
        }
        assert_eq!(counts.mapq[0], 6);
        let [rows] = counts.lengths.finish().unwrap();
        let resolved = Histogram::new(rows.clone(), 0).unwrap();
        let all = Histogram::new(rows, 1).unwrap();
        assert_eq!(resolved, all);
        assert_eq!(resolved.get(&u64::MAX).unwrap(), Some(1));
        assert_eq!(
            crate::report::FragmentLengthReport::from(resolved).resolved,
            6
        );
    }

    #[test]
    fn mapped_scores_count_once_per_fragment_and_invalid_scores_fail() {
        let (_dir, config, memory, tracker) = crate::report::qc::test_config();
        let mut counts = Counts::new(true, &config, &memory, &tracker).unwrap();
        let mut record = pair();
        counts.add(Bins::prepare(&record).unwrap()).unwrap();
        record.equal_best_distinct_identity = true;
        counts.add(Bins::prepare(&record).unwrap()).unwrap();
        record.equal_best_distinct_identity = false;
        record.mapq = 60;
        record.sources.push(record.sources[0].clone());
        counts.add(Bins::prepare(&record).unwrap()).unwrap();
        record.mapq = 61;
        assert!(Bins::prepare(&record).is_err());
        record.mapq = 255;
        assert!(Bins::prepare(&record).is_err());
        record.sources.clear();
        counts.add(Bins::prepare(&record).unwrap()).unwrap();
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
        let mut counts = Counts::new(false, &config, &memory, &tracker).unwrap();
        counts.add(Bins::prepare(&single).unwrap()).unwrap();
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
        let (_dir, config, memory, tracker) = crate::report::qc::test_config();
        let mut counts = Counts::new(true, &config, &memory, &tracker).unwrap();
        let mut record = pair();
        counts.add(Bins::prepare(&record).unwrap()).unwrap();
        record.sources[0].intervals[1].reference_start += 1;
        counts.add(Bins::prepare(&record).unwrap()).unwrap();
        record.physical.fragment_length = Some(15);
        counts.add(Bins::prepare(&record).unwrap()).unwrap();
        record.sources.clear();
        counts.add(Bins::prepare(&record).unwrap()).unwrap();
        let [rows] = counts.lengths.finish().unwrap();
        assert_eq!(
            serde_json::to_value(Histogram::new(rows.clone(), 1).unwrap()).unwrap(),
            serde_json::json!({"15":2,"16":1})
        );
        assert_eq!(
            serde_json::to_value(Histogram::new(rows, 0).unwrap()).unwrap(),
            serde_json::json!({"15":1})
        );
        assert_eq!(counts.spans.unwrap()[1], 2);
    }

    #[test]
    fn dense_and_external_lengths_share_the_same_quartile_ranks() {
        let (_dir, config, memory, tracker) = crate::report::qc::test_config();
        let mut counts = Counts::new(true, &config, &memory, &tracker).unwrap();
        for bp in (1..=15000).rev().chain([1, 15000]) {
            counts
                .add(Bins {
                    length: Some(bp),
                    resolved: bp == 1 || bp > 10000,
                    ..Default::default()
                })
                .unwrap();
        }
        let [rows] = counts.lengths.finish().unwrap();
        let resolved =
            crate::report::FragmentLengthReport::from(Histogram::new(rows.clone(), 0).unwrap());
        assert_eq!(resolved.resolved, 5003);
        assert_eq!(resolved.median_bp, Some(12500));
        assert_eq!(resolved.histogram.get(&1).unwrap(), Some(2));
        let all = Histogram::new(rows, 1).unwrap();
        assert_eq!(all.get(&15000).unwrap(), Some(2));
        assert_eq!(all.get(&1234).unwrap(), Some(1));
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
