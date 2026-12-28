//! Project the selected placement onto the original FASTQ observations.
//! Reference offsets here are local to the contig. The search uses global offsets.
use super::{Arm, MethConversion};
use crate::fragment::FragmentEvidenceView;
use crate::fragment_record::{
    AlignedInterval, AlignedOp, AlignedSource, BaseAcceptance, CapturedFragmentRecord,
    ChemistryComparison, FragmentRecord, MIN_CORRESPONDENCE_QUALITY,
};
use crate::input::ReadRole;
use crate::mapper::finalizer::build_record_shell;
use crate::mapper::mapq::MapqEvidence;
#[cfg(any(test, feature = "diagnostics"))]
use crate::mapper::{
    finalizer::PlacementEvidence,
    mapq::{ComponentAssignment, ComponentAssignmentPiece, ComponentConfidence},
    model::SegmentTransitionKind,
};
use std::cmp::Ordering;
use std::ops::Range;

pub(crate) struct Hypothesis {
    pub(crate) score: i32,
    pub(crate) sources: Vec<AlignedSource>,
    /// Upper bounds on the whole score of unseen competitors that could
    /// move R1 and R2, respectively. A missing pair inherits the fragment
    /// bound. Splitting or joining sources never changes the mate order.
    pub(crate) unseen: Vec<Option<i32>>,
}

pub(crate) fn source(contig_id: u64, arm: Arm, intervals: Vec<AlignedInterval>) -> AlignedSource {
    AlignedSource {
        contig_id,
        orientation: arm.orientation,
        chemistry: match arm.conversion {
            MethConversion::C2T => ChemistryComparison::C2T,
            MethConversion::G2A => ChemistryComparison::G2A,
        },
        intervals,
        mapq: 0,
        tied: false,
        state_dependent: false,
        has_shared_coordinates: false,
        acceptance: None,
    }
}

fn identity(a: &AlignedSource, b: &AlignedSource) -> Ordering {
    let key = |i: &AlignedInterval| {
        let op = match i.op {
            AlignedOp::Match { .. } => 0,
            AlignedOp::Insertion => 1,
            AlignedOp::Deletion => 2,
        };
        (i.reference_start, i.read_start, op, i.length)
    };
    (a.contig_id, a.orientation, a.chemistry as u8)
        .cmp(&(b.contig_id, b.orientation, b.chemistry as u8))
        .then_with(|| a.intervals.iter().map(key).cmp(b.intervals.iter().map(key)))
}

fn compare(a: &Hypothesis, b: &Hypothesis) -> Ordering {
    b.score.cmp(&a.score).then_with(|| {
        a.sources
            .iter()
            .zip(&b.sources)
            .map(|(x, y)| identity(x, y))
            .find(|c| !c.is_eq())
            .unwrap_or_else(|| a.sources.len().cmp(&b.sources.len()))
    })
}

fn raw_at(source: &AlignedSource, run: &AlignedInterval, offset: u32) -> [Option<u32>; 2] {
    ReadRole::ALL.map(|role| {
        let start = run.read_start[role.index()]?;
        Some(if source.orientation.reverses(role) {
            start - offset
        } else {
            start + offset
        })
    })
}

/// Require the same raw observations, even when a competitor puts another
/// observation of the same nucleotide at this reference coordinate.
fn agrees(source: &AlignedSource, run: &AlignedInterval, offset: u32, rival: &Hypothesis) -> bool {
    let pos = run.reference_start + u64::from(offset);
    let raw = raw_at(source, run, offset);
    rival.sources.iter().any(|other| {
        source.contig_id == other.contig_id
            && source.orientation == other.orientation
            && source.chemistry == other.chemistry
            && other.intervals.iter().any(|i| {
                i.is_certain()
                    && (i.reference_start..i.reference_end()).contains(&pos)
                    && raw_at(other, i, (pos - i.reference_start) as u32) == raw
            })
    })
}

fn shared_ranges(
    source: &AlignedSource,
    close: &[Hypothesis],
    blocked: [bool; 2],
) -> Vec<Range<u64>> {
    let mut shared = Vec::<Range<u64>>::new();
    for run in source.intervals.iter().filter(|i| i.is_certain()) {
        if (0..2).any(|m| blocked[m] && run.read_start[m].is_some()) {
            continue;
        }
        for offset in 0..run.length {
            if close.iter().all(|r| agrees(source, run, offset, r)) {
                let pos = run.reference_start + u64::from(offset);
                if let Some(last) = shared.last_mut().filter(|r| r.end == pos) {
                    last.end += 1;
                } else {
                    shared.push(pos..pos + 1);
                }
            }
        }
    }
    shared
}

// The prototype uses six score units per twenty Phred. Keep the fixed-point
// diagnostic evidence and the MAPQ presented in BAM in the same units.
fn confidence(
    best: i32,
    runner: Option<i32>,
    bound: Option<i32>,
    atoms: u64,
    margin: i32,
    rivals: usize,
) -> MapqEvidence {
    let unit = ((20_u64 << 32) * 1000).div_ceil(4343 * margin as u64) as i64;
    let score = |n| i64::from(n) * unit;
    let mut evidence = MapqEvidence::new(
        score(best),
        runner.max(bound).map(score),
        atoms.min(60) as u8,
    );
    evidence.unresolved_competitor = bound.is_some_and(|n| best.saturating_sub(n) < margin);
    #[cfg(any(test, feature = "diagnostics"))]
    {
        evidence.physical_atoms = atoms;
        evidence.aligned_atoms = atoms;
        evidence.observed_competitors = rivals as u64;
    }
    #[cfg(not(any(test, feature = "diagnostics")))]
    let _ = rivals;
    evidence
}

fn aligned(source: &AlignedSource) -> u64 {
    source
        .intervals
        .iter()
        .filter(|i| i.is_match())
        .map(|i| u64::from(i.length))
        .sum()
}

#[cfg(any(test, feature = "diagnostics"))]
fn component(source: &AlignedSource, evidence: MapqEvidence) -> ComponentConfidence {
    let pieces = source
        .intervals
        .iter()
        .filter(|i| i.is_match())
        .map(|i| {
            let reference_range = i.reference_start..i.reference_end();
            let shared_reference_range = match &source.acceptance {
                Some(BaseAcceptance::Shared(ranges)) => ranges.iter().find_map(|r| {
                    let overlap =
                        r.start.max(reference_range.start)..r.end.min(reference_range.end);
                    (!overlap.is_empty()).then_some(overlap)
                }),
                _ => None,
            };
            ComponentAssignmentPiece {
                reference_range,
                shared_reference_range,
                raw_intervals: ReadRole::ALL.map(|role| {
                    let range = i.read_range(role, source.orientation.reverses(role))?;
                    Some(range.start as usize..range.end as usize)
                }),
            }
        })
        .collect();
    ComponentConfidence {
        assignment: ComponentAssignment {
            chemistry: source.chemistry,
            pieces,
        },
        evidence,
    }
}

/// Insertion shifts preserve the three-letter score as long as the incoming
/// and departing query bases are identical in that alphabet. Mark the full
/// range movable in either direction without altering the displayed CIGAR.
fn mask_insertions(record: &FragmentRecord, source: &mut AlignedSource) {
    if !source
        .intervals
        .iter()
        .any(|i| i.op == AlignedOp::Insertion)
    {
        return;
    }
    let mut columns = Vec::new();
    for run in &source.intervals {
        for offset in 0..run.length {
            columns.push(AlignedInterval {
                read_start: raw_at(source, run, offset),
                length: 1,
                reference_start: run.reference_start
                    + if run.op == AlignedOp::Insertion {
                        0
                    } else {
                        u64::from(offset)
                    },
                op: run.op,
            });
        }
    }
    let base = |column: &AlignedInterval| {
        ReadRole::ALL.into_iter().find_map(|role| {
            let offset = column.read_start[role.index()]?;
            let mut b = record.raw_read(role)?.sequence[offset as usize].to_ascii_uppercase();
            if source.orientation.reverses(role) {
                b = crate::output::complement_base(b);
            }
            Some(match (source.chemistry, b) {
                (ChemistryComparison::C2T, b'C') => b'T',
                (ChemistryComparison::G2A, b'G') => b'A',
                _ => b,
            })
        })
    };
    let mut i = 0;
    while i < columns.len() {
        if columns[i].op != AlignedOp::Insertion {
            i += 1;
            continue;
        }
        let start = i;
        while i < columns.len() && columns[i].op == AlignedOp::Insertion {
            i += 1;
        }
        let len = i - start;
        for j in (0..start).rev() {
            if !columns[j].is_match()
                || columns[j].reference_end() != columns[j + 1].reference_start
                || base(&columns[j]) != base(&columns[j + len])
            {
                break;
            }
            columns[j].op = AlignedOp::Match { certain: false };
        }
        for j in i..columns.len() {
            if !columns[j].is_match()
                || columns[j - 1].reference_end() != columns[j].reference_start
                || base(&columns[j]) != base(&columns[j - len])
            {
                break;
            }
            columns[j].op = AlignedOp::Match { certain: false };
        }
    }
    source.intervals.clear();
    for col in columns {
        if let Some(last) = source.intervals.last_mut()
            && last.op == col.op
            && last.reference_end() == col.reference_start
            && ReadRole::ALL.into_iter().all(|r| {
                let step = if source.orientation.reverses(r) {
                    -1
                } else {
                    1
                };
                last.read_start[r.index()].map(|x| i64::from(x) + step * i64::from(last.length))
                    == col.read_start[r.index()].map(i64::from)
            })
        {
            last.length += 1;
        } else {
            source.intervals.push(col);
        }
    }
}

pub(crate) fn capture(
    evidence: FragmentEvidenceView<'_, '_>,
    hypotheses: &mut [Hypothesis],
    unseen_bound: Option<i32>,
    margin: i32,
    uncertain_tail: bool,
) -> CapturedFragmentRecord {
    let mut record = build_record_shell(evidence);
    record.search_limited = unseen_bound.is_some();
    #[cfg(any(test, feature = "diagnostics"))]
    let mut diagnostics = PlacementEvidence {
        fragment: None,
        sources: Vec::new(),
        transitions: Vec::new(),
    };
    if let Some((best, rivals)) = hypotheses.split_first_mut() {
        // Only the winner needs a stable order. Leave competing placements
        // unsorted except for moving close ones to the front.
        if let Some((k, _)) = rivals
            .iter()
            .enumerate()
            .min_by(|(_, a), (_, b)| compare(a, b))
            && compare(&rivals[k], best).is_lt()
        {
            std::mem::swap(best, &mut rivals[k]);
        }
        let mut close = 0;
        let mut runner = None;
        let mut count = 0;
        for k in 0..rivals.len() {
            let other = &rivals[k];
            if best.sources.len() == other.sources.len()
                && best
                    .sources
                    .iter()
                    .zip(&other.sources)
                    .all(|(a, b)| identity(a, b).is_eq())
            {
                continue;
            }
            count += 1;
            runner = runner.max(Some(other.score));
            if best.score.saturating_sub(other.score) < margin {
                rivals.swap(k, close);
                close += 1;
            }
        }
        record.equal_best_distinct_identity = runner == Some(best.score);
        let ev = confidence(
            best.score,
            runner,
            // An unresolved clipped origin can change the fragment without
            // moving any base in the retained source.
            unseen_bound.max(uncertain_tail.then_some(best.score - 1)),
            best.sources.iter().map(aligned).sum(),
            margin,
            count,
        );
        record.mapq = ev.mapq(false, record.equal_best_distinct_identity);
        #[cfg(any(test, feature = "diagnostics"))]
        {
            diagnostics.fragment = Some(ev);
        }
        let per_mate = best.unseen.len() == 2;
        // Pair construction can truncate a Cartesian product independently
        // of either mate's search. A stronger fragment bound is then not
        // explained by the supplied component bounds and must cover both.
        let unscoped = unseen_bound > best.unseen.iter().copied().flatten().max();
        for mut selected in best.sources.drain(..) {
            let bounds = if unscoped {
                [unseen_bound; 2]
            } else if per_mate {
                ReadRole::ALL.map(|role| {
                    selected
                        .read_ranges(role)
                        .next()
                        .and(best.unseen[role.index()])
                })
            } else {
                [unseen_bound; 2]
            };
            let competitor = rivals
                .iter()
                .filter(|r| !r.sources.iter().any(|s| identity(&selected, s).is_eq()))
                .map(|r| r.score)
                .max();
            let bound = bounds[0].max(bounds[1]);
            record.search_limited |= bound.is_some();
            let support = confidence(
                best.score,
                competitor,
                bound,
                aligned(&selected),
                margin,
                count,
            );
            selected.tied = competitor == Some(best.score);
            selected.mapq = support.mapq(false, selected.tied);
            mask_insertions(&record, &mut selected);
            let blocked = bounds.map(|b| b.is_some_and(|s| best.score.saturating_sub(s) < margin));
            if blocked != [true, true] && support.support_cap >= MIN_CORRESPONDENCE_QUALITY {
                selected.acceptance = if close == 0 && blocked == [false, false] {
                    Some(BaseAcceptance::Unrivaled)
                } else {
                    let shared = shared_ranges(&selected, &rivals[..close], blocked);
                    selected.has_shared_coordinates = !shared.is_empty();
                    (!shared.is_empty()).then_some(BaseAcceptance::Shared(shared))
                };
            }
            #[cfg(any(test, feature = "diagnostics"))]
            diagnostics.sources.push(component(&selected, support));
            record.sources.push(selected);
        }
        #[cfg(any(test, feature = "diagnostics"))]
        for pair in record.sources.windows(2) {
            let same_mate = ReadRole::ALL
                .into_iter()
                .any(|role| pair.iter().all(|s| s.read_ranges(role).next().is_some()));
            diagnostics.transitions.push(if same_mate {
                SegmentTransitionKind::ObservedSplit
            } else {
                SegmentTransitionKind::UnobservedTransition
            });
        }
    }
    CapturedFragmentRecord::from_mapper(
        record,
        #[cfg(any(test, feature = "diagnostics"))]
        diagnostics,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
    use crate::fragment_record::{
        GenomicOrientation, MoleculeGroupingPolicy, MoleculeKey, MoleculeKeyDerivability,
    };
    use crate::input::{FastqInput, InputReader};

    const ARM: Arm = Arm {
        orientation: GenomicOrientation::Forward,
        conversion: MethConversion::C2T,
    };

    fn run(mut queries: Vec<Hypothesis>, unseen: Option<i32>) -> CapturedFragmentRecord {
        let dir = tempfile::tempdir().unwrap();
        let paths = ["r1", "r2"].map(|name| dir.path().join(name));
        for (path, seq) in paths.iter().zip([b"CTCT".repeat(20), b"CGGA".repeat(20)]) {
            std::fs::write(
                path,
                [b"@pair\n".as_slice(), &seq, b"\n+\n", &[b'I'; 80], b"\n"].concat(),
            )
            .unwrap();
        }
        let batch = InputReader::new(vec![FastqInput::paired(&paths[0], &paths[1])], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
            .with_primer_lengths([3, 3])
            .interpret(raw);
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        capture(evidence, &mut queries, unseen, 6, false)
    }

    fn interval(position: u64, a: Option<u32>, b: Option<u32>, length: u32) -> AlignedInterval {
        AlignedInterval {
            op: AlignedOp::Match { certain: true },
            length,
            read_start: [a, b],
            reference_start: position,
        }
    }
    fn pair(x: u64, y: u64) -> Hypothesis {
        Hypothesis {
            score: 300,
            sources: vec![source(
                0,
                ARM,
                vec![
                    interval(x, Some(3), None, 77),
                    interval(y, None, Some(79), 77),
                ],
            )],
            unseen: vec![],
        }
    }

    #[test]
    fn raw_and_physical_ends_survive_trim_and_capture() {
        let captured = run(vec![pair(103, 200)], None);
        let record = captured.as_record();
        assert_eq!(record.validate(), Ok(()));
        assert_eq!(record.validate_bases(), Ok(()));
        assert_eq!(record.r1.sequence, b"CTCT".repeat(20));
        assert_eq!(record.r2.as_ref().unwrap().sequence, b"CGGA".repeat(20));
        assert_eq!(record.r1.quality, [b'I'; 80]);
        assert_eq!(record.r2.as_ref().unwrap().quality, [b'I'; 80]);
        assert_eq!(record.certain_coordinate(ReadRole::R1, 2), None);
        assert_eq!(record.certain_coordinate(ReadRole::R1, 3), Some(103));
        assert_eq!(record.certain_coordinate(ReadRole::R2, 3), Some(276));
        let MoleculeKeyDerivability::Complete(MoleculeKey::Pair([left, right])) =
            record.molecule_key(MoleculeGroupingPolicy::Coordinate)
        else {
            panic!("missing pair key")
        };
        assert_eq!((left.unclipped_5p, right.unclipped_5p), (100, 280));
        assert_eq!((record.mapq, record.sources[0].mapq), (60, 60));
        assert_eq!(captured.evidence().sources[0].evidence.aligned_atoms, 154);
    }

    #[test]
    fn all_close_placements_must_agree_on_raw_coordinate_and_chemistry() {
        let a = run(vec![pair(100, 800), pair(100, 300)], None).into_record();
        let b = run(vec![pair(100, 300), pair(100, 800)], None).into_record();
        assert_eq!(a, b);
        assert!(a.equal_best_distinct_identity && a.sources[0].tied);
        assert_eq!(a.mapq, 0);
        assert!(a.sources[0].accepts(100));
        assert!(!a.sources[0].accepts(300));
        for change in 0..3 {
            let mut third = pair(100, 900);
            third.score -= 5;
            match change {
                0 => third.sources[0].chemistry = ChemistryComparison::G2A,
                1 => third.sources[0].orientation = GenomicOrientation::Reverse,
                _ => third.sources[0].intervals[0].reference_start += 1,
            }
            let a = run(vec![pair(100, 300), pair(100, 800), third], None).into_record();
            assert!(!a.sources[0].accepts(112));
        }
    }

    #[test]
    fn unseen_bound_at_margin_and_mate_specific_withholding() {
        for (bound, accepted) in [(294, true), (295, false), (300, false), (301, false)] {
            let a = run(vec![pair(100, 300)], Some(bound)).into_record();
            assert_eq!(a.sources[0].accepts(100), accepted);
            assert_eq!(a.sources[0].mapq >= 20, accepted);
            assert!(!a.equal_best_distinct_identity);
        }
        let mut q = pair(100, 300);
        q.unseen = vec![None, Some(300)];
        let a = run(vec![q], Some(300)).into_record();
        assert!(a.sources[0].accepts(100));
        assert!(!a.sources[0].accepts(300));
    }

    #[test]
    fn unassigned_pair_bound_applies_even_with_explicit_mate_bounds() {
        let mut q = pair(100, 300);
        q.unseen = vec![Some(270), Some(290)];
        let a = run(vec![q], Some(299)).into_record();
        assert!(a.sources[0].acceptance.is_none());
    }

    #[test]
    fn joined_mates_share_support_but_discordant_sources_have_independent_bounds() {
        let mut short = pair(100, 300);
        short.sources[0].intervals[1].length = 17;
        let a = run(vec![short], None).into_record();
        assert!(a.sources[0].accepts(310));
        let mut q = pair(100, 300);
        let mate = q.sources[0].intervals.pop().unwrap();
        q.sources.push(source(1, ARM, vec![mate]));
        q.unseen = vec![None, Some(300)];
        let a = run(vec![q], Some(300)).into_record();
        assert!(a.sources[0].accepts(100));
        assert!(!a.sources[1].accepts(300));
        assert_eq!(a.sources[0].mapq, 60);
        assert!(a.sources[1].mapq < 20);
    }

    #[test]
    fn split_source_preserves_independent_support_for_the_joined_mate() {
        let mut q = pair(100, 300);
        q.sources = vec![
            source(0, ARM, vec![interval(100, Some(3), None, 40)]),
            source(
                1,
                ARM,
                vec![
                    interval(500, Some(43), None, 37),
                    interval(600, None, Some(79), 77),
                ],
            ),
        ];
        q.unseen = vec![Some(300), None];
        let a = run(vec![q], Some(300)).into_record();
        assert!(!a.sources[0].accepts(110));
        assert!(!a.sources[1].accepts(510));
        assert!(a.sources[1].accepts(610));
        assert_eq!(a.validate(), Ok(()));
    }

    #[test]
    fn repeated_discovery_of_same_assignment_is_not_a_competitor() {
        let mut q = pair(100, 300);
        q.score -= 1;
        let a = run(vec![q, pair(100, 300), pair(100, 300)], None).into_record();
        assert!(!a.equal_best_distinct_identity);
        assert_eq!(a.mapq, 60);
        assert_eq!(a.sources[0].acceptance, Some(BaseAcceptance::Unrivaled));
    }

    #[test]
    fn discordant_mates_and_split_pieces_keep_distinct_transition_kinds() {
        let mut q = pair(100, 300);
        q.sources = vec![
            source(0, ARM, vec![interval(100, Some(3), None, 40)]),
            source(1, ARM, vec![interval(500, Some(43), None, 37)]),
            source(2, ARM, vec![interval(300, None, Some(79), 77)]),
        ];
        let result = run(vec![q], None);
        assert_eq!(
            result.evidence().transitions,
            [
                SegmentTransitionKind::ObservedSplit,
                SegmentTransitionKind::UnobservedTransition
            ]
        );
        let count = |role| {
            result
                .as_record()
                .sources
                .iter()
                .map(|s| s.mate_alignments(role).count())
                .sum::<usize>()
        };
        assert_eq!((count(ReadRole::R1), count(ReadRole::R2)), (2, 1));
    }

    #[test]
    fn ambiguous_insertions_keep_display_geometry_but_lose_call_support() {
        let mut q = pair(100, 300);
        let mut ins = interval(140, Some(43), None, 1);
        ins.op = AlignedOp::Insertion;
        q.sources[0].intervals = vec![
            interval(100, Some(3), None, 40),
            ins,
            interval(140, Some(44), None, 36),
        ];
        let a = run(vec![q], None).into_record();
        assert!(a.sources[0].intervals.iter().all(|i| !i.is_certain()));
        assert_eq!(a.sources[0].intervals[1], ins);
        assert_eq!(a.sources[0].mate_alignments(ReadRole::R1).count(), 1);
    }
}
