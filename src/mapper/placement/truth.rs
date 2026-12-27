//! Small known-origin study through finite discovery and fragment selection.
use super::*;
use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
use crate::input::{FastqInput, InputReader};
use crate::mapper::align::MethConversion;
use crate::mapper::policy::ProductionMappingPolicy;

fn reverse_complement(bases: &[u8]) -> Vec<u8> {
    bases
        .iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => unreachable!(),
        })
        .collect()
}
fn fastq(path: &std::path::Path, sequence: &[u8]) {
    std::fs::write(
        path,
        [
            b"@truth\n".as_slice(),
            sequence,
            b"\n+\n",
            &vec![b'I'; sequence.len()],
            b"\n",
        ]
        .concat(),
    )
    .unwrap();
}
#[test]
fn known_origins_survive_search_and_select_the_true_fragment() {
    let temp = tempfile::tempdir().unwrap();
    let mut random = 562_u64;
    let reference_bases: Vec<_> = (0..256)
        .map(|_| {
            random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(random >> 62) as usize]
        })
        .collect();
    let fasta = temp.path().join("truth.fa");
    let artifact = temp.path().join("reference");
    std::fs::write(
        &fasta,
        [b">truth\n".as_slice(), &reference_bases, b"\n"].concat(),
    )
    .unwrap();
    crate::reference::prepare_reference(&fasta, &artifact).unwrap();
    let reference = CanonicalReference::open(&artifact).unwrap();
    let indexes: Vec<_> = crate::search::SearchSpace::ALL
        .into_iter()
        .map(|space| SearchIndex::open(&artifact, space, &reference).unwrap())
        .collect();
    use AnalysisMode::{Dna, Meth, MethDirectional, MethPbat};
    use ComparisonPolicy::Meth as Chemical;
    use GenomicOrientation::{Forward, Reverse};
    use MethConversion::{C2T, G2A};
    let mut checked = 0;
    for (mode, orientation, comparison) in [
        (Dna, Forward, ComparisonPolicy::Dna),
        (Dna, Reverse, ComparisonPolicy::Dna),
        (Meth, Forward, Chemical(C2T)),
        (Meth, Forward, Chemical(G2A)),
        (Meth, Reverse, Chemical(C2T)),
        (Meth, Reverse, Chemical(G2A)),
        (MethDirectional, Forward, Chemical(C2T)),
        (MethDirectional, Reverse, Chemical(G2A)),
        (MethPbat, Forward, Chemical(G2A)),
        (MethPbat, Reverse, Chemical(C2T)),
    ] {
        for layout in 0..3 {
            let length = match layout {
                0 => 24,
                1 => 36,
                _ => 72,
            };
            let mut fragment = reference_bases[64..64 + length].to_vec();
            for b in &mut fragment {
                if comparison == Chemical(C2T) && *b == b'C' {
                    *b = b'T';
                }
                if comparison == Chemical(G2A) && *b == b'G' {
                    *b = b'A';
                }
            }
            if orientation == Reverse {
                fragment = reverse_complement(&fragment);
            }
            let r1 = temp.path().join("r1.fq");
            let r2 = temp.path().join("r2.fq");
            fastq(&r1, &fragment[..24]);
            let source = if layout == 0 {
                FastqInput::single(r1)
            } else {
                fastq(&r2, &reverse_complement(&fragment[length - 24..]));
                FastqInput::paired(r1, r2)
            };
            let mut reader = InputReader::new(vec![source], 4096).unwrap();
            let batch = reader.next_batch().unwrap().unwrap();
            let raw = batch.fragment(0).unwrap();
            // Cover the seed and likelihood rules on every legal
            // chemistry/orientation channel.
            let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
                .interpret(raw)
                .unwrap();
            let evidence = FragmentEvidenceView::new(raw, &interpretation);
            let memory = MemoryBudget::new(64 << 20).unwrap();
            let windows =
                discover_candidate_windows(evidence, &reference, &indexes, mode, &memory, 0)
                    .unwrap();
            let p = ProductionMappingPolicy::for_reference(
                mode,
                reference.contigs().iter().map(|c| c.base_length).sum(),
            );
            let policy = p.score;
            let floor = p.validity_floor.score();
            let mut mapper =
                Mapper::new(windows, evidence, &reference, policy, floor, &memory, 0).unwrap();
            let key = match layout {
                0 => FragmentRelation::SingleEnd,
                1 => FragmentRelation::Overlap {
                    r2_start_r1_index: 12,
                },
                _ => FragmentRelation::Separated,
            };
            let expected = if layout < 2 {
                vec![(0, length, 64, 64 + length)]
            } else if orientation == Forward {
                vec![(0, 24, 64, 88), (24, 48, 112, 136)]
            } else {
                vec![(0, 24, 112, 136), (24, 48, 64, 88)]
            };
            let result = mapper.map().unwrap();
            let placement = result.best.unwrap();
            assert_eq!(placement.relation, key, "{mode:?} {orientation:?} {layout}");
            assert!(!result.equal_best_distinct_identity);
            assert_eq!(placement.segments.len(), 1);
            assert_eq!(placement.segments[0].comparison, comparison);
            let spans: Vec<_> = placement.segments[0]
                .pieces
                .iter()
                .filter_map(|p| p.span)
                .collect();
            assert_eq!(spans.len(), expected.len());
            let source = result.component_confidence[0].evidence;
            let sum = placement.segments[0]
                .pieces
                .iter()
                .filter(|p| p.span.is_some())
                .map(|p| p.score)
                .sum();
            assert_eq!(source.source_score, Some(sum));
            assert_eq!(source.validity_floor, Some(floor));
            for (span, &(_, _, start, end)) in spans.iter().zip(&expected) {
                assert_eq!(
                    (span.start, span.end, span.orientation),
                    (start as u64, end as u64, orientation)
                );
            }
            checked += 1;
        }
    }
    assert_eq!(checked, 30);
}

#[test]
fn indels_and_unanchored_mates_preserve_truth_and_unplaced_observations() {
    use crate::mapper::finalizer::{finalize_fragment, FinalizerScratch};
    let temp = tempfile::tempdir().unwrap();
    let mut rng = 575u64;
    let genome: Vec<_> = (0..512)
        .map(|_| {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(rng >> 62) as usize]
        })
        .collect();
    let fasta = temp.path().join("r.fa");
    let artifact = temp.path().join("ref");
    std::fs::write(&fasta, [b">r\n".as_slice(), &genome, b"\n"].concat()).unwrap();
    crate::reference::prepare_reference(&fasta, &artifact).unwrap();
    let reference = CanonicalReference::open(&artifact).unwrap();
    let indexes: Vec<_> = crate::search::SearchSpace::ALL
        .into_iter()
        .map(|s| SearchIndex::open(&artifact, s, &reference).unwrap())
        .collect();
    for meth in [false, true] {
        let mode = if meth {
            AnalysisMode::MethDirectional
        } else {
            AnalysisMode::Dna
        };
        for case in 0..5 {
            let mut fragment: Vec<_> = genome[128..192]
                .iter()
                .enumerate()
                .map(|(i, &b)| (b, Some(128 + i as u64)))
                .collect();
            if case == 0 || case == 2 {
                fragment.insert(30, (b'A', None));
            }
            if case == 1 {
                fragment.drain(30..33);
            }
            let (mut left, mut right) = if case == 2 {
                // Seven shared nucleotides include the biological insertion.
                // The two outer reference seeds alone imply a span of 64,
                // while the physical fragment has 65 nucleotides.
                (
                    fragment[..36].to_vec(),
                    Some(fragment[fragment.len() - 36..].to_vec()),
                )
            } else if case >= 3 {
                let l = genome[64..96]
                    .iter()
                    .enumerate()
                    .map(|(i, &b)| (b, Some(64 + i as u64)))
                    .collect();
                let mut r: Vec<_> = genome[256..288]
                    .iter()
                    .enumerate()
                    .map(|(i, &b)| (b, Some(256 + i as u64)))
                    .collect();
                // An unfavourable example: both corruptions put an error in
                // every indexed word of the mate. With the wider spacing one
                // error per word is enough to hide the true place.
                let spacing = if case == 3 { 7 } else { 3 };
                for i in (spacing - 1..r.len()).step_by(spacing) {
                    r[i].0 = match r[i].0 {
                        b'A' => b'C',
                        b'C' => b'A',
                        b'G' => b'T',
                        _ => b'G',
                    };
                }
                (l, Some(r))
            } else {
                (fragment, None)
            };
            if meth {
                for (b, _) in left.iter_mut().chain(right.iter_mut().flatten()) {
                    if *b == b'C' {
                        *b = b'T';
                    }
                }
            }
            let r1 = temp.path().join("r1.fq");
            let r2 = temp.path().join("r2.fq");
            fastq(&r1, &left.iter().map(|v| v.0).collect::<Vec<_>>());
            let source = if let Some(right) = &right {
                fastq(
                    &r2,
                    &reverse_complement(&right.iter().map(|v| v.0).collect::<Vec<_>>()),
                );
                FastqInput::paired(r1, r2)
            } else {
                FastqInput::single(r1)
            };
            let mut reader = InputReader::new(vec![source], 4096).unwrap();
            let batch = reader.next_batch().unwrap().unwrap();
            let raw = batch.fragment(0).unwrap();
            let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
                .interpret(raw)
                .unwrap();
            let evidence = FragmentEvidenceView::new(raw, &interpretation);
            let memory = MemoryBudget::new(64 << 20).unwrap();
            let windows =
                discover_candidate_windows(evidence, &reference, &indexes, mode, &memory, 0)
                    .unwrap();
            if case >= 3 {
                // Only exact words are searched, so the true place of this mate
                // is never seen, although the other mate is placed correctly.
                // The mate is then left unplaced or placed elsewhere, and its
                // MAPQ cannot count the true place as a competitor. This is a
                // known limit: only the missing anchor is checked, not where
                // the mate ends up.
                let recovered = windows.anchors.iter().any(|anchor| {
                    anchor.raw_role == Some(ReadRole::R2)
                        && anchor.orientation == GenomicOrientation::Forward
                        && anchor.support_reference_start
                            == 256
                                + (anchor.physical.start
                                    - evidence.template_offsets(ReadRole::R1).len())
                                    as u64
                });
                assert!(!recovered, "case {case}, meth={meth}");
            }
            let p = ProductionMappingPolicy::for_reference(
                mode,
                reference.contigs().iter().map(|c| c.base_length).sum(),
            );
            let mut mapper = Mapper::new(
                windows,
                evidence,
                &reference,
                p.score,
                p.validity_floor.score(),
                &memory,
                0,
            )
            .unwrap();
            let result = mapper.map().unwrap();
            assert!(result.best.is_some(), "case {case}, meth={meth}");
            let relation = result.best.as_ref().unwrap().relation;
            let mut scratch = FinalizerScratch::new();
            let captured =
                finalize_fragment(evidence, result, &reference, p.score, &mut scratch).unwrap();
            let record = captured.into_record();
            let mut known = 0;
            for role in ReadRole::ALL {
                for offset in 0..record.raw_template_end(role) {
                    let expected = if role == ReadRole::R1 {
                        left[offset as usize].1
                    } else {
                        let right = right.as_ref().unwrap();
                        right[right.len() - 1 - offset as usize].1
                    };
                    let Some(coordinate) = record.certain_coordinate(role, offset) else {
                        continue;
                    };
                    // Insertions in a homopolymer can choose different physical
                    // labels; certain coordinates outside that ambiguity must be true.
                    if case < 3 || role == ReadRole::R1 {
                        assert_eq!(
                            Some(coordinate),
                            expected,
                            "case {case}, meth={meth}, {role:?} {offset}"
                        );
                        known += 1;
                    }
                }
            }
            assert!(
                known
                    >= if case >= 3 {
                        left.len()
                    } else {
                        left.len() + right.as_ref().map_or(0, Vec::len) - 8
                    },
                "case {case}, meth={meth}, known {known}"
            );
            if case == 2 {
                assert_eq!(
                    relation,
                    FragmentRelation::Overlap {
                        r2_start_r1_index: 29
                    }
                );
                let joint = (record.sources.iter())
                    .flat_map(|source| &source.intervals)
                    .any(|interval| interval.read_start.iter().all(Option::is_some));
                assert!(joint);
            }
            if let Some(right) = &right {
                assert_eq!(record.raw_template_end(ReadRole::R2), right.len() as u64);
            }
        }
    }
}
#[test]
fn chimeras_retain_multiple_sources_and_censor_unscored_alternatives() {
    let temp = tempfile::tempdir().unwrap();
    // Fixed synthetic reference also contains short unique converted seeds
    // competing with longer repeated source seeds for the route allowance.
    let contigs: Vec<Vec<u8>> = include_bytes!("../../../tests/fixtures/candidate-chimera.fa")
        .split(|&b| b == b'\n')
        .filter(|line| !line.is_empty() && line[0] != b'>')
        .map(<[u8]>::to_vec)
        .collect();
    let mut fasta = Vec::new();
    for (i, c) in contigs.iter().enumerate() {
        fasta.extend(format!(">c{i}\n").bytes());
        fasta.extend(c);
        fasta.push(b'\n');
    }
    // Distinct first sources share the same three-source suffix. A one-path
    // component graph must still preserve this observed placement ambiguity.
    fasta.extend(b">repeat-first\n");
    fasta.extend(&contigs[0]);
    fasta.push(b'\n');
    let input = temp.path().join("r.fa");
    let artifact = temp.path().join("ref");
    std::fs::write(&input, fasta).unwrap();
    crate::reference::prepare_reference(&input, &artifact).unwrap();
    let reference = CanonicalReference::open(&artifact).unwrap();
    let indexes: Vec<_> = crate::search::SearchSpace::ALL
        .into_iter()
        .map(|s| SearchIndex::open(&artifact, s, &reference).unwrap())
        .collect();
    for (mode, paired) in [
        (AnalysisMode::Dna, false),
        (AnalysisMode::Meth, false),
        (AnalysisMode::Dna, true),
        (AnalysisMode::Meth, true),
    ] {
        let sequence: Vec<_> = contigs
            .iter()
            .flat_map(|c| c[64..96].iter().copied())
            .map(|b| {
                if mode != AnalysisMode::Dna && b == b'C' {
                    b'T'
                } else {
                    b
                }
            })
            .collect();
        let r1 = temp.path().join("r1.fq");
        let r2 = temp.path().join("r2.fq");
        fastq(&r1, &sequence);
        fastq(&r2, &reverse_complement(&sequence));
        let source = if paired {
            FastqInput::paired(r1, r2)
        } else {
            FastqInput::single(r1)
        };
        let mut reader = InputReader::new(vec![source], 4096).unwrap();
        let batch = reader.next_batch().unwrap().unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
            .interpret(raw)
            .unwrap();
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        let memory = MemoryBudget::new(64 << 20).unwrap();
        let windows =
            discover_candidate_windows(evidence, &reference, &indexes, mode, &memory, 0).unwrap();
        let p = ProductionMappingPolicy::for_reference(
            mode,
            reference.contigs().iter().map(|c| c.base_length).sum(),
        );
        let mut mapper = Mapper::new(
            windows,
            evidence,
            &reference,
            p.score,
            p.validity_floor.score(),
            &memory,
            0,
        )
        .unwrap();
        let result = mapper.map().unwrap();
        // The sparse ranked search need not retain a second genomic copy
        // of an already explained query segment. Its absence is censored,
        // not evidence of biological uniqueness or calibrated confidence.
        assert!(result.mapq_evidence.is_some(), "{mode:?}, paired={paired}");
        if mode == AnalysisMode::Meth && !paired {
            assert!(result.equal_best_distinct_identity);
        }
        assert!(!result.component_confidence.is_empty());
        for (index, component) in result.component_confidence.iter().enumerate() {
            assert_eq!(component.assignment.pieces.len(), 1);
            let selected = &result.best.as_ref().unwrap().segments[index].pieces[0];
            let span = selected.span.unwrap();
            // The G at this breakpoint admits equally optimal 31/33 and
            // 32/32 cuts. Confidence preserves the selected endpoint class.
            assert_eq!(
                component.assignment.pieces[0].reference_range,
                span.start..span.end
            );
            assert_eq!(
                component.evidence.physical_atoms,
                selected.assigned_atoms.len() as u64
            );
            assert!(component.evidence.seed_supported_atoms > 0);
            assert_eq!(component.evidence.source_score, Some(selected.score));
            // The sparse decision records observed competing assignments.
            // Other source assignments can be preserved by every retained
            // competitor and must remain censored rather than fabricated.
            if component.evidence.observed_competitors > 0 {
                let witnessed = component.evidence.best_competitor_score.unwrap();
                assert!(witnessed <= result.best.as_ref().unwrap().score);
            } else {
                // One that was not solved is too far behind to matter.
                let evidence = component.evidence;
                assert!(evidence.best_competitor_score.is_none_or(|score| {
                    let margin = crate::mapper::mapq::margin_phred(evidence.best_score, score);
                    crate::mapper::mapq::negligible(margin, result.search_limited)
                }));
            }
            let assigned = &component.assignment.pieces[0].raw_intervals;
            let offsets: Vec<_> = selected
                .assigned_atoms
                .iter()
                .flat_map(|atom| atom.observations())
                .filter(|raw| raw.mate() == ReadRole::R1)
                .map(|raw| raw.raw_offset())
                .collect();
            assert_eq!(
                assigned[0],
                Some(*offsets.iter().min().unwrap()..offsets.iter().max().unwrap() + 1)
            );
            assert_eq!(assigned[1].is_some(), paired);
        }
        let policy = ProductionMappingPolicy::for_reference(
            mode,
            reference.contigs().iter().map(|c| c.base_length).sum(),
        );
        assert_eq!(
            result.mapq_evidence.unwrap().support_cap,
            result
                .component_confidence
                .iter()
                .map(|c| c.evidence.support_cap)
                .min()
                .unwrap()
        );
        let expected_components = result.component_confidence.len();
        let placement = result.best.clone().unwrap();
        let captured = crate::mapper::finalizer::finalize_fragment(
            evidence,
            result,
            &reference,
            policy.score,
            &mut crate::mapper::finalizer::FinalizerScratch::new(),
        )
        .unwrap();
        let evidence = captured.evidence();
        let sources = &evidence.sources;
        assert_eq!(sources.len(), expected_components);
        // The finite shortlisted mapper may leave some raw bases unexplained.
        assert!(sources.iter().all(|component| {
            let evidence = &component.evidence;
            evidence.aligned_atoms > 0 && evidence.aligned_atoms <= evidence.physical_atoms
        }));
        if mode == AnalysisMode::Dna && !paired {
            // Independent finite competitor truth: one source changes, then
            // two sources change. Unchanged sources may occur at other indices.
            let relation = mapper.profiles.relation(RelationKey::SingleEnd);
            let original: Vec<_> = placement
                .segments
                .iter()
                .enumerate()
                .map(|(index, segment)| {
                    let raw = sources[index].assignment.pieces[0].raw_intervals[0].clone();
                    (raw.unwrap(), segment)
                })
                .map(|(raw, segment)| Component {
                    first: raw.start,
                    end: raw.end,
                    span: segment.pieces[0].span.unwrap(),
                    comparison: segment.comparison,
                    score: segment.pieces[0].score,
                })
                .collect();
            let selected = Ranked {
                score: 1000,
                relation: RelationKey::SingleEnd,
                components: original.clone(),
            };
            let mut local = selected.clone();
            local.score = 900;
            local.components[3].span.contig = 4;
            let mut multiple = local.clone();
            multiple.score = 800;
            multiple.components[0].span.contig = 4;
            let summary = mapper.component_confidence(
                &[selected.clone(), local, multiple],
                Overflow::default(),
                &relation,
                &mapper.source_groups(&selected.components, &relation),
                Default::default(),
            );
            assert_eq!(summary[0].evidence.observed_competitors, 1);
            assert_eq!(summary[0].evidence.best_competitor_score, Some(800));
            assert_eq!(summary[1].evidence.best_competitor_score, None);
            assert_eq!(summary[3].evidence.observed_competitors, 2);
            assert_eq!(summary[3].evidence.best_competitor_score, Some(900));
            let suffix = Ranked {
                components: original[1..].to_vec(),
                ..selected.clone()
            };
            let summary = mapper.component_confidence(
                &[suffix.clone(), selected.clone()],
                Overflow::default(),
                &relation,
                &mapper.source_groups(&suffix.components, &relation),
                Default::default(),
            );
            assert!(summary
                .iter()
                .all(|component| component.evidence.observed_competitors == 0
                    && component.evidence.best_competitor_score.is_none()));
            let primary = Ranked {
                components: original[3..].to_vec(),
                score: selected.score + (1 << 32),
                ..selected.clone()
            };
            let common_with = |others: &[Ranked], overflow, search| {
                mapper.component_confidence(
                    &[std::slice::from_ref(&primary), others].concat(),
                    overflow,
                    &relation,
                    &mapper.source_groups(&primary.components, &relation),
                    search,
                )[0]
                .assignment
                .pieces[0]
                    .shared_reference_range
                    .clone()
            };
            let common =
                |others: &[Ranked], search| common_with(others, Overflow::default(), search);
            let retained = original[3].span;
            let complete = false;
            let limited = true;
            let range = Some(retained.start..retained.end);
            assert_eq!(common(std::slice::from_ref(&selected), complete), range);
            let mut alternative = selected.clone();
            alternative.components[3].span.contig = 4;
            assert_eq!(common(std::slice::from_ref(&alternative), complete), None);
            // One substitution behind the best placement, another copy is
            // excluded by a complete search only.
            alternative.score = primary.score - (5 << 32);
            let others = [selected, alternative];
            assert_eq!(common(&others, complete), range);
            assert_eq!(common(&others, limited), None);
            // A close placement that lacks the first base leaves the others.
            // Those left out of a full list may move more of them. They
            // matter within the same margins.
            let mut shorter = others[0].clone();
            let piece = &mut shorter.components[3];
            assert_eq!(piece.span.orientation, GenomicOrientation::Forward);
            piece.first += 1;
            piece.span.start += 1;
            let part = Some(retained.start + 1..retained.end);
            let limit = SearchPolicy::witnesses();
            let behind = |nats: i64| primary.score - (nats << 32);
            for (nats, search, distant) in [
                (4, complete, false),
                (5, complete, true),
                (5, limited, false),
                (7, limited, true),
            ] {
                for (other, all, expected) in [
                    (&shorter, &part, if distant { &part } else { &None }),
                    // Those left out keep a source that no close one changes.
                    (&others[0], &range, &range),
                ] {
                    // Of those that were refined, the best score is known.
                    let refined = Overflow {
                        checked_score: Some(behind(nats)),
                        ..Overflow::default()
                    };
                    let mut far = vec![other.clone(); limit];
                    far[1..].fill(Ranked {
                        score: behind(9),
                        ..other.clone()
                    });
                    assert_eq!(&common_with(&far, refined, search), expected);
                    // The others count with the last place of the refined
                    // list, not with a competitor that was kept beyond it.
                    let coarse = |coarse_changed| Overflow {
                        coarse_changed,
                        ..Overflow::default()
                    };
                    let mut full = far;
                    full[1..limit - 1].fill(Ranked {
                        score: behind(nats),
                        ..other.clone()
                    });
                    let refused = if distant { all } else { &None };
                    assert_eq!(&common_with(&full, coarse(0b01), search), refused);
                    // They can only change another source.
                    assert_eq!(&common_with(&full, coarse(0b10), search), all);
                    assert_eq!(&common(&full, search), all);
                }
            }
        }
        assert_eq!(
            placement.relation,
            if paired {
                FragmentRelation::Overlap {
                    r2_start_r1_index: 0,
                }
            } else {
                FragmentRelation::SingleEnd
            }
        );
        assert_eq!(
            placement.segments.len(),
            captured.as_record().sources.len(),
            "{mode:?}"
        );
        assert_eq!(evidence.fragment.unwrap().physical_atoms, 128);
        let mut observations = BTreeSet::new();
        for segment in &placement.segments {
            for piece in &segment.pieces {
                let span = piece.span.unwrap();
                assert!(span.contig <= 4);
                assert!(span.start < span.end);
                for atom in piece.assigned_atoms.iter() {
                    assert_eq!(atom.observations().count(), if paired { 2 } else { 1 });
                    observations.extend(atom.observations());
                }
            }
        }
        // A finite top-window search can omit or misassign one chimeric
        // source; it must never invent extra raw observations. The whole
        // original read remains available in the fragment evidence.
        assert!(!observations.is_empty());
        assert!(observations.len() <= if paired { 256 } else { 128 });
    }
}

#[test]
fn complete_overlaps_score_every_informative_observation() {
    use crate::mapper::finalizer::{finalize_fragment, FinalizerScratch};
    let temp = tempfile::tempdir().unwrap();
    let mut random = 583u64;
    let genome: Vec<_> = (0..160)
        .map(|_| {
            random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(random >> 62) as usize]
        })
        .collect();
    let fasta = temp.path().join("r.fa");
    let artifact = temp.path().join("ref");
    std::fs::write(&fasta, [b">r\n".as_slice(), &genome, b"\n"].concat()).unwrap();
    crate::reference::prepare_reference(&fasta, &artifact).unwrap();
    let reference = CanonicalReference::open(&artifact).unwrap();
    let index = SearchIndex::open(&artifact, crate::search::SearchSpace::Dna, &reference).unwrap();
    let r1_path = temp.path().join("a.fq");
    let r2_path = temp.path().join("b.fq");
    for unresolved in [false, true] {
        let reads = [genome[32..96].to_vec(), reverse_complement(&genome[32..96])];
        let mut qualities = [vec![b'I'; 64], vec![b'I'; 64]];
        if unresolved {
            // Fewer than twelve jointly informative pairs leave raw
            // correspondence unresolved for reference-supported mapping.
            qualities[0][..54].fill(b'!');
        }
        for (index, path) in [&r1_path, &r2_path].into_iter().enumerate() {
            std::fs::write(
                path,
                [
                    b"@primer\n".as_slice(),
                    &reads[index],
                    b"\n+\n",
                    &qualities[index],
                    b"\n",
                ]
                .concat(),
            )
            .unwrap();
        }
        let mut reader =
            InputReader::new(vec![FastqInput::paired(&r1_path, &r2_path)], 8192).unwrap();
        let batch = reader.next_batch().unwrap().unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
            .interpret(raw)
            .unwrap();
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        if unresolved {
            assert!(evidence.physical_overlap().is_none());
        } else {
            assert_eq!(evidence.physical_overlap(), Some(64));
        }
        let memory = MemoryBudget::new(64 << 20).unwrap();
        let windows = discover_candidate_windows(
            evidence,
            &reference,
            std::slice::from_ref(&index),
            AnalysisMode::Dna,
            &memory,
            0,
        )
        .unwrap();
        let seed_observations = windows.seed_observations().clone();
        assert!(seed_observations.iter().flatten().any(|&set| set));
        let policy = ProductionMappingPolicy::for_reference(
            AnalysisMode::Dna,
            reference.contigs()[0].base_length,
        );
        let mut mapper = Mapper::new(
            windows,
            evidence,
            &reference,
            policy.score,
            policy.validity_floor.score(),
            &memory,
            0,
        )
        .unwrap();
        let result = mapper.map().unwrap();
        assert_eq!(result.mapq_evidence.unwrap().seed_supported_atoms, 64);
        let captured = finalize_fragment(
            evidence,
            result,
            &reference,
            policy.score,
            &mut FinalizerScratch::new(),
        )
        .unwrap();
        let informative_observations = if unresolved { 74 } else { 128 };
        let one = ((1u64 << 32) as f64 * ((1.0f64 - 1e-4) / 0.25).ln()).round() as i64;
        assert_eq!(
            captured.evidence().fragment.unwrap().best_score,
            one * informative_observations
        );
        let record = captured.into_record();
        assert_eq!(record.physical.fragment_length, Some(64));
        assert_eq!(record.sources.len(), 1);
        assert_eq!(record.sources[0].orientation, GenomicOrientation::Forward);
        let expected: Vec<_> = (0..64)
            .map(|i| ([Some(i), Some(63 - i)], Some(32 + i)))
            .collect();
        assert_eq!(record.sources[0].columns(), expected);
        assert!(!record.equal_best_distinct_identity);
        assert_eq!(raw.r1().sequence(), reads[0]);
        assert_eq!(raw.r1().quality(), qualities[0]);
        assert_eq!(
            raw.read(crate::input::ReadRole::R2).unwrap().sequence(),
            reads[1]
        );
    }
}

#[test]
fn trimmed_physical_ends_cannot_break_an_interior_placement_tie() {
    use crate::input::ReadRole;
    use crate::mapper::finalizer::{finalize_fragment, FinalizerScratch};

    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("genome.fa");
    let index_path = dir.path().join("reference");
    let r1 = dir.path().join("r1.fq");
    let r2 = dir.path().join("r2.fq");
    let unique = b"GTAGTTCACTAGCGGATCCTGTCGCAGTACGTTGCTACGATGCCATCA";
    let repeat = b"GGCCGATATAGCAGTAGGTGCCAAAAGATCATAACCGTCGTACAGTGG";
    // The bisulfite-converted interior is identical on the reverse decoy.
    // Only observations inside the trimmed physical ends distinguish them.
    let meth = b"GAGATTTGGCTCCACTGTCTGTCCT";
    let decoy = b"GTCTGCGGCAATAGAGCCACACACA";
    std::fs::write(
        &fasta,
        [
            b">unique\nNNNNNNNN".as_slice(),
            unique,
            b"\n>copyA\nNNNNNNNN",
            repeat,
            b"\n>copyB\nNNNNNNNN",
            repeat,
            b"\n>decoy\nNNNNNNNN",
            decoy,
            b"\n>meth\nNNNNNNNN",
            meth,
            b"\n",
        ]
        .concat(),
    )
    .unwrap();
    crate::reference::prepare_reference(&fasta, &index_path).unwrap();
    let reference = CanonicalReference::open(&index_path).unwrap();
    let index = crate::search::SearchSpace::ALL
        .map(|space| SearchIndex::open(&index_path, space, &reference).unwrap());
    let memory = MemoryBudget::new(64 << 20).unwrap();
    for (source, expected_id, mode, tied, copied) in [
        (&unique[..], 0, AnalysisMode::Dna, false, false),
        (&repeat[..], 1, AnalysisMode::Dna, true, false),
        (&meth[..], 3, AnalysisMode::Meth, true, false),
        (&unique[..], 0, AnalysisMode::Dna, false, true),
        (&unique[..], 0, AnalysisMode::Meth, false, true),
    ] {
        let policy = ProductionMappingPolicy::for_reference(
            mode,
            reference.contigs().iter().map(|c| c.base_length).sum(),
        );
        let mut first = source.to_vec();
        if mode == AnalysisMode::Meth {
            for base in &mut first {
                if *base == b'C' {
                    *base = b'T';
                }
            }
        }
        let mut second = reverse_complement(&first);
        for read in [&mut first, &mut second] {
            for b in &mut read[..6] {
                *b = match *b {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    b'T' => b'A',
                    _ => unreachable!(),
                };
            }
        }
        if copied {
            // The random primer is part of the physical molecule. The
            // opposite 3' observation faithfully repeats its mismatches.
            let end = source.len() - 6;
            first[end..].copy_from_slice(&reverse_complement(&second[..6]));
            second[end..].copy_from_slice(&reverse_complement(&first[..6]));
        }
        fastq(&r1, &first);
        fastq(&r2, &second);
        let batch = InputReader::new(vec![FastqInput::paired(&r1, &r2)], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
            .with_primer_lengths([6; 2])
            .with_trim_lengths_3p([6; 2], crate::fragment::End3p::Fragment)
            .interpret(raw)
            .unwrap();
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        let windows =
            discover_candidate_windows(evidence, &reference, &index, mode, &memory, 0).unwrap();
        let result = Mapper::new(
            windows,
            evidence,
            &reference,
            policy.score,
            policy.validity_floor.score(),
            &memory,
            0,
        )
        .unwrap()
        .map()
        .unwrap();
        let captured = finalize_fragment(
            evidence,
            result,
            &reference,
            policy.score,
            &mut FinalizerScratch::new(),
        )
        .unwrap();
        let record = captured.into_record();

        assert_eq!(record.equal_best_distinct_identity, tied);
        let source = &record.sources[0];
        assert_eq!(source.mapq == 0, tied);
        assert_eq!(source.contig_id, expected_id);
        assert_eq!(source.reference_range(), 8..8 + first.len() as u64);
        let reverse = expected_id == 3;
        assert_eq!(
            source.orientation,
            if reverse {
                GenomicOrientation::Reverse
            } else {
                GenomicOrientation::Forward
            }
        );
        for (role, coordinate) in [(ReadRole::R1, 8), (ReadRole::R2, 7 + first.len() as u64)] {
            let coordinate = if reverse {
                15 + first.len() as u64 - coordinate
            } else {
                coordinate
            };
            assert_eq!(record.certain_coordinate(role, 0), Some(coordinate));
        }
    }
}

#[test]
fn periodic_sequence_needs_independent_flanking_support() {
    let temp = tempfile::tempdir().unwrap();
    let fasta = temp.path().join("repeat.fa");
    let artifact = temp.path().join("ref");
    let repeat = b"ACACACACACACACACACACACACACACACAC";
    let flank = b"GTCATGACTGCCAAGTTCCGTAATGAATCCGT";
    let sequence = [repeat.as_slice(), flank].concat();
    std::fs::write(&fasta, [b">repeat\n".as_slice(), &sequence, b"\n"].concat()).unwrap();
    crate::reference::prepare_reference(&fasta, &artifact).unwrap();
    let reference = CanonicalReference::open(&artifact).unwrap();
    let index = SearchIndex::open(&artifact, crate::search::SearchSpace::Dna, &reference).unwrap();
    let memory = MemoryBudget::new(32 << 20).unwrap();
    let mode = AnalysisMode::Dna;
    let p = ProductionMappingPolicy::for_reference(mode, 119_667_750);
    let read = temp.path().join("read.fq");
    for (bases, ambiguous) in [(repeat.as_slice(), true), (sequence.as_slice(), false)] {
        fastq(&read, bases);
        let batch = InputReader::new(vec![FastqInput::single(&read)], 4096)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
            .interpret(raw)
            .unwrap();
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        let windows = discover_candidate_windows(
            evidence,
            &reference,
            std::slice::from_ref(&index),
            mode,
            &memory,
            0,
        )
        .unwrap();
        let result = Mapper::new(
            windows,
            evidence,
            &reference,
            p.score,
            p.validity_floor.score(),
            &memory,
            0,
        )
        .unwrap()
        .map()
        .unwrap();
        // Both have a single full-length genomic match. Only the flanked
        // observation distinguishes that match from an unrelated tandem tract.
        assert!(!result.equal_best_distinct_identity);
        let source = result.component_confidence[0].evidence;
        assert_eq!(source.support_cap, 60);
        let quality = source.mapq(result.search_limited, false);
        if ambiguous {
            assert_eq!(quality, 19);
        } else {
            assert!(quality >= 20);
        }
        assert_eq!(
            result.mapq_evidence.unwrap().unresolved_competitor,
            ambiguous
        );
    }
}

#[test]
fn local_edits_untemplated_insert_and_unread_middle_compete_on_the_fragment() {
    use crate::mapper::finalizer::{finalize_fragment, FinalizerScratch};
    use crate::mapper::model::SegmentTransitionKind::{ObservedSplit, UnobservedTransition};

    let temp = tempfile::tempdir().unwrap();
    let left = b"CGTAGAATGGTATATTACGACATCGCTACTTATGACGAAG";
    let right = b"CACGGTGTGGCTGTAGGCATATACTCCTTAGAGACGTCGC";
    let mut fasta = b">left\n".to_vec();
    fasta.extend(left);
    fasta.extend(b"CTCTCTCT");
    fasta.extend(right);
    let other = b"GGACTAAGAGACCATCGGCAGTGGGGCATCTGAGTCCAGC".as_slice();
    let periodic = b"ATATATATATATATATATATATATATATATAT".as_slice();
    fasta.extend(b"\n>other\n");
    fasta.extend(other);
    fasta.extend(b"\n>repeat\n");
    fasta.extend(periodic);
    fasta.push(b'\n');
    let input = temp.path().join("reference.fa");
    let artifact = temp.path().join("reference");
    std::fs::write(&input, &fasta).unwrap();
    crate::reference::prepare_reference(&input, &artifact).unwrap();
    let reference = CanonicalReference::open(&artifact).unwrap();
    let mode = AnalysisMode::Dna;
    let index = SearchIndex::open(&artifact, crate::search::SearchSpace::Dna, &reference).unwrap();
    let p = ProductionMappingPolicy::for_reference(mode, 119_667_750);
    let memory = MemoryBudget::new(64 << 20).unwrap();
    let read = temp.path().join("r1.fq");
    let mate = temp.path().join("r2.fq");
    for (middle, suffix, paired, expected) in [
        (b"TCTCTCTC".as_slice(), right.as_slice(), false, &[][..]),
        // Both flanks continue by chance into the other anchor. The
        // collinear path still explains the intervening sequence as one I.
        (
            b"CTCTCCGGATGCGGGGCCCAGCCAAGGGCTCTCTCT",
            right.as_slice(),
            false,
            &[],
        ),
        (b"AGATTTATTAAA", other, false, &[ObservedSplit]),
        // A periodic insert with an exact genomic copy is a third source.
        (periodic, other, false, &[ObservedSplit, ObservedSplit]),
        (b"AGATTTATTAAA", other, true, &[UnobservedTransition]),
    ] {
        let end = if paired { &[][..] } else { suffix };
        fastq(&read, &[left.as_slice(), middle, end].concat());
        let source = if paired {
            fastq(&mate, &reverse_complement(suffix));
            FastqInput::paired(&read, &mate)
        } else {
            FastqInput::single(&read)
        };
        let mut reader = InputReader::new(vec![source], 4096).unwrap();
        let batch = reader.next_batch().unwrap().unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
            .interpret(raw)
            .unwrap();
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        let windows = discover_candidate_windows(
            evidence,
            &reference,
            std::slice::from_ref(&index),
            mode,
            &memory,
            0,
        )
        .unwrap();
        let mut mapper = Mapper::new(
            windows,
            evidence,
            &reference,
            p.score,
            p.validity_floor.score(),
            &memory,
            0,
        )
        .unwrap();
        let result = mapper.map().unwrap();
        let captured = finalize_fragment(
            evidence,
            result,
            &reference,
            p.score,
            &mut FinalizerScratch::new(),
        )
        .unwrap();
        assert_eq!(captured.evidence().transitions, expected);
        let record = captured.into_record();
        let mapped = |i: usize| record.certain_coordinate(ReadRole::R1, i as u64);
        assert_eq!(mapped(8), Some(8));
        if expected.is_empty() {
            let (inserted, deleted) = if middle.len() == 8 { (1, 1) } else { (28, 0) };
            assert_eq!(mapped(70 + inserted - deleted), Some(70));
            let columns = record.sources[0].columns();
            assert_eq!(columns.iter().filter(|c| c.0 == [None; 2]).count(), deleted);
            assert_eq!(columns.iter().filter(|c| c.1.is_none()).count(), inserted);
        } else {
            let contigs: Vec<_> = record.sources.iter().map(|s| s.contig_id).collect();
            if expected.len() == 2 {
                assert_eq!(contigs, [0, 2, 1]);
            } else {
                assert_eq!(mapped(left.len() + 5), None);
                assert_eq!(contigs, [0, 1]);
            }
        }
    }
}

#[test]
fn a_short_unseeded_flank_can_extend_the_seeded_mate_across_a_deletion() {
    let temp = tempfile::tempdir().unwrap();
    let fasta = temp.path().join("reference.fa");
    let artifact = temp.path().join("reference");
    let bases = concat!(
        "CAATCAGACATTCTTTTAATTCCTTTGCAAGGGGTTGATATGGTGTTAGGTGTGCAGTGGCTTGAG",
        "ACGTTAGGCTGTATTTCTTGGGAGTTTAAGAAGCTGGAAATGCGGTTTACTTATGAGAACGAGAGG",
        "GTGTGGTTACATGGTATTAACCAAGATCTGTGCGTGATCTTAAAGCTCATAAGCTTCACAAAATGC",
        "AGACAGATCAAGTTCAATTAGCGATGGTTTGCGTTAGAGAAGTTGTGAGTGAAGAGGAGAAGGAAA",
        "TTTGCTCTATTAATGCCTTGACCAATGAAGTAGAAGAAGAATCAATGGTTCATAACATAGTAGAGG",
    )
    .as_bytes();
    std::fs::write(&fasta, [b">test\n".as_slice(), bases, b"\n"].concat()).unwrap();
    crate::reference::prepare_reference(&fasta, &artifact).unwrap();
    let reference = CanonicalReference::open(&artifact).unwrap();
    let indexes: Vec<_> = crate::search::SearchSpace::ALL
        .into_iter()
        .map(|space| SearchIndex::open(&artifact, space, &reference).unwrap())
        .collect();
    let r1 = temp.path().join("r1.fq");
    let r2 = temp.path().join("r2.fq");
    for mode in [AnalysisMode::Dna, AnalysisMode::MethPbat] {
        let mut left = bases[100..150].to_vec();
        let mut right = [&bases[190..197], &bases[198..241]].concat();
        if mode == AnalysisMode::MethPbat {
            for base in left.iter_mut().chain(&mut right) {
                if *base == b'G' {
                    *base = b'A';
                }
            }
        }
        fastq(&r1, &left);
        fastq(&r2, &reverse_complement(&right));
        let mut reader = InputReader::new(vec![FastqInput::paired(&r1, &r2)], 4096).unwrap();
        let batch = reader.next_batch().unwrap().unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
            .interpret(raw)
            .unwrap();
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        let memory = MemoryBudget::new(64 << 20).unwrap();
        let windows =
            discover_candidate_windows(evidence, &reference, &indexes, mode, &memory, 0).unwrap();
        let policy = ProductionMappingPolicy::for_reference(mode, bases.len() as u64);
        let result = Mapper::new(
            windows,
            evidence,
            &reference,
            policy.score,
            policy.validity_floor.score(),
            &memory,
            0,
        )
        .unwrap()
        .map()
        .unwrap();
        let placement = result.best.unwrap();
        assert_eq!(placement.relation, FragmentRelation::Separated, "{mode:?}");
        assert_eq!(placement.segments.len(), 1, "{mode:?}");
        let aligned: Vec<_> = placement.segments[0]
            .pieces
            .iter()
            .filter_map(|p| {
                p.span
                    .map(|span| (span.start, span.end, p.assigned_atoms.len()))
            })
            .collect();
        assert_eq!(aligned, [(100, 150, 50), (190, 241, 50)], "{mode:?}");
    }
}

#[test]
fn source_support_includes_unseeded_matches_and_excludes_terminal_clip_cost() {
    let temp = tempfile::tempdir().unwrap();
    let fasta = temp.path().join("truth.fa");
    let artifact = temp.path().join("ref");
    let bases = b"GTCATGACTGCCAAGTTCCGTAATGAATCCGT";
    std::fs::write(&fasta, [b">truth\n".as_slice(), bases, b"\n"].concat()).unwrap();
    crate::reference::prepare_reference(&fasta, &artifact).unwrap();
    let reference = CanonicalReference::open(&artifact).unwrap();
    let index = SearchIndex::open(&artifact, crate::search::SearchSpace::Dna, &reference).unwrap();
    let memory = MemoryBudget::new(32 << 20).unwrap();
    let mode = AnalysisMode::Dna;
    let p = ProductionMappingPolicy::for_reference(mode, bases.len() as u64);
    let floor = p.validity_floor.score();
    // Only the first ten bases supply exact words. The tail runs off the contig.
    let mut query = bases[11..].to_vec();
    query[10..19].fill(b'N');
    query.extend_from_slice(b"AAAA");
    let read = temp.path().join("read.fq");
    fastq(&read, &query);
    let batch = InputReader::new(vec![FastqInput::single(read)], 4096)
        .unwrap()
        .next_batch()
        .unwrap()
        .unwrap();
    let raw = batch.fragment(0).unwrap();
    let interpretation = FragmentInterpreter::new([MateAdapter::None; 2])
        .interpret(raw)
        .unwrap();
    let evidence = FragmentEvidenceView::new(raw, &interpretation);
    let windows =
        discover_candidate_windows(evidence, &reference, &[index], mode, &memory, 0).unwrap();
    let result = Mapper::new(windows, evidence, &reference, p.score, floor, &memory, 0)
        .unwrap()
        .map()
        .unwrap();
    let source = result.component_confidence[0].evidence;
    let piece = &result.best.as_ref().unwrap().segments[0].pieces[0];
    assert_eq!(piece.assigned_atoms.len(), 21);
    assert_eq!(source.seed_supported_atoms, 10);
    assert_eq!(source.best_score, piece.score - p.score.clip_cost(4));
    let support = crate::mapper::mapq::margin_phred(piece.score, floor);
    assert!((1..60).contains(&support));
    assert_eq!(i128::from(source.support_cap), support);
}
