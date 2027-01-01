//! One transient physical-template sort. BAM takes its duplicate states from it,
//! and methylation its molecules.

use crate::report::{qc::GroupSizes, Histogram};
use serde::Serialize;

use crate::fragment_record::{
    FragmentRecord, KeyUnavailableReason, MoleculeGroupingPolicy, MoleculeKey, MoleculeKeyCounts,
    MoleculeKeyDerivability,
};
use crate::methylation::aggregation::{MolecularEvidence, MolecularMethylationConsumer};
use crate::output::{BamConsumer, BamRecord, DuplicateState, DuplicateStates};
use crate::runtime::external_sort::{
    ExternalSortConfig, ExternalSorter, SortEncoder, SortRecordCodec, SpillDiskTracker,
};
use crate::runtime::memory::{vec_bytes, Capacity};

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize)]
pub struct MoleculeSummary {
    pub policy: crate::fragment_record::MoleculeGroupingPolicy,
    pub eligible_fragments: u64,
    pub groups: u64,
    pub duplicates: u64,
    /// Absent when grouping is disabled. Keys are family sizes.
    pub class_size_histogram: Option<Histogram>,
    /// Current coordinate-grouping key outcomes.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub key_counts: Option<MoleculeKeyCounts>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct Candidate {
    key: [u8; MoleculeKey::MAX_BYTES],
    key_len: u8,
    payload: CandidatePayload,
}

#[derive(Debug, Clone, PartialEq, Eq)]
enum CandidatePayload {
    Fragment {
        has_confident_source: bool,
        phred_total: u64,
        ordinal: u64,
        evidence: Option<MolecularEvidence>,
    },
    /// The second end of a pair, which stands for every fragment that has
    /// only this end.
    EndpointBlocked,
}

struct CandidateCodec;
impl SortRecordCodec<Candidate> for CandidateCodec {
    fn encode_sort_key(
        &self,
        candidate: &Candidate,
        out: &mut SortEncoder<'_>,
    ) -> Result<(), postcard::Error> {
        out.extend(&candidate.key[..usize::from(candidate.key_len)])
    }
    fn encode_tie_key(
        &self,
        candidate: &Candidate,
        out: &mut SortEncoder<'_>,
    ) -> Result<(), postcard::Error> {
        if let CandidatePayload::Fragment {
            has_confident_source,
            phred_total,
            ordinal,
            ..
        } = &candidate.payload
        {
            out.push(u8::from(!has_confident_source))?;
            out.extend(&(u64::MAX - phred_total).to_be_bytes())?;
            out.extend(&ordinal.to_be_bytes())?;
        }
        Ok(())
    }
    fn encode_record(
        &self,
        candidate: &Candidate,
        out: &mut SortEncoder<'_>,
    ) -> Result<(), postcard::Error> {
        match &candidate.payload {
            CandidatePayload::Fragment {
                evidence: Some(evidence),
                ..
            } => out.postcard(evidence),
            CandidatePayload::Fragment { evidence: None, .. }
            | CandidatePayload::EndpointBlocked => Ok(()),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
enum SortedCandidate {
    EndpointBlocked,
    Fragment {
        ordinal: u64,
        evidence: Option<MolecularEvidence>,
    },
}

impl SortedCandidate {
    fn decode(
        key: &[u8],
        tie: &[u8],
        payload: &[u8],
        evidence: Option<Capacity>,
    ) -> Result<Self, String> {
        // KeyKind is the byte following the shared endpoint in MoleculeKey::encode.
        const SINGLE: usize = MoleculeKey::MARKER_BYTES + 9;
        match (key.get(MoleculeKey::END_BYTES), key.len()) {
            (Some(0), SINGLE | MoleculeKey::MAX_BYTES) => {}
            (Some(1), MoleculeKey::MARKER_BYTES) if tie.is_empty() && payload.is_empty() => {
                return Ok(Self::EndpointBlocked);
            }
            (Some(2), MoleculeKey::MARKER_BYTES) => {}
            _ => return Err("invalid molecule key or endpoint marker".into()),
        }
        // Confidence and quality have already determined the sort order.
        if tie.len() != 17 || tie[0] > 1 {
            return Err("invalid molecule rank".into());
        }
        if evidence.is_some() && payload.is_empty() {
            return Err("missing molecular evidence".into());
        }
        Ok(Self::Fragment {
            ordinal: u64::from_be_bytes(*tie.last_chunk().expect("checked rank length")),
            evidence: evidence
                .map(|limit| MolecularEvidence::decode(payload, limit))
                .transpose()?,
        })
    }
}

pub(crate) struct MoleculeConsumer<'a> {
    sorter: Option<ExternalSorter<'a, Candidate, CandidateCodec>>,
    eligible_fragments: u64,
    unavailable_keys: MoleculeKeyCounts,
    sizes: Option<GroupSizes<'a>>,
}

impl<'a> MoleculeConsumer<'a> {
    pub(crate) fn new(
        policy: MoleculeGroupingPolicy,
        config: ExternalSortConfig,
        memory: &Capacity,
        spill_tracker: &'a SpillDiskTracker,
    ) -> Result<Self, String> {
        // During the merge both the endpoints and their family counts are live.
        let histogram = memory.share(4)?;
        let endpoints = memory.after(histogram.limit_bytes())?;
        Ok(Self {
            sizes: (policy == MoleculeGroupingPolicy::Coordinate)
                .then(|| GroupSizes::new(&config, &histogram, spill_tracker))
                .transpose()?,
            sorter: (policy == MoleculeGroupingPolicy::Coordinate)
                .then(|| ExternalSorter::new(CandidateCodec, &config, &endpoints, spill_tracker))
                .transpose()
                .map_err(|error| error.to_string())?,
            eligible_fragments: 0,
            unavailable_keys: MoleculeKeyCounts::default(),
        })
    }

    /// Keep taking fragments while a full run is written.
    pub(crate) fn in_background(mut self, enabled: bool) -> Self {
        self.sorter = self.sorter.map(|sorter| sorter.in_background(enabled));
        self
    }

    /// Wait for a sorted run that is still being written.
    pub(crate) fn collect_run(&mut self) -> Result<(), String> {
        let sorter = self.sorter.as_mut();
        sorter.map_or(Ok(()), |sorter| {
            sorter.collect_run().map_err(|error| error.to_string())
        })
    }

    pub(crate) fn grouping(&self) -> Grouping {
        Grouping {
            coordinate: self.sorter.is_some(),
        }
    }
}

/// What `prepare` needs to know about the consumer. Without one, nothing is grouped.
#[derive(Clone, Copy, Default)]
pub(crate) struct Grouping {
    coordinate: bool,
}

/// The rows of one record, ready for the ordered consumers.
#[derive(Default)]
pub(crate) struct Prepared {
    /// These bypass grouping, which later supplies the duplicate state of the record.
    pub(crate) bam: Vec<BamRecord>,
    /// The second end of a pair, sorted apart from its key.
    blocked: Option<[u8; MoleculeKey::MARKER_BYTES]>,
    candidate: Option<Candidate>,
    unavailable_key: Option<KeyUnavailableReason>,
    /// Evidence that bypasses grouping, with the ordinal of its record.
    ungrouped: Option<(MolecularEvidence, u64)>,
}

impl Prepared {
    pub(crate) fn heap_bytes(&self) -> usize {
        let evidence = match &self.candidate {
            Some(Candidate {
                payload: CandidatePayload::Fragment { evidence, .. },
                ..
            }) => evidence.as_ref(),
            _ => self.ungrouped.as_ref().map(|(evidence, _)| evidence),
        };
        let rows: usize = self.bam.iter().map(BamRecord::heap_bytes).sum();
        vec_bytes(&self.bam) + rows + evidence.map_or(0, MolecularEvidence::heap_bytes)
    }
}

impl Grouping {
    /// Changes nothing but the counts in `meth`.
    pub(crate) fn prepare<E>(
        self,
        record: &FragmentRecord<impl std::ops::Deref<Target = [u8]>>,
        meth: Option<impl FnOnce() -> Result<MolecularEvidence, E>>,
    ) -> Result<Prepared, E> {
        let mut prepared = Prepared::default();
        if !self.coordinate {
            if let Some(meth) = meth {
                if record.state() == crate::fragment_record::MappingState::Mapped {
                    let evidence = meth()?;
                    prepared.ungrouped = Some((evidence, record.ordinal));
                } else {
                    #[cfg(feature = "diagnostics")]
                    crate::diagnostics::quantification_unavailable(record.ordinal);
                }
            }
            return Ok(prepared);
        }
        let key = match record.molecule_key(MoleculeGroupingPolicy::Coordinate) {
            MoleculeKeyDerivability::Complete(key) => key,
            MoleculeKeyDerivability::Unavailable(reason) => {
                prepared.unavailable_key = Some(reason);
                #[cfg(feature = "diagnostics")]
                if meth.is_some() {
                    crate::diagnostics::quantification_unavailable(record.ordinal);
                }
                return Ok(prepared);
            }
        };
        prepared.blocked = key.second_end_marker();
        let (key, key_len) = key.encode();
        prepared.candidate = Some(Candidate {
            key,
            key_len,
            payload: CandidatePayload::Fragment {
                has_confident_source: record.has_confident_source(),
                phred_total: record.placed_quality_total(),
                ordinal: record.ordinal,
                evidence: meth.map(|meth| meth()).transpose()?,
            },
        });
        Ok(prepared)
    }
}

impl<'a> MoleculeConsumer<'a> {
    /// Takes all but the BAM records.
    pub(crate) fn push(
        &mut self,
        prepared: Prepared,
        meth: Option<&mut MolecularMethylationConsumer<'a>>,
    ) -> Result<(), String> {
        if let Some((evidence, ordinal)) = prepared.ungrouped {
            let meth = meth.expect("evidence has a consumer");
            meth.compare_member(&ordinal.to_be_bytes(), ordinal, Some(&evidence))?;
            #[cfg(feature = "diagnostics")]
            crate::diagnostics::grouped(ordinal, ordinal, false);
            meth.push_group(evidence, ordinal)?;
            self.eligible_fragments += 1;
        }
        let Some(sorter) = &mut self.sorter else {
            return Ok(());
        };
        if let Some(reason) = prepared.unavailable_key {
            self.unavailable_keys.add_unavailable(reason);
        }
        self.eligible_fragments += u64::from(prepared.candidate.is_some());
        let blocked = prepared.blocked.map(|marker| {
            let mut key = [0; MoleculeKey::MAX_BYTES];
            key[..marker.len()].copy_from_slice(&marker);
            Candidate {
                key,
                key_len: marker.len() as u8,
                payload: CandidatePayload::EndpointBlocked,
            }
        });
        for candidate in blocked.into_iter().chain(prepared.candidate) {
            sorter.push(candidate).map_err(|error| error.to_string())?;
        }
        Ok(())
    }

    /// The duplicate states are those of the fragments that `bam` received.
    pub(crate) fn finish(
        self,
        bam: Option<&mut BamConsumer<'a>>,
        mut meth: Option<&mut MolecularMethylationConsumer<'a>>,
    ) -> Result<(MoleculeSummary, DuplicateStates<'a>), String> {
        let Some(sorter) = self.sorter else {
            let summary = MoleculeSummary {
                policy: MoleculeGroupingPolicy::None,
                eligible_fragments: self.eligible_fragments,
                groups: self.eligible_fragments,
                ..Default::default()
            };
            return Ok((summary, DuplicateStates::default()));
        };
        let mut states = bam
            .map(BamConsumer::duplicate_states)
            .transpose()
            .map_err(|error| error.to_string())?;
        let mut summary = MoleculeSummary {
            policy: MoleculeGroupingPolicy::Coordinate,
            eligible_fragments: self.eligible_fragments,
            class_size_histogram: None,
            key_counts: Some(MoleculeKeyCounts {
                complete: self.eligible_fragments,
                ..self.unavailable_keys
            }),
            ..Default::default()
        };
        if let Some(meth) = meth.as_deref_mut() {
            meth.set_eligible_fragments(self.eligible_fragments)?;
        }
        let mut sizes = self.sizes.expect("coordinate grouping counts sizes");
        let mut group_ordinal = 0_u64;
        let mut pending = None::<PendingGroup>;
        // Only the current group's key must survive past a merge callback.
        let mut group_key = Vec::new();
        // The end that the last pair or marker occupies.
        let mut paired_end = None::<[u8; MoleculeKey::END_BYTES]>;
        let mut consume = |candidate: Option<(&[u8], &[u8], &[u8])>| {
            // Copies follow their representative: a confident source comes
            // first, then the greatest quality, then the first ordinal.
            if let (Some(group), Some((key, tie, bytes))) = (&mut pending, candidate)
                && group_key == key
            {
                group.size += 1;
                return emit(
                    SortedCandidate::decode(key, tie, bytes, None)?,
                    group_ordinal,
                    DuplicateState::Duplicate,
                    states.as_mut(),
                    meth.as_deref_mut(),
                    Some(&group_key),
                );
            }
            if let Some(group) = pending.take() {
                emit(
                    group.best,
                    group_ordinal,
                    if group.size > 1 {
                        DuplicateState::Representative
                    } else {
                        DuplicateState::Singleton
                    },
                    states.as_mut(),
                    meth.as_deref_mut(),
                    Some(&group_key),
                )?;
                sizes.add(group.size)?;
                summary.groups += 1;
                group_ordinal += 1;
            }
            let Some((key, tie, bytes)) = candidate else {
                return Ok(());
            };
            if key.len() < MoleculeKey::MARKER_BYTES {
                return Err("truncated molecule key".into());
            }
            let end = *key.first_chunk().unwrap();
            if !MoleculeKey::is_one_mate(key) {
                paired_end = Some(end);
            } else if paired_end == Some(end) {
                // A pair with this end represents the molecule. Several can
                // share the end, so the copy belongs to none in particular.
                return emit(
                    SortedCandidate::decode(key, tie, bytes, None)?,
                    group_ordinal,
                    DuplicateState::Duplicate,
                    states.as_mut(),
                    meth.as_deref_mut(),
                    None,
                );
            }
            let payload = SortedCandidate::decode(
                key,
                tie,
                bytes,
                meth.as_ref().map(|m| m.evidence_capacity()),
            )?;
            if matches!(payload, SortedCandidate::Fragment { .. }) {
                group_key.clear();
                group_key.extend_from_slice(key);
                pending = Some(PendingGroup {
                    best: payload,
                    size: 1,
                });
            }
            Ok::<(), String>(())
        };
        sorter
            .finish_borrowed(|key, tie, payload| consume(Some((key, tie, payload))))
            .map_err(|error| error.to_string())?;
        consume(None)?;
        summary.class_size_histogram = Some(sizes.finish()?);
        // Every group contains at least one eligible fragment.
        summary.duplicates = summary.eligible_fragments - summary.groups;
        Ok((summary, states.unwrap_or_default()))
    }
}

struct PendingGroup {
    best: SortedCandidate,
    size: u64,
}

/// Records one fragment. `key` is absent for a copy without a group of its own.
fn emit(
    candidate: SortedCandidate,
    group_ordinal: u64,
    state: DuplicateState,
    states: Option<&mut DuplicateStates>,
    meth: Option<&mut MolecularMethylationConsumer<'_>>,
    key: Option<&[u8]>,
) -> Result<(), String> {
    let SortedCandidate::Fragment { ordinal, evidence } = candidate else {
        return Ok(());
    };
    let duplicate = state == DuplicateState::Duplicate;
    #[cfg(feature = "diagnostics")]
    if key.is_some() {
        crate::diagnostics::grouped(group_ordinal, ordinal, duplicate);
    } else {
        crate::diagnostics::represented_by_pair(ordinal);
    }
    if let Some(states) = states {
        states.set(ordinal, state)?;
    }
    if let Some(meth) = meth {
        debug_assert_eq!(evidence.is_some(), !duplicate);
        if let Some(key) = key {
            meth.compare_member(key, ordinal, evidence.as_ref())?;
        }
        if let Some(evidence) = evidence {
            meth.push_group(evidence, group_ordinal)?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_a_bare_pair_end_blocks_an_endpoint() {
        let mut key = [0; MoleculeKey::MARKER_BYTES];
        key[MoleculeKey::END_BYTES] = 1;
        for keep in [None, Some(Capacity::new(4096).unwrap())] {
            assert_eq!(
                SortedCandidate::decode(&key, &[], &[], keep).unwrap(),
                SortedCandidate::EndpointBlocked
            );
            assert!(SortedCandidate::decode(&key, &[], &[0xff], keep).is_err());
            assert!(SortedCandidate::decode(&key, &[0; 17], &[], keep).is_err());
        }
        for kind in [0, 2, 3] {
            key[MoleculeKey::END_BYTES] = kind;
            assert!(SortedCandidate::decode(&key, &[], &[], None).is_err());
            assert_eq!(
                SortedCandidate::decode(&key, &[0; 17], &[], None).is_ok(),
                kind == 2
            );
        }
        assert!(SortedCandidate::decode(&[], &[0; 17], &[], None).is_err());
        assert!(
            SortedCandidate::decode(&[2; MoleculeKey::MAX_BYTES], &[0; 17], &[], None).is_err()
        );
    }

    #[test]
    fn copies_only_need_a_valid_rank_and_ordinal() {
        let key = &[0; MoleculeKey::MAX_BYTES];
        let ordinal = 0x0102_0304_0506_0708_u64;
        let mut tie = [0; 17];
        tie[9..].copy_from_slice(&ordinal.to_be_bytes());
        assert_eq!(
            SortedCandidate::decode(key, &tie, &[], None).unwrap(),
            SortedCandidate::Fragment {
                ordinal,
                evidence: None
            }
        );
        assert!(
            SortedCandidate::decode(key, &tie, &[], Some(Capacity::new(4096).unwrap())).is_err()
        );
        assert!(SortedCandidate::decode(key, &tie[..16], &[], None).is_err());
        assert!(SortedCandidate::decode(key, &[0; 18], &[], None).is_err());
        assert!(
            SortedCandidate::decode(key, &tie, &[0xff], Some(Capacity::new(4096).unwrap()))
                .is_err()
        );
        assert_eq!(
            SortedCandidate::decode(key, &tie, &[0xff], None).unwrap(),
            SortedCandidate::Fragment {
                ordinal,
                evidence: None
            }
        );
        tie[0] = 2;
        assert!(SortedCandidate::decode(key, &tie, &[], None).is_err());
    }

    #[test]
    fn bam_only_and_methylation_keep_the_same_high_quality_representative() {
        use crate::fragment_record::{
            AlignedInterval, AlignedOp, AlignedSource, AnalysisMode, BaseAcceptance,
            ChemistryComparison, End3p, GenomicOrientation, LibraryMetadata, RawTemplateRead,
            RunSemanticCatalog,
        };
        use crate::methylation::aggregation::BismarkCoverageConfig;
        use crate::output::{bam::BamInput, BamOutputConfig};
        use crate::reference::CanonicalReference;

        let temp = tempfile::tempdir().unwrap();
        let fasta = temp.path().join("ref.fa");
        let root = temp.path().join("ref");
        std::fs::write(&fasta, b">c\nACGA\n").unwrap();
        crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let catalog = RunSemanticCatalog::new(
            reference.reference_id(),
            AnalysisMode::MethDirectional,
            LibraryMetadata::new(false, Default::default()),
        )
        .unwrap();
        for enabled in [false, true] {
            let memory = Capacity::new(16 << 20).unwrap();
            let tracker = SpillDiskTracker::new();
            let sort = ExternalSortConfig {
                temp_root: temp.path().join("sort"),
                run_budget_divisor: 8,
                merge_fan_in: 2,
            };
            let mut bam = BamConsumer::new(
                &reference,
                &catalog,
                BamInput::Fastq,
                BamOutputConfig {
                    bam_path: temp.path().join(format!("{enabled}.bam")),
                    external_sort: sort.clone(),
                    compression_level: 1,
                    output_threads: 1,
                },
                &memory,
                &tracker,
            )
            .unwrap();
            let mut meth = enabled.then(|| {
                MolecularMethylationConsumer::new(
                    &reference,
                    BismarkCoverageConfig::cpg(None),
                    Default::default(),
                    End3p::Read,
                    &sort,
                    &memory,
                    &tracker,
                )
                .unwrap()
            });
            let mut groups =
                MoleculeConsumer::new(MoleculeGroupingPolicy::Coordinate, sort, &memory, &tracker)
                    .unwrap();
            // The first read supports an unmethylated call, but loses on quality.
            for (ordinal, bases, quality) in [(0, b"ATGA", b'5'), (1, b"ACGA", b'I')] {
                let record = FragmentRecord {
                    ordinal,
                    qname: format!("read{ordinal}").into_bytes(),
                    r1: RawTemplateRead {
                        sequence: bases.to_vec(),
                        quality: vec![quality; 4],
                        template_end: 4,
                    },
                    r2: None,
                    physical: Default::default(),
                    equal_best_distinct_identity: false,
                    search_limited: false,
                    mapq: 60,
                    sources: vec![AlignedSource {
                        contig_id: 0,
                        orientation: GenomicOrientation::Forward,
                        chemistry: ChemistryComparison::C2T,
                        mapq: 60,
                        tied: false,
                        state_dependent: false,
                        has_shared_coordinates: false,
                        acceptance: Some(BaseAcceptance::Unrivaled),
                        intervals: vec![AlignedInterval {
                            op: AlignedOp::Match { certain: true },
                            length: 4,
                            read_start: [Some(0), None],
                            reference_start: 0,
                        }],
                    }],
                };
                bam.push(bam.projector().project(&record).unwrap()).unwrap();
                let rows = groups
                    .grouping()
                    .prepare(
                        &record,
                        meth.as_mut()
                            .map(|m| || m.builder().prepare(&record, memory.limit_bytes())),
                    )
                    .unwrap();
                groups.push(rows, meth.as_mut()).unwrap();
            }
            let (summary, states) = groups.finish(Some(&mut bam), meth.as_mut()).unwrap();
            assert_eq!((summary.groups, summary.duplicates), (1, 1));
            if let Some(meth) = meth {
                let cg = meth.finish().unwrap().details.context_calls.cg;
                assert_eq!((cg.methylated, cg.unmethylated, cg.no_call), (1, 0, 0));
            }
            let path = bam.finish_with_threads(1, states).unwrap().path;
            let mut reader = noodles_bam::io::reader::Builder
                .build_from_path(path)
                .unwrap();
            reader.read_header().unwrap();
            let duplicates: Vec<_> = reader
                .records()
                .map(|r| r.unwrap().flags().is_duplicate())
                .collect();
            assert_eq!(duplicates, [true, false]);
        }
    }

    #[test]
    fn pair_and_blocking_marker_only_store_evidence_in_the_payload() {
        let mut key = [0; MoleculeKey::MAX_BYTES];
        key[MoleculeKey::END_BYTES + 1..].fill(1);
        let marker = Candidate {
            key: [1; MoleculeKey::MAX_BYTES],
            key_len: MoleculeKey::MARKER_BYTES as u8,
            payload: CandidatePayload::EndpointBlocked,
        };
        let known = MolecularEvidence::default();
        for (spill, methylation) in [(false, false), (true, false), (false, true), (true, true)] {
            let tmp = tempfile::tempdir().unwrap();
            let memory = Capacity::new(4096).unwrap();
            let config = ExternalSortConfig {
                temp_root: tmp.path().to_owned(),
                run_budget_divisor: if spill { 128 } else { 1 },
                merge_fan_in: 2,
            };
            let tracker = SpillDiskTracker::new();
            let mut sorter =
                ExternalSorter::new(CandidateCodec, &config, &memory, &tracker).unwrap();
            sorter.push(marker.clone()).unwrap();
            for (ordinal, has_confident_source, phred_total) in [
                (0, false, u64::MAX),
                (1, true, 11999),
                (100_000_000, true, 12000),
                (99_999_999, true, 12000),
            ] {
                sorter
                    .push(Candidate {
                        key,
                        key_len: key.len() as u8,
                        payload: CandidatePayload::Fragment {
                            has_confident_source,
                            phred_total,
                            ordinal,
                            evidence: methylation.then(MolecularEvidence::default),
                        },
                    })
                    .unwrap();
            }
            assert_eq!(sorter.is_in_memory(), !spill);
            let mut output = Vec::new();
            sorter
                .finish_borrowed(|sorted_key, tie, bytes| {
                    let representative = output.is_empty();
                    let row = SortedCandidate::decode(
                        sorted_key,
                        tie,
                        bytes,
                        (representative && methylation).then_some(memory),
                    )?;
                    match &row {
                        SortedCandidate::EndpointBlocked => {
                            assert_eq!(sorted_key, &marker.key[..usize::from(marker.key_len)]);
                            assert!(tie.is_empty() && bytes.is_empty());
                        }
                        SortedCandidate::Fragment { .. } => {
                            assert_eq!(sorted_key, key);
                            assert_eq!(tie.len(), 17);
                            if methylation {
                                assert_eq!(bytes, postcard::to_allocvec(&known).unwrap());
                                assert_eq!(bytes.len(), 4);
                            } else {
                                assert!(bytes.is_empty());
                            }
                        }
                    }
                    output.push(row);
                    Ok(())
                })
                .unwrap();
            let mut expected = [99_999_999, 100_000_000, 1, 0]
                .map(|ordinal| SortedCandidate::Fragment {
                    ordinal,
                    evidence: (methylation && ordinal == 99_999_999).then(|| known.clone()),
                })
                .to_vec();
            expected.push(SortedCandidate::EndpointBlocked);
            assert_eq!(output, expected);
        }
    }

    #[test]
    fn a_fragment_length_category_survives_candidate_spill() {
        let candidate = |ordinal, evidence| Candidate {
            key: [0; MoleculeKey::MAX_BYTES],
            key_len: (MoleculeKey::MARKER_BYTES + 9) as u8,
            payload: CandidatePayload::Fragment {
                has_confident_source: true,
                phred_total: 100,
                ordinal,
                evidence: Some(evidence),
            },
        };
        let known = MolecularEvidence::with_length(Some(120));
        assert_ne!(known, MolecularEvidence::default());
        let tmp = tempfile::tempdir().unwrap();
        let memory = Capacity::new(4096).unwrap();
        let config = ExternalSortConfig {
            temp_root: tmp.path().to_path_buf(),
            run_budget_divisor: 64,
            merge_fan_in: 2,
        };
        let tracker = SpillDiskTracker::new();
        let mut sorter = ExternalSorter::new(CandidateCodec, &config, &memory, &tracker).unwrap();
        let rows = [
            candidate(0, known.clone()),
            candidate(1, MolecularEvidence::default()),
        ];
        for row in &rows {
            sorter.push(row.clone()).unwrap();
        }
        assert!(!sorter.is_in_memory());
        let mut read = Vec::new();
        sorter
            .finish_borrowed(|key, tie, payload| {
                assert_eq!(key, [0; MoleculeKey::MARKER_BYTES + 9]);
                read.push(SortedCandidate::decode(key, tie, payload, Some(memory))?);
                Ok(())
            })
            .unwrap();
        assert_eq!(
            read,
            [
                SortedCandidate::Fragment {
                    ordinal: 0,
                    evidence: Some(known)
                },
                SortedCandidate::Fragment {
                    ordinal: 1,
                    evidence: Some(MolecularEvidence::default())
                },
            ]
        );
    }
}
