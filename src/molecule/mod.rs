//! One transient physical-template sort shared by BAM and methylation.

use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

use crate::fragment_record::{
    FragmentRecord, JunctionCut, KeyUnavailableReason, MoleculeGroupingPolicy, MoleculeKeyCounts,
    MoleculeKeyDerivability,
};
use crate::methylation::aggregation::{
    EvidenceBuilder, MolecularEvidence, MolecularMethylationConsumer,
};
use crate::output::{BamConsumer, BamProjectedRecord, BamProjector};
use crate::runtime::external_sort::{
    ExternalSortConfig, ExternalSorter, SortEncoder, SortRecordCodec, SpillDiskTracker,
};
use crate::runtime::memory::{vec_bytes, MemoryBudget};

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize)]
pub struct MoleculeSummary {
    pub policy: crate::fragment_record::MoleculeGroupingPolicy,
    pub eligible_fragments: u64,
    pub groups: u64,
    pub duplicates: u64,
    /// Absent when grouping is disabled. Keys are family sizes.
    pub class_size_histogram: Option<BTreeMap<u64, u64>>,
    /// Current coordinate-grouping key outcomes, before partial-end handling.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub key_counts: Option<MoleculeKeyCounts>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
struct Candidate {
    key: Vec<u8>,
    payload: CandidatePayload,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
enum CandidatePayload {
    Complete {
        junction_cuts: Vec<JunctionCut>,
        phred_total: u64,
        ordinal: u64,
        bam: Vec<BamProjectedRecord>,
        evidence: MolecularEvidence,
    },
    EndpointBlocked,
    Partial {
        phred_total: u64,
        ordinal: u64,
        evidence: MolecularEvidence,
    },
}

struct CandidateCodec;
impl SortRecordCodec<Candidate> for CandidateCodec {
    fn encode_sort_key(
        &self,
        candidate: &Candidate,
        out: &mut SortEncoder<'_>,
    ) -> Result<(), postcard::Error> {
        out.extend(&candidate.key)?;
        Ok(())
    }
    fn encode_tie_key(
        &self,
        candidate: &Candidate,
        out: &mut SortEncoder<'_>,
    ) -> Result<(), postcard::Error> {
        if let CandidatePayload::Complete { junction_cuts, .. } = &candidate.payload {
            for cut in junction_cuts {
                out.extend(&cut.high.to_be_bytes())?;
            }
            for cut in junction_cuts {
                out.extend(&cut.low.to_be_bytes())?;
            }
        }
        if let CandidatePayload::Complete {
            phred_total,
            ordinal,
            ..
        }
        | CandidatePayload::Partial {
            phred_total,
            ordinal,
            ..
        } = &candidate.payload
        {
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
        out.postcard(candidate)?;
        // Append a tag only for the enabled, complete candidate. The default
        // spill encoding and grouping/rank keys have no extra bytes.
        if let CandidatePayload::Complete { evidence, .. } = &candidate.payload
            && let Some(tag) = evidence.length_tag()
        {
            out.extend(&[tag])?;
        }
        Ok(())
    }
    fn decode_record(&self, encoded: &[u8]) -> Result<Candidate, String> {
        let (mut candidate, tail): (Candidate, _) =
            postcard::take_from_bytes(encoded).map_err(|error| error.to_string())?;
        match (tail, &mut candidate.payload) {
            ([], _) => {}
            ([tag], CandidatePayload::Complete { evidence, .. }) => {
                evidence.restore_length_tag(*tag)?
            }
            _ => return Err("invalid temporary molecule candidate suffix".into()),
        }
        Ok(candidate)
    }
}

pub(crate) struct MoleculeConsumer<'a> {
    sorter: Option<ExternalSorter<'a, Candidate, CandidateCodec>>,
    config: ExternalSortConfig,
    memory: &'a MemoryBudget,
    spill_tracker: &'a SpillDiskTracker,
    eligible_fragments: u64,
    unavailable_keys: MoleculeKeyCounts,
}

impl<'a> MoleculeConsumer<'a> {
    pub(crate) fn new(
        policy: MoleculeGroupingPolicy,
        config: ExternalSortConfig,
        memory: &'a MemoryBudget,
        spill_tracker: &'a SpillDiskTracker,
    ) -> Result<Self, String> {
        Ok(Self {
            sorter: (policy == MoleculeGroupingPolicy::Coordinate)
                .then(|| ExternalSorter::new(CandidateCodec, &config, memory, spill_tracker))
                .transpose()
                .map_err(|error| error.to_string())?,
            config,
            memory,
            spill_tracker,
            eligible_fragments: 0,
            unavailable_keys: MoleculeKeyCounts::default(),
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
    /// Projections that bypass grouping.
    pub(crate) unresolved: Vec<BamProjectedRecord>,
    /// Endpoints of a complete pair, which block partial copies.
    blocked: [Option<Vec<u8>>; 2],
    candidate: Option<Candidate>,
    /// A complete key was unavailable, even if a partial endpoint was usable.
    unavailable_key: Option<KeyUnavailableReason>,
    /// Evidence that bypasses grouping, with the ordinal of its record.
    ungrouped: Option<(MolecularEvidence, u64)>,
}

impl Prepared {
    pub(crate) fn heap_bytes(&self) -> usize {
        let mut bytes: usize = self.blocked.iter().flatten().map(Vec::capacity).sum();
        let mut bam = &self.unresolved;
        let mut evidence = self.ungrouped.as_ref().map(|(evidence, _)| evidence);
        if let Some(candidate) = &self.candidate {
            bytes += candidate.key.capacity();
            match &candidate.payload {
                CandidatePayload::Complete {
                    junction_cuts,
                    bam: rows,
                    evidence: calls,
                    ..
                } => {
                    bytes += vec_bytes(junction_cuts);
                    (bam, evidence) = (rows, Some(calls));
                }
                CandidatePayload::Partial { evidence: rows, .. } => evidence = Some(rows),
                CandidatePayload::EndpointBlocked => {}
            }
        }
        let rows: usize = bam.iter().map(BamProjectedRecord::heap_bytes).sum();
        bytes + vec_bytes(bam) + rows + evidence.map_or(0, MolecularEvidence::heap_bytes)
    }
}

impl Grouping {
    /// Changes nothing but the counts in `meth`.
    pub(crate) fn prepare(
        self,
        record: &FragmentRecord,
        derivability: MoleculeKeyDerivability,
        bam: Option<BamProjector<'_>>,
        meth: Option<&mut EvidenceBuilder<'_>>,
    ) -> Result<Prepared, String> {
        let mut prepared = Prepared::default();
        let projected = match bam {
            Some(bam) => bam.project(record).map_err(|error| error.to_string())?,
            None => Vec::new(),
        };
        if !self.coordinate {
            prepared.unresolved = projected;
            if let Some(meth) = meth {
                if record.state == crate::fragment_record::MappingState::Mapped
                    && (!record.equal_best_distinct_identity || record.has_countable_tied_source())
                {
                    let evidence = meth.prepare(record, None)?;
                    prepared.ungrouped = Some((evidence, record.ordinal));
                } else {
                    #[cfg(feature = "diagnostics")]
                    crate::diagnostics::quantification_unavailable(record.ordinal);
                    meth.unavailable();
                }
            }
            return Ok(prepared);
        }
        let key = match derivability {
            MoleculeKeyDerivability::Complete(key) => key,
            MoleculeKeyDerivability::Unavailable(reason) => {
                prepared.unavailable_key = Some(reason);
                prepared.unresolved = projected;
                if let Some(meth) = meth {
                    if matches!(
                        reason,
                        KeyUnavailableReason::EndpointUnresolved | KeyUnavailableReason::EqualBest
                    ) && let Some(endpoint) = record.partial_molecule_endpoint()
                    {
                        let evidence = meth.prepare(record, Some(endpoint.role))?;
                        prepared.candidate = Some(Candidate {
                            key: endpoint.collision_key(),
                            payload: CandidatePayload::Partial {
                                phred_total: template_phred_total(record),
                                ordinal: record.ordinal,
                                evidence,
                            },
                        });
                    } else {
                        #[cfg(feature = "diagnostics")]
                        crate::diagnostics::quantification_unavailable(record.ordinal);
                        meth.unavailable();
                    }
                }
                return Ok(prepared);
            }
        };
        let (encoded, junction_cuts) = key.encode_for_grouping();
        let evidence = if let Some(meth) = meth {
            if record.r2.is_some() {
                for (blocked, endpoint) in prepared.blocked.iter_mut().zip(key.endpoints) {
                    *blocked = Some(endpoint.collision_key());
                }
            }
            meth.prepare(record, None)?
        } else {
            MolecularEvidence::default()
        };
        prepared.candidate = Some(Candidate {
            key: encoded,
            payload: CandidatePayload::Complete {
                junction_cuts,
                phred_total: template_phred_total(record),
                ordinal: record.ordinal,
                bam: projected,
                evidence,
            },
        });
        Ok(prepared)
    }
}

impl<'a> MoleculeConsumer<'a> {
    /// Takes all but the unresolved projections.
    pub(crate) fn push(
        &mut self,
        prepared: Prepared,
        meth: Option<&mut MolecularMethylationConsumer<'a>>,
    ) -> Result<(), String> {
        if let Some((evidence, ordinal)) = prepared.ungrouped {
            let meth = meth.expect("evidence has a consumer");
            meth.compare_complete_member(&ordinal.to_be_bytes(), ordinal, &[], Some(&evidence))?;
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
        let blocked = prepared.blocked.into_iter().flatten().map(|key| Candidate {
            key,
            payload: CandidatePayload::EndpointBlocked,
        });
        for candidate in blocked.chain(prepared.candidate) {
            self.eligible_fragments += u64::from(matches!(
                candidate.payload,
                CandidatePayload::Complete { .. }
            ));
            sorter.push(candidate).map_err(|error| error.to_string())?;
        }
        Ok(())
    }

    pub(crate) fn finish(
        self,
        mut bam: Option<&mut BamConsumer<'a>>,
        mut meth: Option<&mut MolecularMethylationConsumer<'a>>,
    ) -> Result<MoleculeSummary, String> {
        let Some(mut sorter) = self.sorter else {
            return Ok(MoleculeSummary {
                policy: MoleculeGroupingPolicy::None,
                eligible_fragments: self.eligible_fragments,
                groups: self.eligible_fragments,
                ..Default::default()
            });
        };
        let mut summary = MoleculeSummary {
            policy: MoleculeGroupingPolicy::Coordinate,
            eligible_fragments: self.eligible_fragments,
            class_size_histogram: Some(BTreeMap::new()),
            key_counts: Some(MoleculeKeyCounts {
                complete: self.eligible_fragments,
                ..self.unavailable_keys
            }),
            ..Default::default()
        };
        let mut group_ordinal = 0_u64;
        loop {
            let mut pending = None::<PendingGroup>;
            let mut deferred = None;
            let mut consume = |candidate: Option<Candidate>| {
                let next = match (pending.as_mut(), candidate) {
                    (Some(group), Some(next)) if group.same_prefix(&next) => {
                        if group.accepts(&next) {
                            if let Some(duplicate) = group.join(next) {
                                emit(
                                    duplicate,
                                    group_ordinal,
                                    true,
                                    true,
                                    bam.as_deref_mut(),
                                    meth.as_deref_mut(),
                                    Some((&group.best.key, &group.cuts)),
                                )?;
                            }
                            return Ok(());
                        }
                        // Another cut axis can make this candidate incompatible
                        // while a later candidate still intersects the group.
                        if group.cuts.len() > 1 {
                            let sorter = match &mut deferred {
                                Some(sorter) => sorter,
                                None => deferred.insert(
                                    ExternalSorter::new(
                                        CandidateCodec,
                                        &self.config,
                                        self.memory,
                                        self.spill_tracker,
                                    )
                                    .map_err(|error| error.to_string())?,
                                ),
                            };
                            sorter.push(next).map_err(|error| error.to_string())?;
                            return Ok(());
                        }
                        Some(next)
                    }
                    (_, next) => next,
                };
                let Some(group) = std::mem::replace(&mut pending, next.map(PendingGroup::new))
                else {
                    return Ok(());
                };

                let complete = matches!(group.best.payload, CandidatePayload::Complete { .. });
                let partial = matches!(group.best.payload, CandidatePayload::Partial { .. });
                let key = complete.then_some((group.best.key.as_slice(), group.cuts.as_slice()));
                emit(
                    group.best.payload,
                    group_ordinal,
                    false,
                    group.size > 1,
                    bam.as_deref_mut(),
                    meth.as_deref_mut(),
                    key,
                )?;
                if complete {
                    *summary
                        .class_size_histogram
                        .as_mut()
                        .unwrap()
                        .entry(group.size)
                        .or_default() += 1;
                    summary.groups += 1;
                }
                group_ordinal += u64::from(complete || partial);
                Ok::<(), String>(())
            };
            sorter
                .finish(|candidate| consume(Some(candidate)))
                .map_err(|error| error.to_string())?;
            consume(None)?;
            // Each pass emits at least the group headed by the first
            // candidate for every deferred prefix.
            let Some(next) = deferred else { break };
            sorter = next;
        }
        // A complete group contains at least one eligible fragment; the sort
        // emits every complete candidate at most once, including deferred passes.
        summary.duplicates = summary.eligible_fragments - summary.groups;
        Ok(summary)
    }
}

struct PendingGroup {
    best: Candidate,
    size: u64,
    group_prefix_len: usize,
    /// Each admitted copy permits every position in these intersections.
    cuts: Vec<JunctionCut>,
}

impl PendingGroup {
    fn new(mut best: Candidate) -> Self {
        let group_prefix_len = best.key.len();
        let cuts = match &mut best.payload {
            CandidatePayload::Complete { junction_cuts, .. } => {
                // Equal upper bounds sort together. A group started at these
                // bounds admits every subsequent candidate with the same bounds.
                for cut in &*junction_cuts {
                    best.key.extend_from_slice(&cut.high.to_be_bytes());
                }
                std::mem::take(junction_cuts)
            }
            _ => Vec::new(),
        };
        Self {
            best,
            size: 1,
            group_prefix_len,
            cuts,
        }
    }

    fn same_prefix(&self, next: &Candidate) -> bool {
        self.best.key[..self.group_prefix_len] == next.key
    }

    fn accepts(&self, next: &Candidate) -> bool {
        match &next.payload {
            CandidatePayload::Complete { junction_cuts, .. } => junction_cuts
                .iter()
                .zip(&self.cuts)
                .all(|(&cut, &allowed)| !cut.intersection(allowed).is_empty()),
            _ => true,
        }
    }

    fn join(&mut self, next: Candidate) -> Option<CandidatePayload> {
        let mut next = next.payload;
        #[cfg(feature = "diagnostics")]
        if let CandidatePayload::Partial { ordinal, .. } = &next {
            let blocked = !matches!(self.best.payload, CandidatePayload::Partial { .. });
            crate::diagnostics::partial_joined(*ordinal, blocked);
        }
        match (&mut self.best.payload, &next) {
            (
                CandidatePayload::Complete {
                    phred_total: best_phred,
                    ordinal: best_ordinal,
                    ..
                },
                CandidatePayload::Complete {
                    junction_cuts,
                    phred_total,
                    ordinal,
                    ..
                },
            ) => {
                for (allowed, &cut) in self.cuts.iter_mut().zip(junction_cuts) {
                    *allowed = allowed.intersection(cut);
                }
                self.size += 1;
                if (*phred_total, std::cmp::Reverse(*ordinal))
                    > (*best_phred, std::cmp::Reverse(*best_ordinal))
                {
                    std::mem::swap(&mut self.best.payload, &mut next);
                }
                Some(next)
            }
            (
                CandidatePayload::Partial { evidence: kept, .. },
                CandidatePayload::Partial { evidence, .. },
            ) => {
                // Keep the best-ranked partial copy and only its sites that
                // agree with every possible copy.
                kept.retain_agreement(evidence);
                None
            }
            _ => {
                self.best.payload = CandidatePayload::EndpointBlocked;
                None
            }
        }
    }
}

fn emit(
    candidate: CandidatePayload,
    group_ordinal: u64,
    duplicate: bool,
    grouped: bool,
    bam: Option<&mut BamConsumer<'_>>,
    meth: Option<&mut MolecularMethylationConsumer<'_>>,
    key: Option<(&[u8], &[JunctionCut])>,
) -> Result<(), String> {
    #[cfg(feature = "diagnostics")]
    if let CandidatePayload::Complete { ordinal, .. } | CandidatePayload::Partial { ordinal, .. } =
        &candidate
    {
        crate::diagnostics::grouped(group_ordinal, *ordinal, duplicate);
    }
    match candidate {
        CandidatePayload::Complete {
            bam: records,
            evidence,
            ordinal,
            ..
        } => {
            if let Some(bam) = bam {
                bam.push_projected(
                    records,
                    duplicate,
                    if grouped {
                        crate::output::BamDuplicateState::ResolvedGroup
                    } else {
                        crate::output::BamDuplicateState::Singleton
                    },
                )
                .map_err(|error| error.to_string())?;
            }
            if let Some(meth) = meth {
                if let Some((key, cuts)) = key {
                    meth.compare_complete_member(
                        key,
                        ordinal,
                        cuts,
                        (!duplicate).then_some(&evidence),
                    )?;
                }
                if !duplicate {
                    meth.push_group(evidence, group_ordinal)?;
                }
            }
        }
        CandidatePayload::Partial { evidence, .. } => {
            // Partial candidates enter the sort only during Meth export.
            meth.expect("partial evidence requires a methylation consumer")
                .push_group(evidence, group_ordinal)?;
        }
        CandidatePayload::EndpointBlocked => {}
    }
    Ok(())
}

fn template_phred_total(record: &FragmentRecord) -> u64 {
    record.mapping_quality_summary().1
}

#[cfg(test)]
mod tests {
    use super::*;

    fn candidate(first: (u64, u64), second: (u64, u64), ordinal: u64) -> Candidate {
        Candidate {
            key: vec![0],
            payload: CandidatePayload::Complete {
                junction_cuts: [first, second]
                    .map(|(low, high)| JunctionCut { low, high })
                    .to_vec(),
                phred_total: 100,
                ordinal,
                bam: Vec::new(),
                evidence: MolecularEvidence::default(),
            },
        }
    }

    #[test]
    fn optional_fragment_length_survives_candidate_spill_without_a_default_payload_change() {
        let (mut first, second) = (candidate((5, 5), (6, 6), 0), candidate((5, 5), (6, 6), 1));
        let payload = postcard::to_allocvec(&first).unwrap();
        let CandidatePayload::Complete { evidence, .. } = &mut first.payload else {
            unreachable!()
        };
        evidence.restore_length_tag(1).unwrap();
        assert_eq!(payload, postcard::to_allocvec(&first).unwrap());
        let mut invalid = payload.clone();
        invalid.push(5);
        assert!(CandidateCodec.decode_record(&invalid).is_err());
        invalid.extend([0]);
        assert!(CandidateCodec.decode_record(&invalid).is_err());
        let tmp = tempfile::tempdir().unwrap();
        let memory = MemoryBudget::new(4096).unwrap();
        let config = ExternalSortConfig {
            temp_root: tmp.path().to_path_buf(),
            run_budget_divisor: 32,
            merge_fan_in: 2,
        };
        let tracker = SpillDiskTracker::new();
        let mut sorter = ExternalSorter::new(CandidateCodec, &config, &memory, &tracker).unwrap();
        sorter.push(first).unwrap();
        sorter.push(second).unwrap();
        assert!(!sorter.is_in_memory());
        let mut tags = Vec::new();
        sorter
            .finish(|row| {
                let CandidatePayload::Complete {
                    ordinal, evidence, ..
                } = row.payload
                else {
                    unreachable!()
                };
                tags.push((ordinal, evidence.length_tag()));
                Ok(())
            })
            .unwrap();
        assert_eq!(tags, [(0, Some(1)), (1, None)]);
    }

    #[test]
    fn every_junction_must_keep_a_common_cut() {
        let mut group = PendingGroup::new(candidate((5, 5), (4, 5), 1));
        let key = group.best.key.clone();
        let overlapping = candidate((5, 6), (5, 6), 0);
        assert!(group.accepts(&overlapping));
        let duplicate = group.join(overlapping);
        assert!(matches!(
            duplicate,
            Some(CandidatePayload::Complete { ordinal: 1, .. })
        ));
        assert_eq!(group.best.key, key);
        // The third candidate overlaps the second, but has no cut in
        // common with the group at the second junction.
        assert!(!group.accepts(&candidate((5, 7), (6, 6), 2)));
    }

    #[test]
    fn interleaved_cuts_do_not_close_a_multijunction_group() {
        let temporary = tempfile::tempdir().unwrap();
        let memory = MemoryBudget::new(4096).unwrap();
        let config = ExternalSortConfig {
            temp_root: temporary.path().to_path_buf(),
            run_budget_divisor: 32,
            merge_fan_in: 2,
        };
        let spill_tracker = SpillDiskTracker::new();
        let mut sorter =
            ExternalSorter::new(CandidateCodec, &config, &memory, &spill_tracker).unwrap();
        sorter.push(candidate((5, 5), (6, 6), 0)).unwrap();
        sorter.push(candidate((5, 5), (8, 8), 1)).unwrap();
        sorter.push(candidate((5, 6), (6, 6), 2)).unwrap();
        assert!(!sorter.is_in_memory());
        let summary = MoleculeConsumer {
            sorter: Some(sorter),
            config,
            memory: &memory,
            spill_tracker: &spill_tracker,
            eligible_fragments: 3,
            unavailable_keys: MoleculeKeyCounts::default(),
        }
        .finish(None, None)
        .unwrap();
        assert_eq!(summary.groups, 2);
        assert_eq!(summary.duplicates, 1);
        assert_eq!(
            summary.class_size_histogram,
            Some(BTreeMap::from([(1, 1), (2, 1)]))
        );
    }
}
