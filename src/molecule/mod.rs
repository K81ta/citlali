//! One transient physical-template sort shared by BAM and methylation.

use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

use crate::fragment_record::{
    FragmentRecord, KeyUnavailableReason, MoleculeGroupingPolicy, MoleculeKey, MoleculeKeyCounts,
    MoleculeKeyDerivability,
};
use crate::methylation::aggregation::{
    EvidenceBuilder, MolecularEvidence, MolecularMethylationConsumer,
};
use crate::output::{BamConsumer, BamDuplicateState, BamProjectedRecord, BamProjector};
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
    /// Current coordinate-grouping key outcomes.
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
    Fragment {
        phred_total: u64,
        ordinal: u64,
        bam: Vec<BamProjectedRecord>,
        evidence: MolecularEvidence,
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
        out.extend(&candidate.key)?;
        Ok(())
    }
    fn encode_tie_key(
        &self,
        candidate: &Candidate,
        out: &mut SortEncoder<'_>,
    ) -> Result<(), postcard::Error> {
        if let CandidatePayload::Fragment {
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
        out.postcard(candidate)
    }
    fn decode_record(&self, encoded: &[u8]) -> Result<Candidate, String> {
        postcard::from_bytes(encoded).map_err(|error| error.to_string())
    }
}

pub(crate) struct MoleculeConsumer<'a> {
    sorter: Option<ExternalSorter<'a, Candidate, CandidateCodec>>,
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
    /// The second end of a pair, sorted apart from its key.
    blocked: Option<Vec<u8>>,
    candidate: Option<Candidate>,
    unavailable_key: Option<KeyUnavailableReason>,
    /// Evidence that bypasses grouping, with the ordinal of its record.
    ungrouped: Option<(MolecularEvidence, u64)>,
}

impl Prepared {
    pub(crate) fn heap_bytes(&self) -> usize {
        let mut bytes = self.blocked.as_ref().map_or(0, Vec::capacity);
        let mut bam = &self.unresolved;
        let mut evidence = self.ungrouped.as_ref().map(|(evidence, _)| evidence);
        if let Some(candidate) = &self.candidate {
            bytes += candidate.key.capacity();
            if let CandidatePayload::Fragment {
                bam: rows,
                evidence: calls,
                ..
            } = &candidate.payload
            {
                (bam, evidence) = (rows, Some(calls));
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
                if record.state == crate::fragment_record::MappingState::Mapped {
                    let evidence = meth.prepare(record)?;
                    prepared.ungrouped = Some((evidence, record.ordinal));
                } else {
                    #[cfg(feature = "diagnostics")]
                    crate::diagnostics::quantification_unavailable(record.ordinal);
                }
            }
            return Ok(prepared);
        }
        let key = match derivability {
            MoleculeKeyDerivability::Complete(key) => key,
            MoleculeKeyDerivability::Unavailable(reason) => {
                prepared.unavailable_key = Some(reason);
                prepared.unresolved = projected;
                #[cfg(feature = "diagnostics")]
                if meth.is_some() {
                    crate::diagnostics::quantification_unavailable(record.ordinal);
                }
                return Ok(prepared);
            }
        };
        prepared.blocked = key.second_end_marker();
        prepared.candidate = Some(Candidate {
            key: key.encode(),
            payload: CandidatePayload::Fragment {
                phred_total: template_phred_total(record),
                ordinal: record.ordinal,
                bam: projected,
                evidence: meth
                    .map(|meth| meth.prepare(record))
                    .transpose()?
                    .unwrap_or_default(),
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
        let blocked = prepared.blocked.map(|key| Candidate {
            key,
            payload: CandidatePayload::EndpointBlocked,
        });
        for candidate in blocked.into_iter().chain(prepared.candidate) {
            sorter.push(candidate).map_err(|error| error.to_string())?;
        }
        Ok(())
    }

    pub(crate) fn finish(
        self,
        mut bam: Option<&mut BamConsumer<'a>>,
        mut meth: Option<&mut MolecularMethylationConsumer<'a>>,
    ) -> Result<MoleculeSummary, String> {
        let Some(sorter) = self.sorter else {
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
        let mut pending = None::<PendingGroup>;
        // The end that the last pair or marker occupies.
        let mut paired_end = None::<[u8; MoleculeKey::END_BYTES]>;
        let mut consume = |candidate: Option<Candidate>| {
            // Copies follow their representative, which has the greatest
            // quality and then the first ordinal.
            if let (Some(group), Some(next)) = (&mut pending, &candidate)
                && group.key == next.key
            {
                group.size += 1;
                let copy = candidate.unwrap().payload;
                return emit(
                    copy,
                    group_ordinal,
                    BamDuplicateState::ResolvedGroup,
                    true,
                    bam.as_deref_mut(),
                    meth.as_deref_mut(),
                    Some(&group.key),
                );
            }
            if let Some(group) = pending.take() {
                emit(
                    group.best,
                    group_ordinal,
                    if group.size > 1 {
                        BamDuplicateState::ResolvedGroup
                    } else {
                        BamDuplicateState::Singleton
                    },
                    false,
                    bam.as_deref_mut(),
                    meth.as_deref_mut(),
                    Some(&group.key),
                )?;
                *summary
                    .class_size_histogram
                    .as_mut()
                    .unwrap()
                    .entry(group.size)
                    .or_default() += 1;
                summary.groups += 1;
                group_ordinal += 1;
            }
            let Some(Candidate { key, payload }) = candidate else {
                return Ok(());
            };
            let end = *key.first_chunk().expect("a key starts with an end");
            if !MoleculeKey::is_one_mate(&key) {
                paired_end = Some(end);
            } else if paired_end == Some(end) {
                // A pair with this end represents the molecule. Several can
                // share the end, so the copy belongs to none in particular.
                return emit(
                    payload,
                    group_ordinal,
                    BamDuplicateState::ResolvedGroup,
                    true,
                    bam.as_deref_mut(),
                    meth.as_deref_mut(),
                    None,
                );
            }
            if matches!(payload, CandidatePayload::Fragment { .. }) {
                pending = Some(PendingGroup {
                    key,
                    best: payload,
                    size: 1,
                });
            }
            Ok::<(), String>(())
        };
        sorter
            .finish(|candidate| consume(Some(candidate)))
            .map_err(|error| error.to_string())?;
        consume(None)?;
        // Every group contains at least one eligible fragment.
        summary.duplicates = summary.eligible_fragments - summary.groups;
        Ok(summary)
    }
}

struct PendingGroup {
    key: Vec<u8>,
    best: CandidatePayload,
    size: u64,
}

/// Writes one fragment. `key` is absent for a copy without a group of its own.
fn emit(
    candidate: CandidatePayload,
    group_ordinal: u64,
    state: BamDuplicateState,
    duplicate: bool,
    bam: Option<&mut BamConsumer<'_>>,
    meth: Option<&mut MolecularMethylationConsumer<'_>>,
    key: Option<&[u8]>,
) -> Result<(), String> {
    let CandidatePayload::Fragment {
        ordinal,
        bam: records,
        evidence,
        ..
    } = candidate
    else {
        return Ok(());
    };
    #[cfg(feature = "diagnostics")]
    if key.is_some() {
        crate::diagnostics::grouped(group_ordinal, ordinal, duplicate);
    } else {
        crate::diagnostics::represented_by_pair(ordinal);
    }
    if let Some(bam) = bam {
        bam.push_projected(records, duplicate, state)
            .map_err(|error| error.to_string())?;
    }
    if let Some(meth) = meth {
        if let Some(key) = key {
            meth.compare_member(key, ordinal, (!duplicate).then_some(&evidence))?;
        }
        if !duplicate {
            meth.push_group(evidence, group_ordinal)?;
        }
    }
    Ok(())
}

fn template_phred_total(record: &FragmentRecord) -> u64 {
    record.mapping_quality_summary().1
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_fragment_length_category_survives_candidate_spill() {
        let candidate = |ordinal, evidence| Candidate {
            key: vec![0],
            payload: CandidatePayload::Fragment {
                phred_total: 100,
                ordinal,
                bam: Vec::new(),
                evidence,
            },
        };
        let known = MolecularEvidence::with_length(Some(120));
        assert_ne!(known, MolecularEvidence::default());
        let tmp = tempfile::tempdir().unwrap();
        let memory = MemoryBudget::new(4096).unwrap();
        let config = ExternalSortConfig {
            temp_root: tmp.path().to_path_buf(),
            run_budget_divisor: 32,
            merge_fan_in: 2,
        };
        let tracker = SpillDiskTracker::new();
        let mut sorter = ExternalSorter::new(CandidateCodec, &config, &memory, &tracker).unwrap();
        let rows = [
            candidate(0, known),
            candidate(1, MolecularEvidence::default()),
        ];
        for row in &rows {
            sorter.push(row.clone()).unwrap();
        }
        assert!(!sorter.is_in_memory());
        let mut read = Vec::new();
        sorter
            .finish(|row| {
                read.push(row);
                Ok(())
            })
            .unwrap();
        assert_eq!(read, rows);
    }
}
