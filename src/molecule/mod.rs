//! One transient physical-template sort. BAM takes its duplicate states from it,
//! and methylation its molecules.

use serde::Serialize;
use std::collections::BTreeMap;

use crate::fragment_record::{
    FragmentRecord, KeyUnavailableReason, MoleculeGroupingPolicy, MoleculeKey, MoleculeKeyCounts,
    MoleculeKeyDerivability,
};
use crate::methylation::aggregation::{MolecularEvidence, MolecularMethylationConsumer};
use crate::output::{BamConsumer, BamRecord, DuplicateState, DuplicateStates};
use crate::runtime::external_sort::{
    ExternalSortConfig, ExternalSortError, ExternalSorter, SortEncoder, SortRecordCodec,
    SpillDiskTracker,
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

#[derive(Debug, Clone, PartialEq, Eq)]
struct Candidate {
    key: [u8; MoleculeKey::MAX_BYTES],
    key_len: u8,
    payload: CandidatePayload,
}

#[derive(Debug, Clone, PartialEq, Eq)]
#[cfg_attr(test, derive(Serialize))]
enum CandidatePayload {
    Fragment {
        has_confident_source: bool,
        phred_total: u64,
        ordinal: u64,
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
            CandidatePayload::Fragment { evidence, .. } => out.postcard(evidence),
            CandidatePayload::EndpointBlocked => Ok(()),
        }
    }
}

impl CandidatePayload {
    fn decode(tie: &[u8], payload: &[u8], keep_evidence: bool) -> Result<Self, String> {
        // The marker sorts before any fragment and needs no payload.
        if tie.is_empty() && payload.is_empty() {
            return Ok(Self::EndpointBlocked);
        }
        let [confidence @ 0..=1, rank @ ..] = tie else {
            return Err("invalid molecule confidence".into());
        };
        let (quality, ordinal) = rank.split_first_chunk().ok_or("short molecule rank")?;
        Ok(Self::Fragment {
            has_confident_source: *confidence == 0,
            phred_total: u64::MAX - u64::from_be_bytes(*quality),
            ordinal: u64::from_be_bytes(
                ordinal.try_into().map_err(|_| "invalid molecule ordinal")?,
            ),
            // Copies still need their ordinal for BAM and group diagnostics.
            // Only the representative contributes molecular calls.
            evidence: if keep_evidence {
                postcard::from_bytes(payload).map_err(|error| error.to_string())?
            } else {
                MolecularEvidence::default()
            },
        })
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

    pub(crate) fn spill(&mut self) -> Result<(), ExternalSortError> {
        self.sorter.as_mut().map_or(Ok(()), ExternalSorter::spill)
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
            }) => Some(evidence),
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
                evidence: meth.map(|meth| meth()).transpose()?.unwrap_or_default(),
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
    ) -> Result<(MoleculeSummary, DuplicateStates), String> {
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
            class_size_histogram: Some(BTreeMap::new()),
            key_counts: Some(MoleculeKeyCounts {
                complete: self.eligible_fragments,
                ..self.unavailable_keys
            }),
            ..Default::default()
        };
        if let Some(meth) = meth.as_deref_mut() {
            meth.set_eligible_fragments(self.eligible_fragments)?;
        }
        // Methylation accumulates counts and sorted output while we drain.
        let headroom = if meth.is_some() {
            sorter.run_share_bytes()
        } else {
            0
        };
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
                    CandidatePayload::decode(tie, bytes, false)?,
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
                *summary
                    .class_size_histogram
                    .as_mut()
                    .unwrap()
                    .entry(group.size)
                    .or_default() += 1;
                summary.groups += 1;
                group_ordinal += 1;
            }
            let Some((key, tie, bytes)) = candidate else {
                return Ok(());
            };
            let end = *key.first_chunk().expect("a key starts with an end");
            if !MoleculeKey::is_one_mate(key) {
                paired_end = Some(end);
            } else if paired_end == Some(end) {
                // A pair with this end represents the molecule. Several can
                // share the end, so the copy belongs to none in particular.
                return emit(
                    CandidatePayload::decode(tie, bytes, false)?,
                    group_ordinal,
                    DuplicateState::Duplicate,
                    states.as_mut(),
                    meth.as_deref_mut(),
                    None,
                );
            }
            let payload = CandidatePayload::decode(tie, bytes, meth.is_some())?;
            if matches!(payload, CandidatePayload::Fragment { .. }) {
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
            .finish_borrowed_with_headroom(headroom, |key, tie, payload| {
                consume(Some((key, tie, payload)))
            })
            .map_err(|error| error.to_string())?;
        consume(None)?;
        // Every group contains at least one eligible fragment.
        summary.duplicates = summary.eligible_fragments - summary.groups;
        Ok((summary, states.unwrap_or_default()))
    }
}

struct PendingGroup {
    best: CandidatePayload,
    size: u64,
}

/// Records one fragment. `key` is absent for a copy without a group of its own.
fn emit(
    candidate: CandidatePayload,
    group_ordinal: u64,
    state: DuplicateState,
    states: Option<&mut DuplicateStates>,
    meth: Option<&mut MolecularMethylationConsumer<'_>>,
    key: Option<&[u8]>,
) -> Result<(), String> {
    let CandidatePayload::Fragment {
        ordinal, evidence, ..
    } = candidate
    else {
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
        states.set(ordinal, state);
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

#[cfg(test)]
mod tests {
    use super::*;

    fn padded(bytes: &[u8]) -> [u8; MoleculeKey::MAX_BYTES] {
        let mut key = [0; MoleculeKey::MAX_BYTES];
        key[..bytes.len()].copy_from_slice(bytes);
        key
    }

    #[test]
    fn copies_only_need_a_valid_rank_and_ordinal() {
        let mut tie = [0; 17];
        tie[16] = 7;
        assert!(matches!(
            CandidatePayload::decode(&tie, &[], false).unwrap(),
            CandidatePayload::Fragment { ordinal: 7, .. }
        ));
        assert!(CandidatePayload::decode(&tie, &[], true).is_err());
        assert!(CandidatePayload::decode(&tie[..16], &[], false).is_err());
        tie[0] = 2;
        assert!(CandidatePayload::decode(&tie, &[], false).is_err());
        assert_eq!(
            CandidatePayload::decode(&[], &[], false).unwrap(),
            CandidatePayload::EndpointBlocked
        );
    }

    #[test]
    fn pair_and_blocking_marker_only_store_evidence_in_the_payload() {
        let mut key = [0; MoleculeKey::MAX_BYTES];
        key[MoleculeKey::END_BYTES + 1..].fill(1);
        let mut marker = [0; MoleculeKey::MAX_BYTES];
        marker[..MoleculeKey::MARKER_BYTES].fill(1);
        let pair = |confident, quality, ordinal| Candidate {
            key,
            key_len: key.len() as u8,
            payload: CandidatePayload::Fragment {
                has_confident_source: confident,
                phred_total: quality,
                ordinal,
                evidence: MolecularEvidence::default(),
            },
        };
        let best = pair(true, 12000, 99_999_999);
        let marker = Candidate {
            key: marker,
            key_len: MoleculeKey::MARKER_BYTES as u8,
            payload: CandidatePayload::EndpointBlocked,
        };
        // Use the previous postcard representation as the byte-count baseline.
        let old_payload = [&best, &marker]
            .into_iter()
            .map(|row| {
                postcard::to_allocvec(&(&row.key[..usize::from(row.key_len)], &row.payload))
                    .unwrap()
                    .len()
            })
            .sum::<usize>();
        let input = [
            pair(false, u64::MAX, 0),
            marker,
            pair(true, 11999, 1),
            pair(true, 12000, 100_000_000),
            best,
        ];
        let sort = |spill| {
            let tmp = tempfile::tempdir().unwrap();
            let memory = MemoryBudget::new(4096).unwrap();
            let config = ExternalSortConfig {
                temp_root: tmp.path().to_owned(),
                run_budget_divisor: if spill { 128 } else { 1 },
                merge_fan_in: 2,
            };
            let tracker = SpillDiskTracker::new();
            let mut sorter =
                ExternalSorter::new(CandidateCodec, &config, &memory, &tracker).unwrap();
            for row in &input {
                sorter.push(row.clone()).unwrap();
            }
            assert_eq!(sorter.is_in_memory(), !spill);
            let mut output = Vec::new();
            let mut pair_bytes = 0;
            sorter
                .finish_borrowed(|key, tie, bytes| {
                    let payload = CandidatePayload::decode(tie, bytes, true)?;
                    match &payload {
                        CandidatePayload::EndpointBlocked => {
                            assert!(tie.is_empty() && bytes.is_empty())
                        }
                        CandidatePayload::Fragment { evidence, .. } => {
                            assert_eq!(bytes, postcard::to_allocvec(evidence).unwrap());
                        }
                    }
                    let row = Candidate {
                        key: padded(key),
                        key_len: key.len() as u8,
                        payload,
                    };
                    if row == input[4] || row == input[1] {
                        pair_bytes += bytes.len();
                    }
                    output.push(row);
                    Ok(())
                })
                .unwrap();
            assert_eq!((old_payload, pair_bytes), (74, 4));
            output
        };
        let expected = [4, 3, 2, 0, 1].map(|i| input[i].clone());
        assert_eq!(sort(false), expected);
        assert_eq!(sort(true), expected);
    }

    #[test]
    fn a_fragment_length_category_survives_candidate_spill() {
        let candidate = |ordinal, evidence| Candidate {
            key: [0; MoleculeKey::MAX_BYTES],
            key_len: 1,
            payload: CandidatePayload::Fragment {
                has_confident_source: true,
                phred_total: 100,
                ordinal,
                evidence,
            },
        };
        let known = MolecularEvidence::with_length(Some(120));
        assert_ne!(known, MolecularEvidence::default());
        let tmp = tempfile::tempdir().unwrap();
        let memory = MemoryBudget::new(4096).unwrap();
        let config = ExternalSortConfig {
            temp_root: tmp.path().to_path_buf(),
            run_budget_divisor: 64,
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
            .finish_borrowed(|key, tie, payload| {
                read.push(Candidate {
                    key: padded(key),
                    key_len: key.len() as u8,
                    payload: CandidatePayload::decode(tie, payload, true)?,
                });
                Ok(())
            })
            .unwrap();
        assert_eq!(read, rows);
    }
}
