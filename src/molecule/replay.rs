//! Reuse mask-independent membership from the native molecule sort. A compact
//! temporary plan in input order allows a sequential scan even when placements spill.
use super::*;
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::Path;

#[derive(Serialize, Deserialize)]
enum Action {
    Representative {
        group: u64,
        key: Vec<u8>,
        cuts: Vec<JunctionCut>,
    },
    Duplicate(Vec<u8>),
    Partial {
        group: u64,
        first: bool,
    },
}

#[derive(Serialize, Deserialize)]
struct Member {
    ordinal: u64,
    action: Action,
}

struct ByOrdinal;
impl SortRecordCodec<Member> for ByOrdinal {
    fn encode_sort_key(
        &self,
        m: &Member,
        out: &mut SortEncoder<'_>,
    ) -> Result<(), postcard::Error> {
        out.extend(&m.ordinal.to_be_bytes())
    }
    fn encode_record(&self, m: &Member, out: &mut SortEncoder<'_>) -> Result<(), postcard::Error> {
        out.postcard(m)
    }
    fn decode_record(&self, b: &[u8]) -> Result<Member, String> {
        postcard::from_bytes(b).map_err(|e| e.to_string())
    }
}

pub(super) struct PlanBuilder<'a>(ExternalSorter<'a, Member, ByOrdinal>);

impl PlanBuilder<'_> {
    fn push(&mut self, ordinal: u64, action: Action) -> Result<(), String> {
        self.0
            .push(Member { ordinal, action })
            .map_err(|e| e.to_string())
    }
    pub(super) fn partial(&mut self, ordinal: u64, group: u64, first: bool) -> Result<(), String> {
        self.push(ordinal, Action::Partial { group, first })
    }
    pub(super) fn duplicate(&mut self, ordinal: u64, key: &[u8]) -> Result<(), String> {
        self.push(ordinal, Action::Duplicate(key.to_vec()))
    }
    pub(super) fn representative(
        &mut self,
        ordinal: u64,
        group: u64,
        key: &[u8],
        cuts: &[JunctionCut],
    ) -> Result<(), String> {
        self.push(
            ordinal,
            Action::Representative {
                group,
                key: key.to_vec(),
                cuts: cuts.to_vec(),
            },
        )
    }
}

impl MoleculeConsumer<'_> {
    pub(crate) fn plan_record(
        &mut self,
        record: &FragmentRecord,
        key: MoleculeKeyDerivability,
    ) -> Result<(), String> {
        self.push_inner(record, key, None, None, true)
    }

    pub(crate) fn write_plan(self, path: &Path) -> Result<(), String> {
        let mut plan = PlanBuilder(
            ExternalSorter::new(ByOrdinal, &self.config, self.memory, self.spill_tracker)
                .map_err(|e| e.to_string())?,
        );
        self.finish_inner(None, None, Some(&mut plan))?;
        let mut out = BufWriter::new(File::create(path).map_err(|e| e.to_string())?);
        let mut bytes = Vec::new();
        plan.0
            .finish(|m| {
                bytes.clear();
                bytes = postcard::to_extend(&m, std::mem::take(&mut bytes))
                    .map_err(|e| e.to_string())?;
                out.write_all(&(bytes.len() as u64).to_le_bytes())
                    .and_then(|()| out.write_all(&bytes))
                    .map_err(|e| e.to_string())
            })
            .map_err(|e| e.to_string())?;
        out.flush().map_err(|e| e.to_string())
    }
}

#[derive(Serialize, Deserialize)]
struct PartialMember {
    group: u64,
    first: bool,
    evidence: MolecularEvidence,
}

struct ByGroup;
impl SortRecordCodec<PartialMember> for ByGroup {
    fn encode_sort_key(
        &self,
        member: &PartialMember,
        out: &mut SortEncoder<'_>,
    ) -> Result<(), postcard::Error> {
        out.extend(&member.group.to_be_bytes())?;
        out.push(u8::from(!member.first))
    }
    fn encode_record(
        &self,
        member: &PartialMember,
        out: &mut SortEncoder<'_>,
    ) -> Result<(), postcard::Error> {
        out.postcard(member)
    }
    fn decode_record(&self, b: &[u8]) -> Result<PartialMember, String> {
        postcard::from_bytes(b).map_err(|e| e.to_string())
    }
}

pub(crate) struct Replay<'a> {
    input: BufReader<File>,
    buffer: Vec<u8>,
    next: Option<Member>,
    partials: Vec<ExternalSorter<'a, PartialMember, ByGroup>>,
}

impl<'a> Replay<'a> {
    pub(crate) fn open(
        path: &Path,
        config: &ExternalSortConfig,
        memory: &'a MemoryBudget,
        spill: &'a SpillDiskTracker,
        masks: usize,
    ) -> Result<Self, String> {
        let mut replay = Self {
            input: BufReader::new(File::open(path).map_err(|e| e.to_string())?),
            buffer: vec![],
            next: None,
            partials: (0..masks)
                .map(|_| {
                    ExternalSorter::new(ByGroup, config, memory, spill).map_err(|e| e.to_string())
                })
                .collect::<Result<_, _>>()?,
        };
        replay.advance()?;
        Ok(replay)
    }
    fn advance(&mut self) -> Result<(), String> {
        use std::io::BufRead;
        if self.input.fill_buf().map_err(|e| e.to_string())?.is_empty() {
            self.next = None;
            return Ok(());
        }
        let mut len = [0u8; 8];
        self.input.read_exact(&mut len).map_err(|e| e.to_string())?;
        self.buffer.resize(
            usize::try_from(u64::from_le_bytes(len)).map_err(|e| e.to_string())?,
            0,
        );
        self.input
            .read_exact(&mut self.buffer)
            .map_err(|e| e.to_string())?;
        self.next = Some(postcard::from_bytes(&self.buffer).map_err(|e| e.to_string())?);
        Ok(())
    }

    pub(crate) fn push(
        &mut self,
        record: &FragmentRecord,
        src: &SourceCatalogEntry,
        masks: &mut [MolecularMethylationConsumer<'_>],
    ) -> Result<(), String> {
        let ordinal = record.global_ordinal;
        let Some(member) = self.next.take_if(|m| m.ordinal == ordinal) else {
            return Ok(());
        };
        match member.action {
            Action::Representative { group, key, cuts } => {
                for meth in masks {
                    let evidence = meth.prepare(record, src.sample_id, src.library_id, None)?;
                    meth.compare_complete_member(&key, ordinal, &cuts, Some(&evidence))?;
                    meth.push_group(evidence, group)?;
                }
            }
            Action::Duplicate(key) => {
                for meth in masks {
                    meth.compare_complete_member(&key, ordinal, &[], None)?;
                }
            }
            Action::Partial { group, first } => {
                let role = record
                    .partial_molecule_endpoint()
                    .expect("retained partial")
                    .role;
                for (partial, meth) in self.partials.iter_mut().zip(masks) {
                    let evidence =
                        meth.prepare(record, src.sample_id, src.library_id, Some(role))?;
                    partial
                        .push(PartialMember {
                            group,
                            first,
                            evidence,
                        })
                        .map_err(|e| e.to_string())?;
                }
            }
        }
        self.advance()
    }

    pub(crate) fn finish(
        self,
        masks: &mut [MolecularMethylationConsumer<'_>],
    ) -> Result<(), String> {
        for (partials, meth) in self.partials.into_iter().zip(masks) {
            let mut pending: Option<(u64, MolecularEvidence)> = None;
            // The native representative is first. Each other member only
            // intersects its retained sites; these intersections commute.
            partials
                .finish(
                    |PartialMember {
                         group, evidence, ..
                     }| {
                        if let Some((current, kept)) = &mut pending
                            && *current == group
                        {
                            kept.retain_agreement(&evidence);
                        } else if let Some((group, kept)) = pending.replace((group, evidence)) {
                            meth.push_group(kept, group)?;
                        }
                        Ok(())
                    },
                )
                .map_err(|e| e.to_string())?;
            if let Some((group, kept)) = pending {
                meth.push_group(kept, group)?;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Sort order is deliberately unrelated to input order. A blocker sorts
    // before even the highest-quality partial at the same endpoint.
    #[test]
    fn plan_keeps_duplicate_identities_and_only_unblocked_partial_members() {
        fn partial(key: u8, ordinal: u64, quality: u64) -> Candidate {
            Candidate {
                key: vec![key],
                payload: CandidatePayload::Partial {
                    phred_total: quality,
                    ordinal,
                    evidence: Default::default(),
                },
            }
        }
        let temp = tempfile::tempdir().unwrap();
        let memory = MemoryBudget::new(64 * 1024).unwrap();
        let cfg = ExternalSortConfig {
            temp_root: temp.path().to_owned(),
            run_budget_divisor: 1024,
            merge_fan_in: 2,
        };
        let spill = SpillDiskTracker::new();
        let mut sorter = ExternalSorter::new(CandidateCodec, &cfg, &memory, &spill).unwrap();
        // Complete copies 1 and 4 share a group and the best copy is not the
        // first in input order. Unblocked partial 3 outranks partial 0.
        for (ordinal, quality, low, high) in [(1, 20, 2, 5), (4, 40, 4, 7)] {
            sorter
                .push(Candidate {
                    key: vec![1],
                    payload: CandidatePayload::Complete {
                        junction_cuts: vec![JunctionCut { low, high }],
                        phred_total: quality,
                        ordinal,
                        bam: vec![],
                        evidence: Default::default(),
                    },
                })
                .unwrap();
        }
        sorter.push(partial(9, 0, 20)).unwrap();
        sorter.push(partial(8, 2, 60)).unwrap();
        sorter.push(partial(9, 3, 40)).unwrap();
        sorter
            .push(Candidate {
                key: vec![8],
                payload: CandidatePayload::EndpointBlocked,
            })
            .unwrap();
        let path = temp.path().join("plan");
        MoleculeConsumer {
            sample: 1,
            library: 1,
            sorter: Some(sorter),
            config: cfg.clone(),
            memory: &memory,
            spill_tracker: &spill,
            eligible_fragments: 2,
        }
        .write_plan(&path)
        .unwrap();
        assert!(spill.high_water_bytes() > 0);
        let mut replay = Replay::open(&path, &cfg, &memory, &spill, 1).unwrap();
        let mut rows = Vec::new();
        while let Some(m) = replay.next.take() {
            rows.push(m);
            replay.advance().unwrap();
        }
        let group_key = [vec![1], 5u64.to_be_bytes().to_vec()].concat();
        assert_eq!(
            rows.iter().map(|m| m.ordinal).collect::<Vec<_>>(),
            [0, 1, 3, 4]
        );
        assert!(matches!(
            rows[0].action,
            Action::Partial {
                group: 1,
                first: false
            }
        ));
        assert!(matches!(&rows[1].action,Action::Duplicate(key) if key==&group_key));
        assert!(matches!(
            rows[2].action,
            Action::Partial {
                group: 1,
                first: true
            }
        ));
        assert!(
            matches!(&rows[3].action,Action::Representative { group:0,key,cuts } if key==&group_key && cuts==&[JunctionCut{low:4,high:5}])
        );
    }
}
