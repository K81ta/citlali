//! Compact projection carried through molecule and coordinate sort runs.

use noodles_sam::alignment::record::Flags;
use serde::{Deserialize, Serialize};

use crate::fragment_record::ChemistryComparison;
use crate::fragment_record::{MappingState, MapqStatus};
use crate::runtime::external_sort::{SortEncoder, SortRecordCodec};

use super::BamOutputError;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub(super) struct ChemistryTag(u8);

impl ChemistryTag {
    const C2T: u8 = 1 << 0;
    const DNA: u8 = 1 << 1;
    const G2A: u8 = 1 << 2;
    const UNRESOLVED: u8 = 1 << 3;

    pub(super) fn add(&mut self, comparison: Option<ChemistryComparison>) {
        self.0 |= match comparison {
            Some(ChemistryComparison::C2T) => Self::C2T,
            Some(ChemistryComparison::Dna) => Self::DNA,
            Some(ChemistryComparison::G2A) => Self::G2A,
            None => Self::UNRESOLVED,
        };
    }

    pub(super) fn tag(self) -> String {
        let pairs = match self.0 & (Self::C2T | Self::DNA | Self::G2A) {
            0 => "none",
            1 => "c2t",
            2 => "dna",
            3 => "c2t+dna",
            4 => "g2a",
            5 => "c2t+g2a",
            6 => "dna+g2a",
            _ => "c2t+dna+g2a",
        };
        format!(
            "unresolved={};tuples={pairs}",
            u8::from(self.0 & Self::UNRESOLVED != 0)
        )
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) enum BamDuplicateState {
    Singleton,
    ResolvedGroup,
    Unresolved,
}
impl BamDuplicateState {
    pub(super) const fn tag(self) -> &'static str {
        match self {
            Self::Singleton => "singleton",
            Self::ResolvedGroup => "resolved_group",
            Self::Unresolved => "unresolved",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub(super) enum BamMapqStatus {
    NotApplicable,
    Calibrated,
    Uncalibrated,
}
impl From<MapqStatus> for BamMapqStatus {
    fn from(status: MapqStatus) -> Self {
        match status {
            MapqStatus::NotApplicable => Self::NotApplicable,
            MapqStatus::Calibrated(_) => Self::Calibrated,
            MapqStatus::Uncalibrated => Self::Uncalibrated,
        }
    }
}
impl BamMapqStatus {
    pub(super) const fn tag(self) -> &'static str {
        match self {
            Self::NotApplicable => "not_applicable",
            Self::Calibrated => "calibrated",
            Self::Uncalibrated => "uncalibrated",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub(super) enum CigarCode {
    M,
    I,
    D,
    S,
}

impl CigarCode {
    pub(super) const fn as_char(self) -> char {
        match self {
            Self::M => 'M',
            Self::I => 'I',
            Self::D => 'D',
            Self::S => 'S',
        }
    }

    const fn consumes_reference(self) -> bool {
        matches!(self, Self::M | Self::D)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub(super) struct CigarOp {
    pub(super) len: u32,
    pub(super) code: CigarCode,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub(super) struct ProjectedRecord {
    pub(super) qname: Vec<u8>,
    pub(super) flag: u16,
    pub(super) ref_id: i32,
    pub(super) pos: i32,
    pub(super) mapq: u8,
    pub(super) cigar: Vec<CigarOp>,
    pub(super) next_ref_id: i32,
    pub(super) next_pos: i32,
    pub(super) tlen: i32,
    pub(super) seq: Vec<u8>,
    pub(super) qual: Vec<u8>,
    pub(super) nm: Option<u32>,
    pub(super) md: Option<String>,
    pub(super) sa: Option<String>,
    pub(super) mate_cigar: Option<String>,
    pub(super) component_primary: bool,
    pub(super) state: MappingState,
    pub(super) global_ordinal: u64,
    pub(super) mate_rank: u8,
    pub(super) segment_rank: u32,
    pub(super) piece_rank: u32,
}

impl ProjectedRecord {
    pub(super) fn mapped(&self) -> bool {
        self.flag & Flags::UNMAPPED.bits() == 0
    }

    /// Exclusive end for indexing a mapped record. A zero-span CIGAR
    /// occupies one reference base for bin selection.
    pub(super) fn index_end(&self) -> Result<i64, BamOutputError> {
        let mut end = i64::from(self.pos);
        for op in &self.cigar {
            if op.code.consumes_reference() {
                end = end.checked_add(i64::from(op.len)).ok_or_else(|| {
                    BamOutputError::Projection("CIGAR reference span overflow".to_owned())
                })?;
            }
        }
        Ok(end.max(i64::from(self.pos) + 1))
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct BamProjectedRecord {
    pub(super) record: ProjectedRecord,
    pub(super) source_id: u64,
    pub(super) chemistry: ChemistryTag,
    pub(super) duplicate_state: BamDuplicateState,
    pub(super) molecular_observation: Option<[u8; 32]>,
    pub(super) mapq_state: BamMapqStatus,
    pub(super) conversion: Option<ChemistryComparison>,
    pub(super) component_confidence: Option<BamMapqStatus>,
    pub(super) equal_best: bool,
}

pub(super) struct BamProjectedRecordCodec;

impl SortRecordCodec<BamProjectedRecord> for BamProjectedRecordCodec {
    fn encode_sort_key(
        &self,
        record: &BamProjectedRecord,
        output: &mut SortEncoder<'_>,
    ) -> Result<(), postcard::Error> {
        if record.record.mapped() {
            output.push(0)?;
            output.extend(&(record.record.ref_id as u32).to_be_bytes())?;
            output.extend(&(record.record.pos as u32).to_be_bytes())?;
        } else {
            output.push(1)?;
        }
        Ok(())
    }

    fn encode_tie_key(
        &self,
        record: &BamProjectedRecord,
        output: &mut SortEncoder<'_>,
    ) -> Result<(), postcard::Error> {
        output.extend(&record.record.global_ordinal.to_be_bytes())?;
        output.push(record.record.mate_rank)?;
        output.extend(&record.record.segment_rank.to_be_bytes())?;
        output.extend(&record.record.piece_rank.to_be_bytes())?;
        Ok(())
    }

    fn encode_record(
        &self,
        record: &BamProjectedRecord,
        output: &mut SortEncoder<'_>,
    ) -> Result<(), postcard::Error> {
        output.postcard(record)
    }

    fn decode_record(&self, encoded: &[u8]) -> Result<BamProjectedRecord, String> {
        postcard::from_bytes(encoded).map_err(|error| error.to_string())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn transient_bam_codec_decodes_postcard_payload() {
        let mut chemistry = ChemistryTag::default();
        chemistry.add(Some(ChemistryComparison::G2A));
        chemistry.add(Some(ChemistryComparison::C2T));
        chemistry.add(None);
        let projected = BamProjectedRecord {
            conversion: None,
            equal_best: false,
            record: ProjectedRecord {
                qname: b"read".to_vec(),
                flag: Flags::UNMAPPED.bits(),
                ref_id: -1,
                pos: -1,
                mapq: 0,
                cigar: Vec::new(),
                next_ref_id: -1,
                next_pos: -1,
                tlen: 0,
                seq: b"ACGT".to_vec(),
                qual: vec![40; 4],
                nm: None,
                md: None,
                sa: None,
                mate_cigar: None,
                component_primary: false,
                state: MappingState::Unmapped,
                global_ordinal: 7,
                mate_rank: 0,
                segment_rank: 0,
                piece_rank: 0,
            },
            source_id: 1,
            chemistry,
            duplicate_state: BamDuplicateState::Unresolved,
            molecular_observation: Some([0x43; 32]),
            mapq_state: BamMapqStatus::NotApplicable,
            component_confidence: None,
        };

        assert_eq!(chemistry.tag(), "unresolved=1;tuples=c2t+g2a");
        let projected_bytes = postcard::to_allocvec(&projected).unwrap();
        assert_eq!(
            BamProjectedRecordCodec
                .decode_record(&projected_bytes)
                .unwrap(),
            projected
        );
    }
}
