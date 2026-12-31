use super::molecule::{EvidenceDirection, RawCycleEvidence};
use crate::fragment_record::RawObservationKey;
use crate::input::ReadRole;
use crate::methylation::{context::Conversion, CytosineContext};
use crate::report::qc::{Counters, Rows};
use crate::runtime::{
    external_sort::{ExternalSortConfig, SpillDiskTracker},
    memory::Capacity,
};
use serde::{
    ser::{Error as _, SerializeMap},
    Serialize, Serializer,
};

/// Observation-level cycle summaries for the selected sample.
#[derive(Debug, Clone, Default, Serialize)]
pub struct MbiasData {
    pub pre_exclusion: Cycles,
    /// Distance from the far end for reads reaching it. Key 1 is the last base.
    pub far_end: Cycles,
}

#[derive(Debug, Clone, Default)]
pub struct Cycles(Rows<24>);

fn evidence(counts: [u64; 24]) -> RawCycleEvidence {
    let mut row = RawCycleEvidence::default();
    for (dst, src) in row
        .r1
        .iter_mut()
        .chain(&mut row.r2)
        .zip(counts.as_chunks::<4>().0)
    {
        [dst.c2t_m, dst.c2t_u, dst.g2a_m, dst.g2a_u] = *src;
    }
    row
}

impl Cycles {
    /// Visit occupied one-based positions in order, including the spilled tail.
    pub fn iter(&self) -> impl Iterator<Item = Result<(u64, RawCycleEvidence), String>> + '_ {
        self.0
            .iter()
            .map(|row| row.map(|(key, counts)| (key, evidence(counts))))
    }
}

impl Serialize for Cycles {
    fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        let mut map = s.serialize_map(None)?;
        for row in self.iter() {
            let (key, counts) = row.map_err(S::Error::custom)?;
            map.serialize_entry(&key, &counts)?;
        }
        map.end()
    }
}

pub(super) struct MbiasAccumulator<'a>(Counters<'a, 24, 2>);
impl<'a> MbiasAccumulator<'a> {
    pub(super) fn new(
        config: &ExternalSortConfig,
        memory: &Capacity,
        tracker: &'a SpillDiskTracker,
    ) -> Result<Self, String> {
        Ok(Self(Counters::new(config, memory, tracker)?))
    }
    fn record(
        &mut self,
        series: usize,
        raw: RawObservationKey,
        context: CytosineContext,
        chemistry: Conversion,
        direction: EvidenceDirection,
    ) -> Result<(), String> {
        let context = match context {
            CytosineContext::Cg => 0,
            CytosineContext::Chg => 1,
            CytosineContext::Chh => 2,
            CytosineContext::Unresolved => return Ok(()),
        };
        let mate = match raw.role {
            ReadRole::R1 => 0,
            ReadRole::R2 => 1,
        };
        let offset = match (chemistry, direction) {
            (Conversion::C2T, EvidenceDirection::Methylated) => 0,
            (Conversion::C2T, EvidenceDirection::Unmethylated) => 1,
            (Conversion::G2A, EvidenceDirection::Methylated) => 2,
            (Conversion::G2A, EvidenceDirection::Unmethylated) => 3,
        };
        self.0.increment(
            series,
            raw.raw_offset
                .checked_add(1)
                .ok_or("M-bias cycle overflow")?,
            (mate * 3 + context) * 4 + offset,
        )
    }
    pub(super) fn observe(
        &mut self,
        raw: RawObservationKey,
        context: CytosineContext,
        chemistry: Conversion,
        direction: EvidenceDirection,
    ) -> Result<(), String> {
        self.record(0, raw, context, chemistry, direction)
    }
    pub(super) fn observe_far_end(
        &mut self,
        position: RawObservationKey,
        context: CytosineContext,
        chemistry: Conversion,
        direction: EvidenceDirection,
    ) -> Result<(), String> {
        self.record(1, position, context, chemistry, direction)
    }
    pub(super) fn into_data(self) -> Result<MbiasData, String> {
        let [pre, far] = self.0.finish()?;
        Ok(MbiasData {
            pre_exclusion: Cycles(pre),
            far_end: Cycles(far),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn sparse_cycles_and_overflow_serialize_like_ordered_maps() {
        let (_dir, config, memory, tracker) = crate::report::qc::test_config();
        let mut total = MbiasAccumulator::new(&config, &memory, &tracker).unwrap();
        let mut expected = std::collections::BTreeMap::new();
        let mut far = std::collections::BTreeMap::new();
        for role in ReadRole::ALL {
            for raw_offset in [511, 1, 512, 4095, 2, 0, 511, 1, 512, u64::MAX - 1] {
                let raw = RawObservationKey { role, raw_offset };
                for context in [
                    CytosineContext::Cg,
                    CytosineContext::Chg,
                    CytosineContext::Chh,
                    CytosineContext::Unresolved,
                ] {
                    for chem in [Conversion::C2T, Conversion::G2A] {
                        for direction in [
                            EvidenceDirection::Methylated,
                            EvidenceDirection::Unmethylated,
                        ] {
                            total.observe(raw, context, chem, direction).unwrap();
                            super::super::molecule::add_cycle_evidence(
                                &mut expected,
                                raw,
                                context,
                                chem,
                                direction,
                            );
                            if raw_offset % 2 == 0 && role == ReadRole::R2 {
                                total
                                    .observe_far_end(raw, context, chem, direction)
                                    .unwrap();
                                super::super::molecule::add_cycle_evidence(
                                    &mut far, raw, context, chem, direction,
                                );
                            }
                        }
                    }
                }
            }
        }
        let data = total.into_data().unwrap();
        assert_eq!(
            serde_json::to_vec(&data.pre_exclusion).unwrap(),
            serde_json::to_vec(&expected).unwrap()
        );
        assert_eq!(
            serde_json::to_vec(&data.far_end).unwrap(),
            serde_json::to_vec(&far).unwrap()
        );
    }

    #[test]
    fn cycle_overflow_is_reported_before_insertion() {
        let (_dir, config, memory, tracker) = crate::report::qc::test_config();
        let mut total = MbiasAccumulator::new(&config, &memory, &tracker).unwrap();
        let raw = RawObservationKey {
            role: ReadRole::R1,
            raw_offset: u64::MAX,
        };
        assert!(total
            .observe(
                raw,
                CytosineContext::Cg,
                Conversion::C2T,
                EvidenceDirection::Methylated
            )
            .is_err());
        assert_eq!(
            serde_json::to_value(total.into_data().unwrap()).unwrap(),
            serde_json::json!({"pre_exclusion":{},"far_end":{}})
        );
    }
}
