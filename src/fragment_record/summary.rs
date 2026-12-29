//! Run-level mapping summary and counts.

use serde::{Deserialize, Serialize};

use super::{FragmentRecord, KeyUnavailableReason, PhysicalResolution};

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct MappingCounts {
    pub equal_best_distinct_identity: u64,
    pub physical: PhysicalCounts,
    pub search_limited: u64,
    pub component_confidence: ComponentCounts,
}

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct PhysicalCounts {
    pub direct_overlap_resolved: u64,
    pub adapter_resolved: u64,
    pub reference_resolved: u64,
    pub unresolved_pairs: u64,
    pub short_insert: u64,
    pub technical_observations: u64,
}

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct ComponentCounts {
    pub multi_source_fragments: u64,
    pub components: u64,
}

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct MoleculeKeyCounts {
    pub complete: u64,
    pub no_placement: u64,
    pub equal_best: u64,
    /// Always zero. The report keeps the field for its readers.
    pub source_unresolved: u64,
    pub assay_not_enabled: u64,
    pub endpoint_unresolved: u64,
}

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct MappingSummary {
    pub fragments: u64,
    pub states: [u64; 2],
    pub counts: MappingCounts,
}

fn count_record(
    counts: &mut MappingCounts,
    record: &FragmentRecord<impl std::ops::Deref<Target = [u8]>>,
) {
    counts.equal_best_distinct_identity += u64::from(record.equal_best_distinct_identity);
    counts.search_limited += u64::from(record.search_limited);
    let physical = &mut counts.physical;
    if let Some(r2) = &record.r2 {
        match record.physical.resolution {
            PhysicalResolution::DirectOverlap => physical.direct_overlap_resolved += 1,
            PhysicalResolution::AdapterSupported => physical.adapter_resolved += 1,
            PhysicalResolution::ReferenceSupported => physical.reference_resolved += 1,
            PhysicalResolution::Unresolved => physical.unresolved_pairs += 1,
            PhysicalResolution::SingleEnd => {}
        }
        let shorter = record.r1.sequence.len().min(r2.sequence.len()) as u64;
        let length = record.physical.fragment_length;
        physical.short_insert += u64::from(length.is_some_and(|length| length < shorter));
    } else if record.physical.fragment_length.is_some() {
        // An adapter is the only source of a single-end fragment length.
        physical.adapter_resolved += 1;
    }
    for read in [Some(&record.r1), record.r2.as_ref()].into_iter().flatten() {
        physical.technical_observations += read.sequence.len() as u64 - read.template_end;
    }
    if record.sources.len() > 1 {
        counts.component_confidence.multi_source_fragments += 1;
        counts.component_confidence.components += record.sources.len() as u64;
    }
}

impl MoleculeKeyCounts {
    pub(crate) fn add_unavailable(&mut self, reason: KeyUnavailableReason) {
        match reason {
            KeyUnavailableReason::NoPlacement => self.no_placement += 1,
            KeyUnavailableReason::EqualBest => self.equal_best += 1,
            KeyUnavailableReason::AssayNotEnabled => self.assay_not_enabled += 1,
            KeyUnavailableReason::EndpointUnresolved => self.endpoint_unresolved += 1,
        }
    }
}

impl MappingCounts {
    fn merge(&mut self, block: Self) {
        // Names every field, so that a new one cannot be forgotten.
        macro_rules! merge {
            ($($group:ident: $ty:ident { $($field:ident),* })*) => {$(
                let $ty { $($field,)* } = block.$group;
                $(self.$group.$field += $field;)*
            )*};
        }
        self.equal_best_distinct_identity += block.equal_best_distinct_identity;
        self.search_limited += block.search_limited;
        merge! {
            physical: PhysicalCounts {
                direct_overlap_resolved, adapter_resolved, reference_resolved,
                unresolved_pairs, short_insert, technical_observations
            }
            component_confidence: ComponentCounts { multi_source_fragments, components }
        }
    }
}

impl MappingSummary {
    /// The counts are at most the number of bases that this run has read, so
    /// they cannot overflow.
    pub(crate) fn push(&mut self, record: &FragmentRecord<impl std::ops::Deref<Target = [u8]>>) {
        count_record(&mut self.counts, record);
        record.state().tally(&mut self.states);
        self.fragments += 1;
    }

    pub(crate) fn append(&mut self, block: Self) {
        self.counts.merge(block.counts);
        for (total, value) in self.states.iter_mut().zip(block.states) {
            *total += value;
        }
        self.fragments += block.fragments;
    }
}
