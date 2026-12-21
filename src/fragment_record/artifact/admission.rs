//! Allocation-free sizing of the current artifact codec's owned decode.
//!
//! Each sequence consumes its actual elements before ordinary serde deserialization.
//! A valid sequence of n elements uses at most 2*n owned slots under Vec growth;
//! nested storage is counted separately. Truncated or overflowing length hints
//! therefore fail before serde can allocate from them.

use std::fmt;
use std::marker::PhantomData;
use std::mem::size_of;

use serde::de::{Error, MapAccess, SeqAccess, Visitor};
use serde::{Deserialize, Deserializer};

use super::*;
use crate::fragment_record::*;
use crate::runtime::memory::btree_bytes;

trait Heap {
    fn heap(&self) -> usize;
    fn observations(&self) -> usize {
        0
    }
}

macro_rules! plain {
    ($($ty:ty),* $(,)?) => { $(impl Heap for $ty { fn heap(&self) -> usize { 0 } })* };
}
plain!(
    u8,
    u64,
    usize,
    RawInterval,
    EditRun,
    ObservationAnnotation,
    RawReferenceInvariant,
    BoundaryInvariant,
    SegmentTransitionKind,
    EvidenceRole,
    ComponentRawInterval,
    ComponentMapqEvidence,
    PhysicalFragmentFacts
);
impl Heap for RawAtom {
    fn heap(&self) -> usize {
        0
    }
    fn observations(&self) -> usize {
        2
    }
}
impl<T> Heap for super::compact::RowCount<T> {
    fn heap(&self) -> usize {
        if self.count == 0 {
            0
        } else {
            self.count
                .saturating_mul(2)
                .max(4)
                .saturating_mul(size_of::<T>())
        }
    }
    fn observations(&self) -> usize {
        self.count.saturating_mul(2)
    }
}

impl<T: Heap> Heap for Option<T> {
    fn heap(&self) -> usize {
        self.as_ref().map_or(0, Heap::heap)
    }
    fn observations(&self) -> usize {
        self.as_ref().map_or(0, Heap::observations)
    }
}

fn add(a: usize, b: usize) -> usize {
    a.saturating_add(b)
}

struct Seq<T, Owned = T> {
    count: usize,
    bytes: usize,
    observations: usize,
    marker: PhantomData<(T, Owned)>,
}
impl<T, Owned> Heap for Seq<T, Owned> {
    fn heap(&self) -> usize {
        self.bytes
    }
    fn observations(&self) -> usize {
        self.observations
    }
}
impl<'de, T: Deserialize<'de> + Heap, Owned> Deserialize<'de> for Seq<T, Owned> {
    fn deserialize<D: Deserializer<'de>>(de: D) -> std::result::Result<Self, D::Error> {
        struct Count<T, O>(PhantomData<(T, O)>);
        impl<'de, T: Deserialize<'de> + Heap, O> Visitor<'de> for Count<T, O> {
            type Value = Seq<T, O>;
            fn expecting(&self, f: &mut fmt::Formatter) -> fmt::Result {
                f.write_str("a sequence")
            }
            fn visit_seq<A: SeqAccess<'de>>(
                self,
                mut seq: A,
            ) -> std::result::Result<Self::Value, A::Error> {
                let mut count = 0usize;
                let mut nested = 0usize;
                let mut observations = 0usize;
                while let Some(value) = seq.next_element::<T>()? {
                    count = count
                        .checked_add(1)
                        .ok_or_else(|| A::Error::custom("sequence length overflow"))?;
                    nested = nested
                        .checked_add(value.heap())
                        .ok_or_else(|| A::Error::custom("nested allocation size overflow"))?;
                    observations = observations
                        .checked_add(value.observations())
                        .ok_or_else(|| A::Error::custom("observation count overflow"))?;
                }
                let slots = if count == 0 {
                    0
                } else {
                    count
                        .checked_mul(2)
                        .ok_or_else(|| A::Error::custom("sequence allocation size overflow"))?
                        .max(if size_of::<O>() == 1 { 8 } else { 4 })
                };
                let bytes = slots
                    .checked_mul(size_of::<O>())
                    .and_then(|n| n.checked_add(nested))
                    .ok_or_else(|| A::Error::custom("sequence allocation size overflow"))?;
                Ok(Seq {
                    count,
                    bytes,
                    observations,
                    marker: PhantomData,
                })
            }
        }
        de.deserialize_seq(Count(PhantomData))
    }
}

#[derive(Deserialize)]
#[serde(transparent)]
struct Text(#[serde(deserialize_with = "text_size")] usize);
fn text_size<'de, D: Deserializer<'de>>(de: D) -> std::result::Result<usize, D::Error> {
    struct TextSize;
    impl<'de> Visitor<'de> for TextSize {
        type Value = usize;
        fn expecting(&self, f: &mut fmt::Formatter) -> fmt::Result {
            f.write_str("a string")
        }
        fn visit_str<E: Error>(self, text: &str) -> std::result::Result<usize, E> {
            Ok(text.len())
        }
        fn visit_borrowed_str<E: Error>(self, text: &'de str) -> std::result::Result<usize, E> {
            Ok(text.len())
        }
    }
    de.deserialize_str(TextSize)
}
impl Heap for Text {
    fn heap(&self) -> usize {
        self.0
    }
}

macro_rules! layout {
    ($name:ident { $($field:ident : $ty:ty),* $(,)? } => $($heap:ident),* $(,)?) => {
        #[derive(Deserialize)]
        #[allow(dead_code)]
        struct $name { $($field: $ty),* }
        impl Heap for $name {
            fn heap(&self) -> usize { let bytes = 0usize; $(let bytes = add(bytes, self.$heap.heap());)* bytes }
            fn observations(&self) -> usize { let count = 0usize; $(let count = add(count, self.$heap.observations());)* count }
        }
    };
}

layout!(ReadLayout { sequence: Seq<u8>, quality: Seq<u8>, template_intervals: Seq<RawInterval> } => sequence, quality, template_intervals);
layout!(SegmentLayout { contig_id: u64, orientation: GenomicOrientation, reference_range: std::ops::Range<u64>,
    columns: super::compact::RowCount<(Option<RawAtom>, Option<u64>)>, edit_runs: Seq<EditRun> } => columns, edit_runs);
layout!(RepresentativeLayout { relation: FragmentRelation, objective_score: i64, query_only_insertions: Seq<RawAtom>, segments: Seq<SegmentLayout, RepresentativeSegment>,
    transitions: Seq<SegmentTransitionKind> } => query_only_insertions, segments, transitions);
layout!(CommonLayout { segment_piece_counts: Option<Seq<usize>>, transitions: Option<Seq<SegmentTransitionKind>>,
    raw_reference: super::compact::RowCount<RawReferenceInvariant>, boundaries: super::compact::RowCount<BoundaryInvariant> } => segment_piece_counts, transitions, raw_reference, boundaries);
layout!(ComponentPieceLayout { reference_range: std::ops::Range<u64>,
    shared_reference_range: Option<std::ops::Range<u64>>,
    raw_intervals: Seq<ComponentRawInterval> } => raw_intervals);
layout!(ComponentAssignmentLayout { chemistry: ChemistryComparison,
    pieces: Seq<ComponentPieceLayout, ComponentAssignmentPiece> } => pieces);
layout!(ComponentConfidenceLayout { assignment: ComponentAssignmentLayout, evidence: ComponentMapqEvidence,
    mapq_status: MapqStatus } => assignment);
layout!(RecordLayout { fragment_id: FragmentId, global_ordinal: u64, qname: Seq<u8>, r1: ReadLayout,
    r2: Option<ReadLayout>, annotations: Seq<ObservationAnnotation>, physical: PhysicalFragmentFacts, state: MappingState,
    equal_best_distinct_identity: bool, search: SearchDiagnostics, representative: Option<RepresentativeLayout>, all_best: Option<CommonLayout>, mapq_status: MapqStatus,
    mapq_evidence: Option<MapqEvidence>, component_confidence: Seq<ComponentConfidenceLayout, ComponentConfidence> }
    => qname, r1, r2, annotations, representative, all_best, component_confidence);

pub(super) fn record(bytes: &[u8]) -> Result<(usize, usize)> {
    let (layout, trailing) = postcard::take_from_bytes::<RecordLayout>(bytes).map_err(err)?;
    if !trailing.is_empty() {
        return Err(err("artifact record has trailing bytes"));
    }
    let scratch = validation_bytes(
        layout.representative.observations(),
        layout
            .all_best
            .as_ref()
            .map(|c| (c.raw_reference.count, c.boundaries.count)),
    );
    let owned = layout.heap();
    let admission = owned
        .checked_add(scratch)
        .ok_or_else(|| err("artifact decoded allocation overflow"))?;
    Ok((owned, admission))
}

pub(super) fn validation_for_record(record: &FragmentRecord) -> usize {
    let observations = record
        .representative
        .as_ref()
        .map_or(0, |r| r.max_validation_observations());
    validation_bytes(
        observations,
        record
            .all_best
            .as_ref()
            .map(|c| (c.raw_reference.len(), c.boundaries.len())),
    )
}

fn validation_bytes(observations: usize, common: Option<(usize, usize)>) -> usize {
    // Representative scratch is reserved once for at most two observations per
    // column or insertion. All-best uses two exact-size iterators in a later phase.
    let representative = observations.saturating_mul(size_of::<RawObservationKey>());
    let all_best = common.map_or(0, |(raw, boundaries)| {
        add(
            raw.saturating_mul(size_of::<&RawReferenceInvariant>()),
            boundaries.saturating_mul(size_of::<RawAtom>()),
        )
    });
    add(
        representative.max(all_best),
        2 * size_of::<super::super::MoleculeEndpoint>(),
    )
}

layout!(PolicyLayout { name: Text, parameters: [u8; 32] } => name);
layout!(CalibrationLayout {model_sha256:[u8;32],training_policy:[u8;32],split_sha256:[[u8;32];3],split_fragments:[u64;3],description:Text} => description);
layout!(PoliciesLayout { calibration:Option<CalibrationLayout>, fragment_interpretation: PolicyLayout, annotation: PolicyLayout, search: PolicyLayout,
    alignment: PolicyLayout, decision: PolicyLayout, validity_floor: PolicyLayout, mapq_policy: PolicyLayout,
    base_event_schema: PolicyLayout } => calibration, fragment_interpretation, annotation, search, alignment, decision, validity_floor, mapq_policy, base_event_schema);
layout!(AdapterLayout { role: EvidenceRole, name: Text, sequence: Text } => name, sequence);

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
#[allow(dead_code)]
struct CatalogEntryLayout {
    source_id: u64,
    sample_id: u64,
    library_id: u64,
    #[serde(default)]
    read_group: Option<Text>,
    #[serde(default)]
    sample_label: Option<Text>,
    #[serde(default)]
    library_label: Option<Text>,
    roles: Seq<EvidenceRole>,
    molecule_grouping: super::super::MoleculeGroupingPolicy,
    policies: PoliciesLayout,
    adapter_candidates: Seq<AdapterLayout, AdapterCandidateSummary>,
}
impl Heap for CatalogEntryLayout {
    fn heap(&self) -> usize {
        [
            self.read_group.heap(),
            self.sample_label.heap(),
            self.library_label.heap(),
            self.roles.heap(),
            self.policies.heap(),
            self.adapter_candidates.heap(),
        ]
        .into_iter()
        .fold(0, add)
    }
}
layout!(CatalogLayout { reference_identity: Text, producer_version: Text,
    analysis_mode: AnalysisMode, sources: Seq<CatalogEntryLayout, SourceCatalogEntry> }
    => reference_identity, producer_version, sources);

layout!(ContigLayout { internal_id: u64, name: Text, length: u64, m5: [u8; 16] } => name);
#[derive(Deserialize)]
#[allow(dead_code)]
struct HeaderLayout<'a> {
    format_version: u32,
    #[serde(borrow)]
    catalog_json: &'a [u8],
    reference_identity: Text,
    contigs: Seq<ContigLayout, ArtifactContig>,
    mapq_model_identity: Text,
}

pub(super) fn header(bytes: &[u8]) -> Result<usize> {
    let header: HeaderLayout<'_> = postcard::from_bytes(bytes).map_err(err)?;
    let catalog: CatalogLayout = serde_json::from_slice(header.catalog_json).map_err(|error| {
        err(format!(
            "cannot read fragment catalog ({error}); remap from FASTQ"
        ))
    })?;
    // Wire JSON Vec, JSON parser scratch and canonical catalog serialization
    // can coexist with both the decoded catalog and its validation tree.
    let buffers = header
        .catalog_json
        .len()
        .checked_mul(6)
        .ok_or("catalog allocation overflow")?;
    let catalog = add(
        catalog.heap(),
        btree_bytes::<u64, u64>(catalog.sources.count),
    );
    [
        buffers,
        catalog,
        header.reference_identity.heap(),
        header.contigs.heap(),
        header.mapq_model_identity.heap(),
    ]
    .into_iter()
    .try_fold(0usize, |n, value| {
        n.checked_add(value)
            .ok_or_else(|| err("header allocation overflow"))
    })
}

pub(super) fn catalog(bytes: &[u8]) -> Result<usize> {
    let catalog: CatalogLayout = serde_json::from_slice(bytes).map_err(err)?;
    Ok(add(
        catalog.heap(),
        btree_bytes::<u64, u64>(catalog.sources.count),
    ))
}

struct Map<K, V> {
    bytes: usize,
    marker: PhantomData<(K, V)>,
}
impl<K, V> Heap for Map<K, V> {
    fn heap(&self) -> usize {
        self.bytes
    }
}
impl<'de, K: Deserialize<'de>, V: Deserialize<'de>> Deserialize<'de> for Map<K, V> {
    fn deserialize<D: Deserializer<'de>>(de: D) -> std::result::Result<Self, D::Error> {
        struct Count<K, V>(PhantomData<(K, V)>);
        impl<'de, K: Deserialize<'de>, V: Deserialize<'de>> Visitor<'de> for Count<K, V> {
            type Value = Map<K, V>;
            fn expecting(&self, f: &mut fmt::Formatter) -> fmt::Result {
                f.write_str("a map")
            }
            fn visit_map<A: MapAccess<'de>>(
                self,
                mut map: A,
            ) -> std::result::Result<Self::Value, A::Error> {
                let mut count = 0usize;
                while map.next_entry::<K, V>()?.is_some() {
                    count = count
                        .checked_add(1)
                        .ok_or_else(|| A::Error::custom("map count overflow"))?;
                }
                let bytes = btree_bytes::<K, V>(count);
                if bytes == usize::MAX {
                    return Err(A::Error::custom("map allocation overflow"));
                }
                Ok(Map {
                    bytes,
                    marker: PhantomData,
                })
            }
        }
        de.deserialize_map(Count(PhantomData))
    }
}
layout!(ComponentLayout { multi_source_fragments:u64, components:u64, mapq_status:MapqStatusCounts,
    calibrated_mapq:Map<u8,u64> } => calibrated_mapq);
layout!(CountsLayout { equal_best_distinct_identity:u64, physical:PhysicalCounts, search:SearchCounts,
    component_confidence:ComponentLayout, reads_by_role: ReadCounts, molecule_keys: MoleculeKeyCounts, mapq_status: MapqStatusCounts,
    calibrated_mapq: Map<u8,u64> } => component_confidence, calibrated_mapq);
layout!(SourceAdapterLayout { source_id:u64,effective_source:Text,candidates:Seq<AdapterLayout,AdapterCandidateSummary> } => effective_source,candidates);
layout!(MappingLayout { fragments:u64,states:[u64;2],counts:CountsLayout,measurements:MappingMeasurements,
    policies:Seq<PoliciesLayout,MappingPolicyProvenance>,adapter:Seq<SourceAdapterLayout,SourceAdapterSummary> } => counts,policies,adapter);
layout!(SummaryLayout { logical_input_identity:[u8;32],total_fragments:u64,artifact_integrity:[u8;32],mapping_states:[u64;2],mapping:MappingLayout } => mapping);
pub(super) fn summary(bytes: &[u8]) -> Result<usize> {
    let layout: SummaryLayout = postcard::from_bytes(bytes).map_err(err)?;
    layout
        .heap()
        .checked_mul(2)
        .ok_or_else(|| err("summary allocation overflow"))
}
