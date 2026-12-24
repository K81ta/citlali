//! Direct FragmentRecord methylation evidence and site reduction.
use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::fragment_record::{
    ChemistryComparison, End3p, EndLengths, FragmentEndIntervals, FragmentRecord,
    GenomicOrientation, RawObservation, RawObservationKey, SamePhysicalInvariant,
};
use crate::input::ReadRole;
use crate::methylation::{
    context::{reference_context, Conversion},
    CytosineContext,
};
use crate::reference::CanonicalReference;
use crate::runtime::external_sort::{
    ExternalSortConfig, ExternalSorter, SortEncoder, SortRecordCodec, SpillDiskTracker,
};
use crate::runtime::memory::{vec_bytes, MemoryBudget, MemoryCredit};

use super::call_records::{CallRecords, GroupCalls, Item, Locus};
use super::coverage::{CoverageWriter, TableStats};
use super::fragment_length::{LengthBin, LengthCpg};
use super::mbias::{MbiasAccumulator, MbiasData};
use super::pat::{PatOutput, PatStats};
use super::{BismarkCoverageConfig, MethylationSiteKey};

// ln(19) in Q32: a provisional equal-prior 95% odds threshold.
const CALL_THRESHOLD_Q32: i128 = 12_646_269_121;

const PHRED_WEIGHT_Q32: [u64; 94] = [
    0,
    0,
    2415001112,
    4698107294,
    6493863645,
    8030620015,
    9409823049,
    10685321738,
    11889001150,
    13041182485,
    14155511552,
    15241510020,
    16306016113,
    17354050017,
    18389360212,
    19414782707,
    20432485326,
    21444138553,
    22451037822,
    23454192753,
    24454393328,
    25452259602,
    26448279460,
    27442837542,
    28436237562,
    29428719628,
    30420473752,
    31411650415,
    32402368864,
    33392723646,
    34382789747,
    35372626660,
    36362281600,
    37351792042,
    38341187733,
    39330492295,
    40319724483,
    41308899188,
    42298028239,
    43287121028,
    44276185015,
    45265226126,
    46254249065,
    47243257571,
    48232254613,
    49221242548,
    50210223250,
    51199198206,
    52188168599,
    53177135366,
    54166099254,
    55155060855,
    56144020639,
    57132978979,
    58121936174,
    59110892458,
    60099848018,
    61088803004,
    62077757534,
    63066711701,
    64055665580,
    65044619230,
    66033572699,
    67022526023,
    68011479233,
    69000432352,
    69989385398,
    70978338387,
    71967291331,
    72956244238,
    73945197116,
    74934149971,
    75923102809,
    76912055631,
    77901008443,
    78889961245,
    79878914040,
    80867866829,
    81856819614,
    82845772395,
    83834725173,
    84823677949,
    85812630723,
    86801583496,
    87790536267,
    88779489038,
    89768441808,
    90757394577,
    91746347346,
    92735300114,
    93724252883,
    94713205650,
    95702158418,
    96691111186,
];

#[derive(Debug, Clone, Copy, Default, serde::Serialize)]
pub struct ContextCallCounts {
    pub methylated: u64,
    pub unmethylated: u64,
    pub no_call: u64,
    pub callable_sites: u64,
}

impl ContextCallCounts {
    fn add_site(&mut self, methylated: u64, unmethylated: u64, no_call: u64) {
        self.methylated += methylated;
        self.unmethylated += unmethylated;
        self.no_call += no_call;
        self.callable_sites += u64::from(methylated != 0 || unmethylated != 0);
    }
}

#[derive(Debug, Clone, Copy, Default, serde::Serialize)]
pub struct ContextBreakdown {
    pub cg: ContextCallCounts,
    pub chg: ContextCallCounts,
    pub chh: ContextCallCounts,
    pub unresolved: ContextCallCounts,
}

impl ContextBreakdown {
    fn get_mut(&mut self, context: CytosineContext) -> &mut ContextCallCounts {
        match context {
            CytosineContext::Cg => &mut self.cg,
            CytosineContext::Chg => &mut self.chg,
            CytosineContext::Chh => &mut self.chh,
            CytosineContext::Unresolved => &mut self.unresolved,
        }
    }
}

#[derive(Debug, Clone, Copy, Default, serde::Serialize)]
pub struct ChemistryEvidenceCounts {
    pub c2t_m: u64,
    pub c2t_u: u64,
    pub g2a_m: u64,
    pub g2a_u: u64,
}

impl ChemistryEvidenceCounts {
    fn add(&mut self, chemistry: Conversion, direction: EvidenceDirection) {
        let count = match (chemistry, direction) {
            (Conversion::C2T, EvidenceDirection::Methylated) => &mut self.c2t_m,
            (Conversion::C2T, EvidenceDirection::Unmethylated) => &mut self.c2t_u,
            (Conversion::G2A, EvidenceDirection::Methylated) => &mut self.g2a_m,
            (Conversion::G2A, EvidenceDirection::Unmethylated) => &mut self.g2a_u,
        };
        *count += 1;
    }
}

#[derive(Debug, Clone, Copy, Default, serde::Serialize)]
pub struct RawCycleEvidence {
    /// Array index 0 = CG, 1 = CHG, 2 = CHH.
    pub r1: [ChemistryEvidenceCounts; 3],
    pub r2: [ChemistryEvidenceCounts; 3],
}

impl RawCycleEvidence {
    pub(super) fn add(&mut self, other: Self) {
        let totals = self.r1.iter_mut().chain(&mut self.r2);
        for (total, counts) in totals.zip(other.r1.into_iter().chain(other.r2)) {
            total.c2t_m += counts.c2t_m;
            total.c2t_u += counts.c2t_u;
            total.g2a_m += counts.g2a_m;
            total.g2a_u += counts.g2a_u;
        }
    }
}

#[derive(Debug, Clone, Default, serde::Serialize)]
pub struct MethylationDetails {
    pub context_calls: ContextBreakdown,
    pub site_depth_histogram: BTreeMap<u64, u64>,
    pub whole_confidence_rejected_fragments: u64,
    pub component_confidence_rejected_fragments: u64,
}

#[derive(Debug, Clone, Copy, Serialize)]
pub struct MethylationSettings {
    pub coverage_target: super::CoverageTarget,
    pub ignore: EndLengths,
    pub ignore_3p: EndLengths,
    /// Where `ignore_3p` starts. The saved trim keeps its own choice.
    pub end_3p: End3p,
    pub end_excluded_bases: [u64; 2],
    #[serde(skip_serializing_if = "is_zero_pair")]
    pub end_excluded_bases_3p: [u64; 2],
}

fn is_zero_pair(ends: &[u64; 2]) -> bool {
    *ends == [0; 2]
}

#[derive(Debug, Clone, Default)]
pub struct MolecularMethylationMetrics {
    pub fragments: u64,
    pub unavailable_keys: u64,
    pub confidence_rejected_fragments: u64,
    pub evidence_rows: u64,
    pub molecule_site_calls: u64,
    pub no_calls: u64,
    pub sites: u64,
    pub details: MethylationDetails,
    pub path: Option<std::path::PathBuf>,
    pub coverage_sha256: Option<[u8; 32]>,
    pub(crate) pat: Option<PatStats>,
    pub(crate) cx_report: Option<TableStats>,
    pub(crate) cpg_report: Option<TableStats>,
    pub(crate) merged_coverage: Option<TableStats>,
    pub mbias: Option<MbiasData>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub(super) enum EvidenceDirection {
    Methylated,
    Unmethylated,
}

pub(super) fn add_cycle_evidence(
    table: &mut BTreeMap<u64, RawCycleEvidence>,
    raw: RawObservationKey,
    context: CytosineContext,
    chemistry: Conversion,
    direction: EvidenceDirection,
) {
    let index = match context {
        CytosineContext::Cg => 0,
        CytosineContext::Chg => 1,
        CytosineContext::Chh => 2,
        CytosineContext::Unresolved => return,
    };
    let summary = table.entry(raw.raw_offset + 1).or_default();
    let counts = match raw.role {
        ReadRole::R1 => &mut summary.r1[index],
        ReadRole::R2 => &mut summary.r2[index],
    };
    counts.add(chemistry, direction);
}

fn observation_direction(
    raw: &RawObservation,
    orientation: GenomicOrientation,
    chemistry: Conversion,
) -> Option<EvidenceDirection> {
    let base = crate::methylation::context::reference_strand_base(raw, orientation)?;
    let (unconverted, converted) = chemistry.bases();
    if base == unconverted {
        Some(EvidenceDirection::Methylated)
    } else if base == converted {
        Some(EvidenceDirection::Unmethylated)
    } else {
        None
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
struct RawMethylationEvidence {
    quality: u8,
    direction: EvidenceDirection,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
struct EvidenceRow {
    tile: Tile,
    site: Site,
    partial: PartialSite,
    observations: [Option<RawMethylationEvidence>; 2],
    raw: Option<RawKeys>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
enum PartialSite {
    Overlap {
        fragment_length: u64,
        fragment_offset: u64,
        reverse: bool,
    },
    Separated {
        raw: RawObservationKey,
        reverse: bool,
    },
    Opposite {
        raw: RawObservationKey,
        reverse: bool,
        minimum_length: u64,
    },
}

impl PartialSite {
    fn from_raw(
        raw: RawObservationKey,
        orientation: GenomicOrientation,
        length: u64,
    ) -> Option<Self> {
        let opposite_offset = length.checked_sub(1)?.checked_sub(raw.raw_offset)?;
        Some(Self::Overlap {
            fragment_length: length,
            fragment_offset: match raw.role {
                ReadRole::R1 => raw.raw_offset,
                ReadRole::R2 => opposite_offset,
            },
            reverse: orientation == GenomicOrientation::Reverse,
        })
    }

    fn from_separated_opposite(
        raw: RawObservationKey,
        reverse: bool,
        minimum_length: u64,
    ) -> Option<Self> {
        let distance = minimum_length - 1 - raw.raw_offset;
        // The same physical CpG always has the same nearer end, even when
        // observed from the other mate. R1 owns an exact midpoint.
        (raw.raw_offset < distance || (raw.raw_offset == distance && raw.role == ReadRole::R1))
            .then_some(Self::Opposite {
                raw,
                reverse,
                minimum_length,
            })
    }

    fn collision_position(self) -> (ReadRole, u64, bool) {
        match self {
            Self::Overlap {
                fragment_length,
                fragment_offset,
                reverse,
            } => {
                let other = fragment_length - 1 - fragment_offset;
                let (role, raw_offset) = if fragment_offset <= other {
                    (ReadRole::R1, fragment_offset)
                } else {
                    (ReadRole::R2, other)
                };
                (role, raw_offset, reverse)
            }
            Self::Separated { raw, reverse } | Self::Opposite { raw, reverse, .. } => {
                (raw.role, raw.raw_offset, reverse)
            }
        }
    }
}

fn signed_weight(observations: &[Option<RawMethylationEvidence>; 2]) -> i128 {
    observations
        .iter()
        .flatten()
        .map(|observation| {
            let weight = i128::from(PHRED_WEIGHT_Q32[usize::from(observation.quality)]);
            if observation.direction == EvidenceDirection::Methylated {
                weight
            } else {
                -weight
            }
        })
        .sum()
}

impl EvidenceRow {
    fn signed_weight(&self) -> i128 {
        signed_weight(&self.observations)
    }

    fn agrees_at_partial_site(&self, other: &Self) -> bool {
        // A weak agreeing copy cannot veto a strong representative. Only
        // the representative's own observations contribute to the odds.
        self.same_partial_site(other)
            && self.signed_weight().signum() == other.signed_weight().signum()
    }

    fn same_partial_site(&self, other: &Self) -> bool {
        let same_position = match (self.partial, other.partial) {
            (a @ PartialSite::Opposite { .. }, b @ PartialSite::Opposite { .. }) => {
                a.collision_position() == b.collision_position()
            }
            (a, b) => a == b,
        };
        same_position && self.tile == other.tile && self.site == other.site
    }
}

/// The raw position of each observation in a row.
type RawKeys = [Option<RawObservationKey>; 2];

// Kept only when M-bias needs the identity of an agreeing observation.
#[derive(Default)]
struct SupportCandidates {
    by_direction: [Option<(u8, RawObservationKey)>; 2],
}

impl SupportCandidates {
    fn observe(&mut self, observations: &[Option<RawMethylationEvidence>; 2], raw: RawKeys) {
        for (&observation, raw) in observations.iter().zip(raw) {
            if let (Some(observation), Some(raw)) = (observation, raw) {
                select_support(
                    &mut self.by_direction[observation.direction as usize],
                    observation.quality,
                    raw,
                );
            }
        }
    }

    fn select(self, direction: EvidenceDirection) -> Option<RawObservationKey> {
        self.by_direction[direction as usize].map(|(_, raw)| raw)
    }
}

#[derive(Debug, Default, Clone, PartialEq, Eq, Serialize, Deserialize)]
enum SiteDetails {
    #[default]
    None,
    // One raw position for each resolved M/U call, in tile/call order.
    Contributors(Vec<RawObservationKey>),
    Partial(Vec<EvidenceRow>),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
struct Tile {
    sample: u64,
    library: u64,
    contig: u64,
    start: u64,
}

const TILE_SIZE: u64 = 1024;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
struct Site {
    offset: u16,
    orientation: GenomicOrientation,
    context: CytosineContext,
}

impl Tile {
    fn key(self, site: Site) -> MethylationSiteKey {
        MethylationSiteKey {
            sample_id: crate::input::SampleId::new(self.sample),
            contig_id: self.contig,
            reference_coordinate: self.start + u64::from(site.offset),
            genomic_orientation: site.orientation,
            context: site.context,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
enum MolecularState {
    Methylated,
    Unmethylated,
    NoCall,
}

impl MolecularState {
    fn from_weight(weight: i128) -> Self {
        if weight >= CALL_THRESHOLD_Q32 {
            Self::Methylated
        } else if weight <= -CALL_THRESHOLD_Q32 {
            Self::Unmethylated
        } else {
            Self::NoCall
        }
    }

    fn support_direction(self, site: Site) -> Option<EvidenceDirection> {
        match (site.context, self) {
            (CytosineContext::Unresolved, _) | (_, Self::NoCall) => None,
            (_, Self::Methylated) => Some(EvidenceDirection::Methylated),
            (_, Self::Unmethylated) => Some(EvidenceDirection::Unmethylated),
        }
    }

    #[cfg(feature = "diagnostics")]
    fn trace(self, group: u64, tile: Tile, site: Site, kind: crate::diagnostics::Attribution) {
        if site.context == CytosineContext::Cg {
            crate::diagnostics::cpg_call(
                group,
                tile.contig,
                tile.start + u64::from(site.offset),
                site.orientation,
                match self {
                    Self::Methylated => Some(true),
                    Self::Unmethylated => Some(false),
                    Self::NoCall => None,
                },
                kind,
            );
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
struct TileCalls {
    #[cfg(feature = "diagnostics")]
    group: u64,
    tile: Tile,
    calls: Vec<(Site, MolecularState)>,
}

/// Complete sites carry a final call and, only for diagnostics, its chosen supporter.
/// Partial evidence remains undecided until copies have been matched.
#[derive(Debug, Default, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct MolecularEvidence {
    details: SiteDetails,
    tiles: Vec<TileCalls>,
    complete_rows: u64,
    #[serde(skip)]
    length_bin: Option<LengthBin>,
    pat_window: Option<PatWindow>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
struct PatWindow {
    contig: u64,
    first: u64,
    last: u64,
}

fn canonical_cpg(pos: u64, orientation: GenomicOrientation) -> u64 {
    pos - u64::from(orientation == GenomicOrientation::Reverse)
}

impl MolecularEvidence {
    pub(crate) fn heap_bytes(&self) -> usize {
        let details = match &self.details {
            SiteDetails::None => 0,
            SiteDetails::Contributors(rows) => vec_bytes(rows),
            SiteDetails::Partial(rows) => vec_bytes(rows),
        };
        let calls: usize = self.tiles.iter().map(|tile| vec_bytes(&tile.calls)).sum();
        details + vec_bytes(&self.tiles) + calls
    }

    pub(crate) fn length_tag(&self) -> Option<u8> {
        self.length_bin.map(|bin| bin as u8)
    }

    pub(crate) fn restore_length_tag(&mut self, tag: u8) -> Result<(), String> {
        self.length_bin = Some(LengthBin::from_tag(tag)?);
        Ok(())
    }

    fn new(
        mut weights: Vec<(Tile, Site, i128)>,
        mut supporters: BTreeMap<(Tile, Site), SupportCandidates>,
    ) -> Self {
        // Complete molecules can be scored before duplicate selection. Multiple
        // correspondences to a single cytosine always belong in the same call.
        weights.sort_unstable_by_key(|&(tile, site, _)| (tile.contig, tile.start, site));
        let mut tiles = Vec::new();
        let collect_support = !supporters.is_empty();
        let mut contributors = Vec::new();
        for chunk in weights.chunk_by(|a, b| a.0 == b.0) {
            let tile = chunk[0].0;
            let calls = chunk
                .chunk_by(|a, b| a.1 == b.1)
                .map(|rows| {
                    let weight = rows.iter().map(|&(_, _, weight)| weight).sum();
                    let site = rows[0].1;
                    let call = MolecularState::from_weight(weight);
                    if collect_support && let Some(direction) = call.support_direction(site) {
                        // A positive (negative) sum requires at least one M (U)
                        // observation. Raw keys were collected for every resolved site.
                        contributors.push(
                            supporters
                                .remove(&(tile, site))
                                .and_then(|candidates| candidates.select(direction))
                                .expect("called site has an agreeing observation"),
                        );
                    }
                    (site, call)
                })
                .collect();
            tiles.push(TileCalls {
                #[cfg(feature = "diagnostics")]
                group: 0,
                tile,
                calls,
            });
        }
        Self {
            details: if contributors.is_empty() {
                SiteDetails::None
            } else {
                SiteDetails::Contributors(contributors)
            },
            tiles,
            complete_rows: weights.len() as u64,
            length_bin: None,
            pat_window: None,
        }
    }

    fn pat_calls(&self, window: PatWindow) -> Vec<(u64, u8)> {
        let mut canonical = BTreeMap::<u64, u8>::new();
        for tile in &self.tiles {
            for &(site, call) in &tile.calls {
                if site.context != CytosineContext::Cg {
                    continue;
                }
                let pos = canonical_cpg(tile.tile.start + u64::from(site.offset), site.orientation);
                let mask = match call {
                    MolecularState::Methylated => 1,
                    MolecularState::Unmethylated => 2,
                    MolecularState::NoCall => 0,
                };
                *canonical.entry(pos).or_default() |= mask;
            }
        }
        canonical.entry(window.first).or_default();
        canonical.entry(window.last).or_default();
        canonical
            .into_iter()
            .map(|(pos, mask)| {
                (
                    pos,
                    match mask {
                        1 => b'C',
                        2 => b'T',
                        _ => b'.',
                    },
                )
            })
            .collect()
    }

    pub(crate) fn retain_agreement(&mut self, other: &Self) {
        if let (SiteDetails::Partial(rows), SiteDetails::Partial(copies)) =
            (&mut self.details, &other.details)
        {
            rows.retain(|row| copies.iter().any(|copy| row.agrees_at_partial_site(copy)));
        }
    }
}

#[derive(Serialize, Deserialize)]
enum SiteRow {
    // Calls from one molecule in one reference tile, sharing one sort key.
    Calls(TileCalls),
    Partial(EvidenceRow, u64),
}

struct EvidenceCodec;

impl SortRecordCodec<SiteRow> for EvidenceCodec {
    fn encode_sort_key(
        &self,
        item: &SiteRow,
        out: &mut SortEncoder<'_>,
    ) -> Result<(), postcard::Error> {
        let (tile, evidence) = match item {
            SiteRow::Calls(batch) => (batch.tile, None),
            SiteRow::Partial(row, ordinal) => (row.tile, Some((row.site, row.partial, *ordinal))),
        };
        out.extend(&tile.sample.to_be_bytes())?;
        out.extend(&tile.contig.to_be_bytes())?;
        out.extend(&tile.start.to_be_bytes())?;
        let Some((site, partial, group_ordinal)) = evidence else {
            return out.push(0);
        };
        out.push(1)?;
        out.extend(&site.offset.to_be_bytes())?;
        out.extend(&[site.orientation as u8, site.context as u8])?;
        // Partial copies can collide within a library, never across libraries.
        out.extend(&tile.library.to_be_bytes())?;
        let (side, distance, reverse) = partial.collision_position();
        out.extend(&[side as u8, u8::from(reverse)])?;
        out.extend(&distance.to_be_bytes())?;
        // The nearer end and distance already fix the offset for a
        // measured length. Put direct evidence before opposite-end rows.
        match partial {
            PartialSite::Overlap {
                fragment_length, ..
            } => {
                out.push(0)?;
                out.extend(&fragment_length.to_be_bytes())?;
            }
            PartialSite::Separated { .. } => out.push(1)?,
            PartialSite::Opposite { .. } => out.push(2)?,
        }
        out.extend(&group_ordinal.to_be_bytes())?;
        Ok(())
    }

    fn encode_record(
        &self,
        item: &SiteRow,
        out: &mut SortEncoder<'_>,
    ) -> Result<(), postcard::Error> {
        out.postcard(item)
    }

    fn decode_record(&self, encoded: &[u8]) -> Result<SiteRow, String> {
        postcard::from_bytes(encoded).map_err(|error| error.to_string())
    }
}

/// Turns one record at a time into evidence, away from the ordered consumer.
pub(crate) struct EvidenceBuilder<'a> {
    reference: &'a CanonicalReference,
    settings: MethylationSettings,
    /// The 3′ lengths of trim and then of ignore.
    three_prime: [([u64; 2], End3p); 2],
    cpg_only: bool,
    pat: bool,
    length_bins: bool,
    metrics: MolecularMethylationMetrics,
    mbias: Option<MbiasAccumulator>,
}

pub struct MolecularMethylationConsumer<'a> {
    reference: &'a CanonicalReference,
    coverage: BismarkCoverageConfig,
    builder: EvidenceBuilder<'a>,
    sorter: ExternalSorter<'a, SiteRow, EvidenceCodec>,
    memory: &'a MemoryBudget,
    calibration: Option<CallRecords<'a>>,
    pat: Option<PatOutput<'a>>,
    length_cpg: Option<Box<LengthCpg>>,
    _length_cpg_credit: Option<MemoryCredit>,
}

impl<'a> MolecularMethylationConsumer<'a> {
    pub fn new(
        reference: &'a CanonicalReference,
        coverage: BismarkCoverageConfig,
        ends: FragmentEndIntervals,
        ignore_end_3p: End3p,
        external_sort: &ExternalSortConfig,
        memory: &'a MemoryBudget,
        spill_tracker: &'a SpillDiskTracker,
    ) -> Result<Self, String> {
        let sorter = ExternalSorter::new(EvidenceCodec, external_sort, memory, spill_tracker)
            .map_err(|error| error.to_string())?;
        let pat = coverage
            .pat_root
            .as_ref()
            .map(|root| {
                let mut config = external_sort.clone();
                config.temp_root.set_file_name("pat-sort");
                PatOutput::new(
                    reference,
                    root.join("methylation.pat.gz"),
                    coverage.compression_level,
                    &config,
                    memory,
                    spill_tracker,
                )
            })
            .transpose()?;
        let calibration = coverage
            .calibration_calls
            .as_ref()
            .map(|_| CallRecords::new(external_sort, memory, spill_tracker))
            .transpose()?;
        let mbias = coverage.mbias_report.then(|| MbiasAccumulator::new(memory));
        let length_cpg_credit = coverage
            .fragment_length_methylation_path
            .as_ref()
            .map(|_| memory.reserve_now(std::mem::size_of::<LengthCpg>()))
            .transpose()
            .map_err(|error| error.to_string())?;
        let length_cpg = length_cpg_credit.as_ref().map(|_| Box::default());
        Ok(Self {
            reference,
            builder: EvidenceBuilder {
                reference,
                settings: MethylationSettings {
                    coverage_target: coverage.target,
                    ignore: ends.ignore,
                    ignore_3p: ends.ignore_3p,
                    end_3p: ignore_end_3p,
                    end_excluded_bases: ends.methylation_exclusion(),
                    end_excluded_bases_3p: ends.methylation_exclusion_3p(),
                },
                three_prime: [
                    (ends.trim_3p.0.map(u64::from), ends.end_3p),
                    (ends.ignore_3p.0.map(u64::from), ignore_end_3p),
                ],
                cpg_only: coverage.cpg_only,
                pat: pat.is_some(),
                length_bins: length_cpg.is_some(),
                metrics: MolecularMethylationMetrics::default(),
                mbias,
            },
            coverage,
            sorter,
            memory,
            calibration,
            pat,
            length_cpg,
            _length_cpg_credit: length_cpg_credit,
        })
    }

    pub(crate) fn settings(&self) -> MethylationSettings {
        self.builder.settings
    }

    pub(crate) fn builder(&mut self) -> &mut EvidenceBuilder<'a> {
        &mut self.builder
    }
}

impl EvidenceBuilder<'_> {
    /// A builder with the same settings and its own counts, charged to `memory`.
    pub(crate) fn fork(&self, memory: &MemoryBudget) -> Self {
        let mbias = self.mbias.as_ref();
        Self {
            metrics: MolecularMethylationMetrics::default(),
            mbias: mbias.map(|_| MbiasAccumulator::new(memory)),
            ..*self
        }
    }

    /// Adds the counts of a fork.
    pub(crate) fn join(&mut self, fork: Self) -> Result<(), String> {
        let (total, counts) = (&mut self.metrics, fork.metrics);
        total.fragments += counts.fragments;
        total.unavailable_keys += counts.unavailable_keys;
        total.confidence_rejected_fragments += counts.confidence_rejected_fragments;
        let (total, counts) = (&mut total.details, counts.details);
        total.whole_confidence_rejected_fragments += counts.whole_confidence_rejected_fragments;
        total.component_confidence_rejected_fragments +=
            counts.component_confidence_rejected_fragments;
        match (&mut self.mbias, fork.mbias) {
            (Some(total), Some(counts)) => total.append(counts),
            _ => Ok(()),
        }
    }

    pub(crate) fn unavailable(&mut self) {
        self.metrics.fragments += 1;
        self.metrics.unavailable_keys += 1;
    }

    pub(crate) fn prepare(
        &mut self,
        record: &FragmentRecord,
        sample: u64,
        library: u64,
        partial_end: Option<ReadRole>,
    ) -> Result<MolecularEvidence, String> {
        self.metrics.fragments += 1;
        if partial_end.is_some() {
            self.metrics.unavailable_keys += 1;
        }
        // Shared structural membership and representative rank do not depend
        // on confidence; acceptance belongs to each finalized correspondence.
        let common = record
            .all_best
            .as_ref()
            .expect("mapped record has all-best evidence");
        let opposite = partial_end
            .filter(|_| record.physical.fragment_length.is_none())
            .and_then(|_| record.separated_length_lower_bound(common));
        let super::CoverageTarget::Sample(report_sample) = self.settings.coverage_target;
        let mut mbias = self
            .mbias
            .as_mut()
            .filter(|_| report_sample == crate::input::SampleId::new(sample));
        let mut partial_rows = Vec::new();
        let mut weights = Vec::new();
        let mut supporters = BTreeMap::<_, SupportCandidates>::new();
        let mut confidence_eligible = false;
        #[cfg(feature = "diagnostics")]
        let mut acceptance = crate::diagnostics::AcceptanceTally::default();
        let end_mask = record.end_mask(self.settings.end_excluded_bases, &self.three_prime);
        // The fragment length, for each read that reaches the far end of the fragment.
        let reached_length = ReadRole::ALL.map(|role| {
            let read = record.raw_read(role)?;
            let length = record.physical.fragment_length?;
            (length <= read.sequence.len() as u64).then_some(length)
        });
        let excludes = |raw: RawObservationKey| !end_mask.retains(raw.role, raw.raw_offset);

        // A whole pattern represents one independent source. Partial-end
        // evidence can be valid for site totals without establishing that.
        let pat_candidate = if self.pat
            && partial_end.is_none()
            && !record.equal_best_distinct_identity
            && let Some(placement) = &record.representative
            && let [segment] = &placement.segments[..]
        {
            Some(segment.contig_id)
        } else {
            None
        };
        let mut pat_window: Option<PatWindow> = None;
        for invariant in &common.raw_reference {
            #[cfg(feature = "diagnostics")]
            acceptance.add(record, invariant);
            if !record.confident_correspondence(invariant) {
                continue;
            }
            confidence_eligible = true;
            let partner = match invariant.same_physical {
                SamePhysicalInvariant::Single => None,
                SamePhysicalInvariant::Paired(partner) => {
                    if invariant.raw > partner {
                        continue;
                    }
                    Some(partner)
                }
                SamePhysicalInvariant::Unresolved => continue,
            };
            // Each mate has its own exclusions. The other one still counts.
            let terminal_excluded = excludes(invariant.raw) && partner.is_none_or(excludes);
            if terminal_excluded && pat_candidate.is_none() && mbias.is_none() {
                continue;
            }
            let (Some(contig_id), Some(reference_coordinate), Some(orientation), Some(chemistry)) = (
                invariant.contig_id,
                invariant.reference_coordinate,
                invariant.orientation,
                invariant.chemistry,
            ) else {
                continue;
            };
            let chemistry = match chemistry {
                ChemistryComparison::C2T => Conversion::C2T,
                ChemistryComparison::G2A => Conversion::G2A,
                ChemistryComparison::Dna => continue,
            };
            let contig = self
                .reference
                .contig_by_internal_id(contig_id)
                .map_err(|error| error.to_string())?;
            let Some(context) =
                reference_context(self.reference, contig, reference_coordinate, chemistry)
                    .map_err(|error| error.to_string())?
            else {
                continue;
            };

            // A calibration reports native CpG calls only. Different contexts
            // cannot contribute to the same site or partial-site collision.
            if self.cpg_only && context != CytosineContext::Cg {
                continue;
            }

            if context == CytosineContext::Cg && pat_candidate == Some(contig_id) {
                let cytosine_orientation = if chemistry == Conversion::G2A {
                    GenomicOrientation::Reverse
                } else {
                    GenomicOrientation::Forward
                };
                let pos = canonical_cpg(reference_coordinate, cytosine_orientation);
                let window = pat_window.get_or_insert(PatWindow {
                    contig: contig_id,
                    first: pos,
                    last: pos,
                });
                window.first = window.first.min(pos);
                window.last = window.last.max(pos);
            }
            if terminal_excluded && mbias.is_none() {
                continue;
            }
            let Some(first) = record.raw_observation(invariant.raw) else {
                continue;
            };
            let raw_observations = if let Some(partner) = partner {
                let Some(second) = record.raw_observation(partner) else {
                    continue;
                };
                [Some(first), Some(second)]
            } else {
                [Some(first), None]
            };
            let observed = raw_observations.map(|raw| {
                let raw = raw.filter(|raw| !raw.technical)?;
                let direction = observation_direction(&raw, orientation, chemistry)?;
                // FASTQ input and artifact decoding both validate the range.
                debug_assert!((33..=126).contains(&raw.quality));
                let quality = raw.quality - 33;
                let key = RawObservationKey {
                    role: raw.role,
                    raw_offset: raw.raw_offset as u64,
                };
                Some((key, RawMethylationEvidence { quality, direction }))
            });

            if let Some(report) = &mut mbias {
                for &(key, RawMethylationEvidence { direction, .. }) in observed.iter().flatten() {
                    report.observe(false, key, context, chemistry, direction)?;
                    if let Some(length) = reached_length[key.role.index()]
                        && let Some(far_offset) = length
                            .checked_sub(1)
                            .and_then(|end| end.checked_sub(key.raw_offset))
                    {
                        let position = RawObservationKey {
                            raw_offset: far_offset,
                            ..key
                        };
                        report.observe_far_end(position, context, chemistry, direction)?;
                    }
                }
            }
            if terminal_excluded {
                continue;
            }

            let partial = if let Some(end) = partial_end {
                let raw = invariant.raw;
                let reverse = orientation == GenomicOrientation::Reverse;
                let site = match record.physical.fragment_length {
                    Some(length) => PartialSite::from_raw(raw, orientation, length),
                    None if raw.role == end => Some(PartialSite::Separated { raw, reverse }),
                    None => opposite.and_then(|minimum| {
                        PartialSite::from_separated_opposite(raw, reverse, minimum)
                    }),
                };
                let Some(site) = site else { continue };
                Some(site)
            } else {
                None
            };

            let tile = Tile {
                sample,
                library,
                contig: contig_id,
                start: reference_coordinate / TILE_SIZE * TILE_SIZE,
            };
            let site = Site {
                offset: (reference_coordinate % TILE_SIZE) as u16,
                // The canonical cytosine determines the strand even when
                // the fragment is placed in the opposite direction.
                orientation: if chemistry == Conversion::G2A {
                    GenomicOrientation::Reverse
                } else {
                    GenomicOrientation::Forward
                },
                context,
            };
            let mut observations = [None, None];
            let mut raw_keys: Option<RawKeys> =
                (mbias.is_some() && context != CytosineContext::Unresolved).then_some([None; 2]);
            let kept = observed
                .into_iter()
                .flatten()
                .filter(|&(key, _)| !excludes(key));
            for (next, (key, observation)) in kept.enumerate() {
                observations[next] = Some(observation);
                if let Some(raw_keys) = &mut raw_keys {
                    raw_keys[next] = Some(key);
                }
            }
            if let Some(partial) = partial {
                partial_rows.push(EvidenceRow {
                    tile,
                    site,
                    partial,
                    observations,
                    raw: raw_keys,
                });
            } else {
                weights.push((tile, site, signed_weight(&observations)));
                if let Some(raw) = raw_keys
                    && observations[0].is_some()
                {
                    supporters
                        .entry((tile, site))
                        .or_default()
                        .observe(&observations, raw);
                }
            }
        }
        #[cfg(feature = "diagnostics")]
        acceptance.finish(record.global_ordinal, partial_end.is_some());
        if !confidence_eligible && partial_end.is_none() {
            self.metrics.confidence_rejected_fragments += 1;
            if record.component_confidence.len() > 1 {
                self.metrics.details.component_confidence_rejected_fragments += 1;
            } else {
                self.metrics.details.whole_confidence_rejected_fragments += 1;
            }
        }
        if partial_end.is_some() {
            Ok(MolecularEvidence {
                details: SiteDetails::Partial(partial_rows),
                ..Default::default()
            })
        } else {
            let mut molecular = MolecularEvidence::new(weights, supporters);
            molecular.pat_window = pat_window;
            if self.length_bins {
                molecular.length_bin = Some(LengthBin::of(record.physical.fragment_length));
            }
            Ok(molecular)
        }
    }
}

impl<'a> MolecularMethylationConsumer<'a> {
    /// Capture native complete calls only after production has chosen its duplicate representative.
    pub(crate) fn compare_complete_member(
        &mut self,
        key: &[u8],
        ordinal: u64,
        cuts: &[crate::fragment_record::JunctionCut],
        representative: Option<&MolecularEvidence>,
    ) -> Result<(), String> {
        let Some(journal) = self.calibration.as_mut() else {
            return Ok(());
        };
        let item = match representative {
            Some(evidence) => {
                let sites = evidence
                    .tiles
                    .iter()
                    .flat_map(|batch| {
                        batch
                            .calls
                            .iter()
                            .filter(|(site, _)| site.context == CytosineContext::Cg)
                            .map(move |(site, state)| {
                                (
                                    Locus(
                                        batch.tile.contig,
                                        batch.tile.start + u64::from(site.offset),
                                        site.orientation,
                                    ),
                                    *state as u8,
                                )
                            })
                    })
                    .collect();
                Item::Calls(GroupCalls {
                    representative: ordinal,
                    cuts: cuts.to_vec(),
                    sites,
                })
            }
            None => Item::Duplicate(ordinal),
        };
        journal.push(key, item)
    }

    pub(crate) fn push_group(
        &mut self,
        evidence: MolecularEvidence,
        group_ordinal: u64,
    ) -> Result<(), String> {
        if let Some(pat) = &mut self.pat
            && let Some(window) = evidence.pat_window
        {
            pat.push_molecule(window.contig, &evidence.pat_calls(window))?;
        }
        // Complete calls are already reduced once per CpG after mate overlap and
        // representative selection. The site reducer only adds their finalized states.
        if let Some(report) = &mut self.length_cpg
            && !matches!(&evidence.details, SiteDetails::Partial(_))
        {
            let bin = evidence
                .length_bin
                .ok_or("missing complete fragment-length category")?;
            let super::CoverageTarget::Sample(sample) = self.coverage.target;
            let mut counts = [0, 0];
            for batch in &evidence.tiles {
                if crate::input::SampleId::new(batch.tile.sample) != sample {
                    continue;
                }
                for (site, call) in &batch.calls {
                    if site.context == CytosineContext::Cg {
                        match call {
                            MolecularState::Methylated => counts[0] += 1,
                            MolecularState::Unmethylated => counts[1] += 1,
                            MolecularState::NoCall => {}
                        }
                    }
                }
            }
            report.record_complete(bin, counts[0], counts[1]);
        }
        self.builder.metrics.evidence_rows += evidence.complete_rows;
        match evidence.details {
            SiteDetails::None => {}
            SiteDetails::Partial(rows) => {
                self.builder.metrics.evidence_rows += rows.len() as u64;
                for row in rows {
                    self.sorter
                        .push(SiteRow::Partial(row, group_ordinal))
                        .map_err(|error| error.to_string())?;
                }
            }
            SiteDetails::Contributors(rows) => {
                if let Some(report) = &mut self.builder.mbias {
                    observe_complete_support(report, self.coverage.target, &evidence.tiles, rows)?;
                }
            }
        }
        for batch in evidence.tiles {
            #[cfg(feature = "diagnostics")]
            let batch = TileCalls {
                group: group_ordinal,
                ..batch
            };
            self.sorter
                .push(SiteRow::Calls(batch))
                .map_err(|error| error.to_string())?;
        }
        Ok(())
    }

    pub(crate) fn finishes_in_memory(&self) -> bool {
        // M-bias reserves its final-support bins when staging observations, so
        // completing the report does not request more pipeline memory.
        self.pat.is_none() && self.coverage.cx_report_path.is_none() && self.sorter.is_in_memory()
    }

    pub fn finish(self) -> Result<MolecularMethylationMetrics, String> {
        let threads = self.coverage.output_threads.max(1);
        self.finish_with_contigs_and_threads(None, threads, 0)
    }

    pub(crate) fn finish_with_contigs_and_threads(
        mut self,
        contig_calls: Option<&mut [ContextBreakdown]>,
        output_threads: usize,
        headroom_bytes: usize,
    ) -> Result<MolecularMethylationMetrics, String> {
        let coverage = self.coverage;
        let output_threads = output_threads.max(1);
        // The optional gzip encoder keeps a separate compressor state.
        const CX_REPORT_WRITER_BYTES: usize = 512 * 1024;
        let _cx_report_writer = coverage
            .cx_report_path
            .as_ref()
            .map(|_| self.sorter.reserve_for_sink(CX_REPORT_WRITER_BYTES))
            .transpose()
            .map_err(|error| error.to_string())?;
        let sort_headroom = self.sorter.spilled_finish_headroom_bytes();
        let writer = CoverageWriter::create(
            self.reference,
            &coverage,
            output_threads,
            self.memory,
            headroom_bytes.saturating_add(sort_headroom),
        )
        .map_err(|error| error.to_string())?;
        let mut reducer = Reducer::new(writer, contig_calls);
        let super::CoverageTarget::Sample(sample) = coverage.target;
        reducer.length_cpg = self.length_cpg.take().map(|report| (sample, report));
        reducer.mbias = self.builder.mbias.take().map(|report| {
            let super::CoverageTarget::Sample(sample) = coverage.target;
            (sample, report)
        });
        // Partial copies losing opposite ends can still describe the same
        // molecular base. Keep one concordant call, never pool their qualities.
        let mut pending = None::<(EvidenceRow, u64)>;
        let mut conflict = false;
        let mut blocker = None;
        #[cfg(feature = "diagnostics")]
        let mut collapsed = false;
        let mut consume = |update: Option<SiteRow>| {
            let (row, ordinal) = match (pending.take(), update) {
                (Some((previous, previous_ordinal)), Some(SiteRow::Partial(row, ordinal)))
                    if previous.same_partial_site(&row) =>
                {
                    let first = previous.signed_weight();
                    let next = row.signed_weight();
                    conflict |= first.signum() != next.signum();
                    #[cfg(feature = "diagnostics")]
                    if previous_ordinal != ordinal {
                        collapsed = true;
                        crate::diagnostics::partial_rows_collapsed();
                    }
                    pending = Some(if next.abs() > first.abs() {
                        (row, ordinal)
                    } else {
                        (previous, previous_ordinal)
                    });
                    return Ok(());
                }
                (previous, update) => {
                    #[cfg(feature = "diagnostics")]
                    {
                        reducer.collapsed = std::mem::take(&mut collapsed);
                        if previous.is_some() && conflict {
                            crate::diagnostics::partial_site_conflict();
                        }
                    }
                    if let Some((previous, ordinal)) = previous
                        && !std::mem::take(&mut conflict)
                    {
                        reducer.push(previous, ordinal)?;
                    }
                    match update {
                        None => return Ok(()),
                        Some(SiteRow::Calls(batch)) => return reducer.push_calls(batch),
                        Some(SiteRow::Partial(row, ordinal)) => (row, ordinal),
                    }
                }
            };
            let partial = row.partial;
            let position = (row.tile, row.site, partial.collision_position());
            match partial {
                // Overlaps sort in increasing length at each position.
                // A direct call with unknown length can match any length.
                PartialSite::Overlap {
                    fragment_length, ..
                } => {
                    blocker = Some((position, fragment_length));
                }
                PartialSite::Separated { .. } => blocker = Some((position, u64::MAX)),
                PartialSite::Opposite { minimum_length, .. } => {
                    // Each remaining row has a different confirmed endpoint.
                    if blocker.is_none_or(|(at, length)| at != position || length < minimum_length)
                    {
                        #[cfg(feature = "diagnostics")]
                        {
                            reducer.collapsed = false;
                        }
                        reducer.push(row, ordinal)?;
                    } else {
                        #[cfg(feature = "diagnostics")]
                        crate::diagnostics::opposite_row_blocked();
                    }
                    return Ok(());
                }
            }
            pending = Some((row, ordinal));
            Ok(())
        };
        let result = self
            .sorter
            .finish(|update| consume(Some(update)))
            .map_err(|error| error.to_string())
            .and_then(|()| consume(None));
        if let Err(error) = result {
            // Dropping `reducer` drops all open `TableWriter`s (joining their
            // background threads and removing their `.partial` files).
            drop(reducer);
            return Err(error);
        }
        reducer.finish()?;
        let mbias = reducer.mbias.take();
        let length_cpg = reducer.length_cpg.take();
        let (writer, calls, no_calls, context_calls, site_depth_histogram) = reducer.into_parts();
        let coverage_stats = writer.finish().map_err(|error| error.to_string())?;
        if let Some((_, report)) = length_cpg {
            let path = coverage
                .fragment_length_methylation_path
                .as_deref()
                .expect("path for enabled fragment-length report");
            report.finish(
                path,
                [context_calls.cg.methylated, context_calls.cg.unmethylated],
            )?;
        }
        drop(_cx_report_writer);
        let mut metrics = self.builder.metrics;
        metrics.molecule_site_calls = calls;
        metrics.coverage_sha256 = coverage_stats.digest;
        metrics.cx_report = coverage_stats.cx_report;
        metrics.cpg_report = coverage_stats.cpg_report;
        metrics.merged_coverage = coverage_stats.merged_coverage;
        metrics.path = coverage.coverage_path;
        metrics.no_calls = no_calls;
        metrics.sites = coverage_stats.records_written;
        if let Some(calibration) = self.calibration {
            calibration.finish(
                coverage
                    .calibration_calls
                    .as_deref()
                    .expect("requested comparison journal"),
                context_calls.cg,
            )?;
        }
        metrics.details.context_calls = context_calls;
        metrics.details.site_depth_histogram = site_depth_histogram;
        metrics.pat = self.pat.map(|pat| pat.finish(output_threads)).transpose()?;
        metrics.mbias = mbias.map(|(_, report)| report.into_data());
        Ok(metrics)
    }
}

fn observe_complete_support(
    report: &mut MbiasAccumulator,
    target: super::CoverageTarget,
    tiles: &[TileCalls],
    rows: Vec<RawObservationKey>,
) -> Result<(), String> {
    let mut rows = rows.into_iter();
    for batch in tiles {
        for &(site, call) in &batch.calls {
            if let Some(direction) = call.support_direction(site) {
                let raw = rows.next().expect("called site has a saved supporter");
                observe_final_support(report, target, batch.tile, site, raw, direction)?;
            }
        }
    }
    debug_assert!(rows.next().is_none());
    Ok(())
}

fn observe_final_support(
    report: &mut MbiasAccumulator,
    target: super::CoverageTarget,
    tile: Tile,
    site: Site,
    raw: RawObservationKey,
    direction: EvidenceDirection,
) -> Result<(), String> {
    let super::CoverageTarget::Sample(sample) = target;
    if sample != crate::input::SampleId::new(tile.sample) {
        return Ok(());
    }
    let chemistry = match site.orientation {
        GenomicOrientation::Forward => Conversion::C2T,
        GenomicOrientation::Reverse => Conversion::G2A,
    };
    report.observe(true, raw, site.context, chemistry, direction)
}

// The index is reused across tiles. A slot is current only if its resident
// row has the same site, so an empty/sparse tile need not clear the index.
struct TileCounts {
    slots: Box<[u16]>,
    rows: Vec<(Site, [u64; 3])>,
}

impl TileCounts {
    const ORIENTATIONS: usize = 2;
    const CONTEXTS: usize = 4;
    const KEYS: usize = TILE_SIZE as usize * Self::ORIENTATIONS * Self::CONTEXTS;

    fn slot(site: Site) -> usize {
        let strand = match site.orientation {
            GenomicOrientation::Forward => 0,
            GenomicOrientation::Reverse => 1,
        };
        let context = match site.context {
            CytosineContext::Cg => 0,
            CytosineContext::Chg => 1,
            CytosineContext::Chh => 2,
            CytosineContext::Unresolved => 3,
        };
        (usize::from(site.offset) * Self::ORIENTATIONS + strand) * Self::CONTEXTS + context
    }

    fn new() -> Self {
        Self {
            slots: vec![0; Self::KEYS].into_boxed_slice(),
            rows: Vec::new(),
        }
    }

    fn add(&mut self, site: Site, call: MolecularState) {
        const { assert!(TileCounts::KEYS <= u16::MAX as usize + 1) };
        let slot = &mut self.slots[Self::slot(site)];
        let i = usize::from(*slot);
        if i < self.rows.len() && self.rows[i].0 == site {
            self.rows[i].1[call as usize] += 1;
        } else {
            // Every tile has at most 1,024 offsets x 2 orientations x 4 contexts.
            *slot = self.rows.len() as u16;
            let mut counts = [0; 3];
            counts[call as usize] = 1;
            self.rows.push((site, counts));
        }
    }

    fn drain(&mut self) -> impl Iterator<Item = (Site, [u64; 3])> {
        self.rows.sort_unstable_by_key(|row| row.0);
        self.rows.drain(..)
    }
}

struct Reducer<'a, 'stats> {
    contig_calls: Option<&'stats mut [ContextBreakdown]>,
    writer: CoverageWriter<'a>,
    tile: Option<Tile>,
    counts: TileCounts,
    pending: Option<(Site, u64)>,
    /// The next pushed row stands for rows of several fragments.
    #[cfg(feature = "diagnostics")]
    collapsed: bool,
    #[cfg(feature = "diagnostics")]
    attribution: crate::diagnostics::Attribution,
    signed_weight: i128,
    support: SupportCandidates,
    mbias: Option<(crate::input::SampleId, MbiasAccumulator)>,
    length_cpg: Option<(crate::input::SampleId, Box<LengthCpg>)>,
    calls: u64,
    no_calls: u64,
    context_calls: ContextBreakdown,
    site_depth_histogram: BTreeMap<u64, u64>,
}
impl<'a, 'stats> Reducer<'a, 'stats> {
    fn new(
        writer: CoverageWriter<'a>,
        contig_calls: Option<&'stats mut [ContextBreakdown]>,
    ) -> Self {
        Self {
            contig_calls,
            writer,
            tile: None,
            counts: TileCounts::new(),
            pending: None,
            #[cfg(feature = "diagnostics")]
            collapsed: false,
            #[cfg(feature = "diagnostics")]
            attribution: Default::default(),
            signed_weight: 0,
            support: SupportCandidates::default(),
            mbias: None,
            length_cpg: None,
            calls: 0,
            no_calls: 0,
            context_calls: ContextBreakdown::default(),
            site_depth_histogram: BTreeMap::new(),
        }
    }

    fn select_tile(&mut self, mut tile: Tile) -> Result<(), String> {
        tile.library = 0;
        if self.tile != Some(tile) {
            self.finish()?;
            self.tile = Some(tile);
        }
        Ok(())
    }

    fn push_calls(&mut self, batch: TileCalls) -> Result<(), String> {
        self.select_tile(batch.tile)?;
        // Each outcome has at least one observation in evidence_rows.
        for (site, call) in batch.calls {
            #[cfg(feature = "diagnostics")]
            call.trace(
                batch.group,
                batch.tile,
                site,
                crate::diagnostics::Attribution::Complete,
            );
            self.counts.add(site, call);
        }
        Ok(())
    }

    fn push(&mut self, row: EvidenceRow, ordinal: u64) -> Result<(), String> {
        self.select_tile(row.tile)?;
        let identity = (row.site, ordinal);
        if self.pending != Some(identity) {
            self.finish_molecule()?;
            self.pending = Some(identity);
        }
        #[cfg(feature = "diagnostics")]
        {
            use crate::diagnostics::Attribution;
            self.attribution = self.attribution.max(match row.partial {
                _ if self.collapsed => Attribution::Unattributable,
                PartialSite::Opposite { .. } => Attribution::PartialOpposite,
                _ => Attribution::PartialDirect,
            });
        }
        // At most two observations per row and fewer than 2^64 rows.
        // The Q32 weights fit in 37 bits, including at Q93.
        self.signed_weight += row.signed_weight();
        if let Some(raw) = row.raw {
            self.support.observe(&row.observations, raw);
        }
        Ok(())
    }

    fn finish_molecule(&mut self) -> Result<(), String> {
        let Some((site, _ordinal)) = self.pending.take() else {
            return Ok(());
        };
        let call = MolecularState::from_weight(std::mem::take(&mut self.signed_weight));
        #[cfg(feature = "diagnostics")]
        call.trace(
            _ordinal,
            self.tile.expect("the molecule has a tile"),
            site,
            std::mem::take(&mut self.attribution),
        );
        self.counts.add(site, call);
        if let Some((sample, report)) = &mut self.length_cpg
            && site.context == CytosineContext::Cg
            && crate::input::SampleId::new(self.tile.expect("the molecule has a tile").sample)
                == *sample
        {
            match call {
                MolecularState::Methylated => report.record_partial(true),
                MolecularState::Unmethylated => report.record_partial(false),
                MolecularState::NoCall => {}
            }
        }
        let candidates = std::mem::take(&mut self.support);
        if let Some((sample, report)) = &mut self.mbias
            && let Some(direction) = call.support_direction(site)
            && let Some(raw) = candidates.select(direction)
        {
            observe_final_support(
                report,
                super::CoverageTarget::Sample(*sample),
                self.tile.expect("the molecule has a tile"),
                site,
                raw,
                direction,
            )?;
        }
        Ok(())
    }

    fn finish(&mut self) -> Result<(), String> {
        self.finish_molecule()?;
        let Some(tile) = self.tile.take() else {
            return Ok(());
        };
        // Complete calls arrive in batches within a tile. The raw
        // evidence follows in site order. Publish each site once, in order.
        let mut contig_calls = self
            .contig_calls
            .as_deref_mut()
            .map(|calls| &mut calls[tile.contig as usize]);
        for (site, [methylated, unmethylated, no_call]) in self.counts.drain() {
            self.context_calls
                .get_mut(site.context)
                .add_site(methylated, unmethylated, no_call);
            if let Some(calls) = contig_calls.as_deref_mut() {
                calls
                    .get_mut(site.context)
                    .add_site(methylated, unmethylated, no_call);
            }
            let depth = methylated + unmethylated;
            self.calls += depth + no_call;
            self.no_calls += no_call;
            *self.site_depth_histogram.entry(depth).or_default() += 1;
            if site.context != CytosineContext::Unresolved {
                self.writer
                    .write_site(tile.key(site), methylated, unmethylated)?;
            }
        }
        Ok(())
    }

    fn into_parts(
        self,
    ) -> (
        CoverageWriter<'a>,
        u64,
        u64,
        ContextBreakdown,
        BTreeMap<u64, u64>,
    ) {
        (
            self.writer,
            self.calls,
            self.no_calls,
            self.context_calls,
            self.site_depth_histogram,
        )
    }
}

fn select_support(
    support: &mut Option<(u8, RawObservationKey)>,
    quality: u8,
    raw: RawObservationKey,
) {
    if support.is_none_or(|previous| {
        (quality, std::cmp::Reverse(raw)) > (previous.0, std::cmp::Reverse(previous.1))
    }) {
        *support = Some((quality, raw));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tile_counts_reuse_slots_without_losing_distinct_sites() {
        use CytosineContext::{Cg, Chg, Chh, Unresolved};
        use GenomicOrientation::{Forward, Reverse};
        use MolecularState::{Methylated, NoCall, Unmethylated};
        let mut dense = TileCounts::new();
        for tile in 0..12 {
            let mut oracle = BTreeMap::<Site, [u64; 3]>::new();
            let offsets: Vec<u16> = match tile % 4 {
                0 => vec![],
                1 => vec![1023, 0, 1],
                2 => (0..1024).rev().collect(),
                _ => vec![1023, 0],
            };
            for o in offsets {
                for c in [Unresolved, Chh, Cg, Chg] {
                    for strand in [Reverse, Forward] {
                        let site = Site {
                            offset: o,
                            orientation: strand,
                            context: c,
                        };
                        for i in 0..4 {
                            let state = if tile % 4 == 3 {
                                NoCall
                            } else {
                                [NoCall, Unmethylated, Methylated][(o as usize + i) % 3]
                            };
                            dense.add(site, state);
                            oracle.entry(site).or_default()[state as usize] += 1;
                        }
                    }
                }
            }
            assert_eq!(
                dense.drain().collect::<Vec<_>>(),
                oracle.into_iter().collect::<Vec<_>>()
            );
        }
    }

    #[test]
    fn complete_call_uses_the_best_agreeing_cycle_not_the_strongest_opponent() {
        let tile = Tile {
            sample: 0,
            library: 0,
            contig: 0,
            start: 0,
        };
        let site = Site {
            offset: 1,
            orientation: GenomicOrientation::Forward,
            context: CytosineContext::Cg,
        };
        let mut weights = Vec::new();
        let mut candidates = SupportCandidates::default();
        use EvidenceDirection::{Methylated as M, Unmethylated as U};
        use ReadRole::{R1, R2};
        // Higher-quality opposing signal loses to the combined M evidence.
        for (quality, direction, role, raw_offset) in [
            (40, U, R2, 0),
            (30, M, R2, 1),
            (30, M, R1, 5),
            (30, M, R1, 3),
            (29, M, R1, 2),
        ] {
            let observations = [Some(RawMethylationEvidence { quality, direction }), None];
            let raw = [Some(RawObservationKey { role, raw_offset }), None];
            candidates.observe(&observations, raw);
            weights.push((tile, site, signed_weight(&observations)));
        }
        let evidence =
            MolecularEvidence::new(weights, BTreeMap::from([((tile, site), candidates)]));
        assert_eq!(evidence.complete_rows, 5);
        assert_eq!(
            evidence.tiles[0].calls,
            [(site, MolecularState::Methylated)]
        );
        let SiteDetails::Contributors(rows) = evidence.details else {
            panic!("missing selected support")
        };
        assert_eq!(
            rows,
            [RawObservationKey {
                role: R1,
                raw_offset: 3
            }]
        );
    }

    #[test]
    fn encoded_support_follows_called_sites_across_tiles() {
        use crate::input::SampleId;
        use CytosineContext::{Cg, Chg, Chh, Unresolved};
        use EvidenceDirection::{Methylated as M, Unmethylated as U};
        use GenomicOrientation::{Forward, Reverse};
        use ReadRole::{R1, R2};
        let mut weights = Vec::new();
        let mut candidates = BTreeMap::<_, SupportCandidates>::new();
        let memory = MemoryBudget::new(1 << 20).unwrap();
        let mut report = MbiasAccumulator::new(&memory);
        // Unsorted input, two tiles, a no-call and a called but unresolved context.
        for (start, offset, orientation, context, direction, role, raw_offset, quality) in [
            (TILE_SIZE, 1, Reverse, Chh, U, R2, 70_000, 40),
            (0, 3, Forward, Unresolved, M, R1, 2, 40),
            (0, 1, Forward, Cg, M, R1, 3, 40),
            (0, 2, Reverse, Chg, U, R2, 1, 2),
        ] {
            let tile = Tile {
                sample: 4,
                library: 7,
                contig: 1,
                start,
            };
            let site = Site {
                offset,
                orientation,
                context,
            };
            let observations = [Some(RawMethylationEvidence { quality, direction }), None];
            let raw = RawObservationKey { role, raw_offset };
            weights.push((tile, site, signed_weight(&observations)));
            if context != Unresolved {
                let chemistry = if orientation == Forward {
                    Conversion::C2T
                } else {
                    Conversion::G2A
                };
                report
                    .observe(false, raw, context, chemistry, direction)
                    .unwrap();
                candidates
                    .entry((tile, site))
                    .or_default()
                    .observe(&observations, [Some(raw), None]);
            }
        }
        let packed = postcard::to_allocvec(&MolecularEvidence::new(weights, candidates)).unwrap();
        let evidence: MolecularEvidence = postcard::from_bytes(&packed).unwrap();
        let SiteDetails::Contributors(rows) = evidence.details else {
            panic!("missing supporters")
        };
        assert_eq!(rows.len(), 2);
        let target = |id| super::super::CoverageTarget::Sample(SampleId::new(id));
        observe_complete_support(&mut report, target(5), &evidence.tiles, rows.clone()).unwrap();
        assert!(report.data.final_support.is_empty());
        observe_complete_support(&mut report, target(4), &evidence.tiles, rows.clone()).unwrap();
        // A representative from another library contributes independently.
        let mut second_library = evidence.tiles;
        for batch in &mut second_library {
            batch.tile.library += 1;
        }
        observe_complete_support(&mut report, target(4), &second_library, rows).unwrap();
        assert_eq!(report.data.final_support.len(), 2);
        assert_eq!(report.data.final_support[&4].r1[0].c2t_m, 2);
        assert_eq!(report.data.final_support[&70_001].r2[2].g2a_u, 2);
    }

    #[test]
    fn separated_opposite_evidence_requires_proven_nearer_end() {
        let raw = |role, raw_offset| RawObservationKey { role, raw_offset };
        let candidate = |role, offset, length| {
            PartialSite::from_separated_opposite(raw(role, offset), false, length)
        };
        // Copies of a 180-base template have different read lengths. Their
        // usable geometry bounds are 168 and 171 bases, respectively.
        let left = candidate(ReadRole::R1, 80, 168).unwrap();
        assert!(candidate(ReadRole::R2, 99, 171).is_none());
        let overlap =
            PartialSite::from_raw(raw(ReadRole::R2, 99), GenomicOrientation::Forward, 180).unwrap();
        assert_eq!(overlap.collision_position(), left.collision_position());

        assert!(candidate(ReadRole::R1, 90, 166).is_none());
        assert!(candidate(ReadRole::R2, 89, 166).is_none());
        assert!(candidate(ReadRole::R1, 85, 171).is_some());
        assert!(candidate(ReadRole::R2, 85, 171).is_none());
    }

    #[test]
    fn phred_table_matches_formula_and_i128_bound() {
        assert_eq!(PHRED_WEIGHT_Q32[0], 0);
        assert_eq!(PHRED_WEIGHT_Q32[1], 0);
        for (q, &actual) in PHRED_WEIGHT_Q32.iter().enumerate().skip(2) {
            let error = 10_f64.powf(-(q as f64) / 10.0);
            let expected =
                ((1_u64 << 32) as f64 * ((1.0 - error) / (error / 3.0)).ln()).round() as u64;
            assert_eq!(actual, expected, "Q{q}");
        }
        let max = *PHRED_WEIGHT_Q32.iter().max().unwrap();
        assert!(max < 1 << 37);
        assert!(i128::from(max)
            .checked_mul(2 * i128::from(u64::MAX))
            .is_some());
    }

    #[test]
    fn evidence_codec_decodes_two_raw_observations() {
        let row = EvidenceRow {
            tile: Tile {
                sample: 1,
                library: 2,
                contig: 3,
                start: 0,
            },
            site: Site {
                offset: 4,
                orientation: GenomicOrientation::Reverse,
                context: CytosineContext::Cg,
            },
            partial: PartialSite::Separated {
                raw: RawObservationKey {
                    role: ReadRole::R1,
                    raw_offset: 4,
                },
                reverse: false,
            },
            observations: [
                Some(RawMethylationEvidence {
                    quality: 30,
                    direction: EvidenceDirection::Methylated,
                }),
                Some(RawMethylationEvidence {
                    quality: 20,
                    direction: EvidenceDirection::Unmethylated,
                }),
            ],
            raw: None,
        };
        let codec = EvidenceCodec;
        let encoded = postcard::to_allocvec(&SiteRow::Partial(row.clone(), 567)).unwrap();
        let SiteRow::Partial(decoded, 567) = codec.decode_record(&encoded).unwrap() else {
            panic!("decoded a different kind of site row");
        };
        assert_eq!(decoded, row);
    }

    #[test]
    fn molecule_site_counts_once_and_requires_likelihood_odds() {
        use crate::input::SampleId;
        use std::io::Read;
        let temp = tempfile::tempdir().unwrap();
        let fasta = temp.path().join("ref.fa");
        let mut bases = b">chr1\nCG".to_vec();
        bases.extend(std::iter::repeat_n(b'A', TILE_SIZE as usize - 2));
        bases.extend(b"CG\n");
        std::fs::write(&fasta, bases).unwrap();
        let root = temp.path().join("ref");
        crate::reference::prepare_reference(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let path = temp.path().join("calls.gz");
        let config = BismarkCoverageConfig::cpg(
            Some(path.clone()),
            super::super::CoverageTarget::Sample(SampleId::new(1)),
        );
        let memory = MemoryBudget::new(1024 * 1024).unwrap();
        let writer = CoverageWriter::create(&reference, &config, 1, &memory, 0).unwrap();
        let mut per_contig = [ContextBreakdown::default()];
        let mut reducer = Reducer::new(writer, Some(&mut per_contig));
        // Two molecules independently contribute a completed call at the
        // same coordinate as the raw evidence below.
        let tile = Tile {
            sample: 1,
            library: 1,
            contig: 0,
            start: 0,
        };
        let site = Site {
            offset: 0,
            orientation: GenomicOrientation::Forward,
            context: CytosineContext::Cg,
        };
        // The same site is reached twice in the first molecule. Its
        // observations cross the threshold together and count only once.
        let next = Tile {
            start: TILE_SIZE,
            ..tile
        };
        let weak = CALL_THRESHOLD_Q32 - 1;
        let packed = MolecularEvidence::new(
            vec![
                (tile, site, weak),
                (next, site, CALL_THRESHOLD_Q32),
                (tile, site, weak),
            ],
            BTreeMap::new(),
        );
        let mut batches = packed.tiles.into_iter();
        reducer.push_calls(batches.next().unwrap()).unwrap();
        reducer
            .push_calls(TileCalls {
                #[cfg(feature = "diagnostics")]
                group: 0,
                tile: Tile { library: 2, ..tile },
                calls: vec![(site, MolecularState::Unmethylated)],
            })
            .unwrap();
        // a: repeated observations still produce one molecule/site call;
        // b: Q2 lacks 95% odds; c: confident U; d: conflicting equal Q cancels.
        for (key, quality, direction) in [
            (1, 40, EvidenceDirection::Methylated),
            (1, 40, EvidenceDirection::Methylated),
            (2, 2, EvidenceDirection::Methylated),
            (3, 40, EvidenceDirection::Unmethylated),
            (4, 40, EvidenceDirection::Methylated),
            (4, 40, EvidenceDirection::Unmethylated),
        ] {
            reducer
                .push(
                    EvidenceRow {
                        tile,
                        site,
                        partial: PartialSite::Separated {
                            raw: RawObservationKey {
                                role: ReadRole::R1,
                                raw_offset: 4,
                            },
                            reverse: false,
                        },
                        observations: [Some(RawMethylationEvidence { quality, direction }), None],
                        raw: None,
                    },
                    key,
                )
                .unwrap();
        }
        reducer.push_calls(batches.next().unwrap()).unwrap();
        assert!(batches.next().is_none());
        reducer.finish().unwrap();
        let (writer, calls, no_calls, _, _) = reducer.into_parts();
        writer.finish().unwrap();
        assert_eq!((calls, no_calls), (7, 2));
        let cg = per_contig[0].cg;
        assert_eq!(
            (
                cg.methylated,
                cg.unmethylated,
                cg.no_call,
                cg.callable_sites
            ),
            (3, 2, 2, 2)
        );
        let mut decoded = String::new();
        flate2::read::MultiGzDecoder::new(std::fs::File::open(&path).unwrap())
            .read_to_string(&mut decoded)
            .unwrap();
        assert_eq!(
            decoded,
            format!(
                "chr1\t1\t1\t50.000000\t2\t2\nchr1\t{0}\t{0}\t100.000000\t1\t0\n",
                TILE_SIZE + 1
            )
        );
        assert_eq!(
            CALL_THRESHOLD_Q32,
            ((19.0_f64.ln()) * (1_u64 << 32) as f64).round() as i128
        );
    }

    #[test]
    fn partial_site_collisions_distinguish_library_and_physical_geometry() {
        use crate::input::SampleId;
        use std::io::Read;

        let temp = tempfile::tempdir().unwrap();
        let fasta = temp.path().join("ref.fa");
        std::fs::write(&fasta, b">chr1\nCG\n").unwrap();
        let root = temp.path().join("ref");
        crate::reference::prepare_reference(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let memory = MemoryBudget::new(64 * 1024).unwrap();
        let sort_config = ExternalSortConfig {
            temp_root: temp.path().join("sort"),
            run_budget_divisor: 512,
            merge_fan_in: 2,
        };
        let path = temp.path().join("calls.gz");
        let mut coverage = BismarkCoverageConfig::cpg(
            Some(path.clone()),
            super::super::CoverageTarget::Sample(SampleId::new(1)),
        );
        let length_report = temp.path().join("length.tsv");
        coverage.fragment_length_methylation_path = Some(length_report.clone());
        let spill_tracker = SpillDiskTracker::new();
        let mut consumer = MolecularMethylationConsumer::new(
            &reference,
            coverage,
            FragmentEndIntervals::default(),
            End3p::default(),
            &sort_config,
            &memory,
            &spill_tracker,
        )
        .unwrap();
        let measured = |fragment_length, fragment_offset, reverse| PartialSite::Overlap {
            fragment_length,
            fragment_offset,
            reverse,
        };
        let first = |raw_offset| RawObservationKey {
            role: ReadRole::R1,
            raw_offset,
        };
        let opposite = |offset, length| {
            PartialSite::from_separated_opposite(first(offset), false, length).unwrap()
        };
        let cases = [
            (1, measured(30, 12, false), EvidenceDirection::Methylated),
            (1, measured(30, 12, false), EvidenceDirection::Unmethylated),
            (2, measured(30, 12, false), EvidenceDirection::Methylated),
            (1, measured(31, 12, false), EvidenceDirection::Methylated),
            (1, measured(30, 13, false), EvidenceDirection::Methylated),
            (1, measured(30, 12, true), EvidenceDirection::Methylated),
            // Existing support blocks only compatible copies.
            (
                1,
                PartialSite::Separated {
                    raw: first(10),
                    reverse: false,
                },
                EvidenceDirection::Unmethylated,
            ),
            (1, opposite(10, 50), EvidenceDirection::Methylated),
            (1, opposite(12, 31), EvidenceDirection::Unmethylated),
            // These two endpoint groups cannot be any of the shorter fragments.
            (1, opposite(12, 32), EvidenceDirection::Methylated),
            (1, opposite(12, 33), EvidenceDirection::Unmethylated),
        ];
        for (ordinal, (library, site, direction)) in cases.into_iter().enumerate() {
            consumer
                .push_group(
                    MolecularEvidence {
                        details: SiteDetails::Partial(vec![EvidenceRow {
                            tile: Tile {
                                sample: 1,
                                library,
                                contig: 0,
                                start: 0,
                            },
                            site: Site {
                                offset: 0,
                                orientation: GenomicOrientation::Forward,
                                context: CytosineContext::Cg,
                            },
                            partial: site,
                            observations: [
                                Some(RawMethylationEvidence {
                                    quality: 40,
                                    direction,
                                }),
                                None,
                            ],
                            raw: None,
                        }]),
                        ..Default::default()
                    },
                    ordinal as u64,
                )
                .unwrap();
        }
        assert!(!consumer.finishes_in_memory());
        let metrics = consumer.finish().unwrap();
        assert_eq!(metrics.molecule_site_calls, 7);
        let text = std::fs::read_to_string(length_report).unwrap();
        assert!(text.contains("<100\t0\t0\t0\t.\n"));
        assert!(text.contains("unknown_length\t0\t0\t0\t.\n"));
        assert!(text.contains("partial_call\t.\t5\t2\t0.714286\n"));
        let mut decoded = String::new();
        flate2::read::MultiGzDecoder::new(std::fs::File::open(path).unwrap())
            .read_to_string(&mut decoded)
            .unwrap();
        assert_eq!(decoded, "chr1\t1\t1\t71.428571\t5\t2\n");
    }
}
