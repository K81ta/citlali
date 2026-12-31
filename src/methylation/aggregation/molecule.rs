//! Direct FragmentRecord methylation evidence and site reduction.
mod non_conversion;
use crate::report::{qc::GroupSizes, Histogram};
pub(crate) use non_conversion::NonConversion;
#[cfg(test)]
use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::fragment_record::{
    AlignedInterval, BaseAcceptance, ChemistryComparison, End3p, EndLengths, FragmentEndIntervals,
    FragmentRecord, GenomicOrientation, RawObservation, RawObservationKey,
};
use crate::input::ReadRole;
use crate::methylation::{
    context::{classified_context, ClassifiedContext, Conversion},
    CytosineContext,
};
use crate::reference::CanonicalReference;
use crate::runtime::external_sort::{
    ExternalSortConfig, ExternalSorter, SortEncoder, SortRecordCodec, SpillDiskTracker,
};
use crate::runtime::memory::{vec_bytes, Capacity, MemoryError};

use super::call_records::{CallRecords, GroupCalls, Item, Locus};
use super::coverage::{CoverageWriter, TableStats};
use super::cpg_counts::{canonical_cpg, CpgCounts};
use super::decode::RowDecoder;
use super::fragment_length::{LengthBin, LengthCpg};
use super::mbias::{MbiasAccumulator, MbiasData};
use super::pat::{PatOutput, PatStats};
use super::{BismarkCoverageConfig, ContigCursor, MethylationSiteKey};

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

/// Whether one observation alone reaches the molecule-call odds threshold.
pub(crate) fn observation_can_call(quality: u8) -> bool {
    i128::from(PHRED_WEIGHT_Q32[usize::from(quality)]) >= CALL_THRESHOLD_Q32
}

#[derive(Debug, Clone, Copy, Default, serde::Serialize)]
pub struct ContextCallCounts {
    pub methylated: u64,
    pub unmethylated: u64,
    pub no_call: u64,
    /// `None` if the sites of this context were not kept apart.
    pub callable_sites: Option<u64>,
}

impl ContextCallCounts {
    fn add(&mut self, other: Self) {
        self.methylated += other.methylated;
        self.unmethylated += other.unmethylated;
        self.no_call += other.no_call;
        if let (Some(sites), Some(other)) = (&mut self.callable_sites, other.callable_sites) {
            *sites += other;
        }
    }

    fn add_calls(&mut self, [methylated, unmethylated, no_call]: StateCounts) {
        self.methylated += u64::from(methylated);
        self.unmethylated += u64::from(unmethylated);
        self.no_call += u64::from(no_call);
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
    /// Zero counts. Sites are counted for CpG, or for `all` contexts.
    fn counting_sites(all: bool) -> Self {
        let sites = |counted: bool| ContextCallCounts {
            callable_sites: counted.then_some(0),
            ..Default::default()
        };
        Self {
            cg: sites(true),
            chg: sites(all),
            chh: sites(all),
            unresolved: sites(all),
        }
    }

    fn add(&mut self, other: Self) {
        self.cg.add(other.cg);
        self.chg.add(other.chg);
        self.chh.add(other.chh);
        self.unresolved.add(other.unresolved);
    }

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

#[cfg(test)]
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

#[derive(Debug, Clone, Default, serde::Serialize)]
pub struct MethylationDetails {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub non_conversion: Option<NonConversion>,
    pub context_calls: ContextBreakdown,
    /// CpG cytosines by molecule depth. The strands count separately.
    pub site_depth_histogram: Histogram,
    pub cpg_coverage: CpgCoverage,
}

/// How much of the reference CpGs has a methylated or unmethylated call.
#[derive(Debug, Clone, Copy, Default, serde::Serialize)]
pub struct CpgCoverage {
    pub reference_cpgs: u64,
    pub forward: StrandCoverage,
    pub reverse: StrandCoverage,
}

#[derive(Debug, Clone, Copy, Default, serde::Serialize)]
pub struct StrandCoverage {
    pub covered_cpgs: u64,
    /// `None` for a reference without CpGs.
    pub fraction: Option<f64>,
}

impl CpgCoverage {
    fn new(reference_cpgs: u64, covered: [u64; 2]) -> Self {
        let [forward, reverse] = covered.map(|covered_cpgs| StrandCoverage {
            covered_cpgs,
            fraction: (reference_cpgs != 0).then(|| covered_cpgs as f64 / reference_cpgs as f64),
        });
        Self {
            reference_cpgs,
            forward,
            reverse,
        }
    }
}

/// The calls on each contig, in reference order.
pub(crate) struct ContigCalls {
    pub(crate) calls: Vec<ContextBreakdown>,
}

impl ContigCalls {
    fn new(contigs: usize, all_sites: bool) -> Self {
        Self {
            calls: vec![ContextBreakdown::counting_sites(all_sites); contigs],
        }
    }
}

#[derive(Debug, Clone, Copy, Serialize)]
pub struct MethylationSettings {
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

#[derive(Default)]
pub struct MolecularMethylationMetrics {
    pub confidence_rejected_fragments: u64,
    pub sites: u64,
    pub details: MethylationDetails,
    pub(crate) contig_calls: Option<ContigCalls>,
    pub path: Option<std::path::PathBuf>,
    pub(crate) pat: Option<PatStats>,
    pub(crate) cx_report: Option<TableStats>,
    pub(crate) cpg_report: Option<TableStats>,
    pub(crate) merged_coverage: Option<TableStats>,
    pub(crate) fragment_length_methylation: Option<std::path::PathBuf>,
    pub mbias: Option<MbiasData>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum EvidenceDirection {
    Methylated,
    Unmethylated,
}

#[cfg(test)]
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

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct RawMethylationEvidence {
    quality: u8,
    direction: EvidenceDirection,
}

fn signed_weight(observations: impl Iterator<Item = RawMethylationEvidence>) -> i128 {
    observations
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

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
struct Tile {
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

#[derive(Clone, Copy)]
struct WeightedSite {
    tile: Tile,
    site: Site,
    weight: i128,
    is_cpy: bool,
}

impl Tile {
    fn key(self, site: Site) -> MethylationSiteKey {
        MethylationSiteKey {
            contig_id: self.contig,
            reference_coordinate: self.start + u64::from(site.offset),
            genomic_orientation: site.orientation,
            context: site.context,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub(super) enum MolecularState {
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

    #[cfg(feature = "diagnostics")]
    fn trace(self, group: u64, tile: Tile, site: Site) {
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
            );
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
struct TileCalls {
    tile: Tile,
    calls: Vec<(Site, MolecularState)>,
}

impl TileCalls {
    // One batch has at most one call for each possible site in a tile.
    const BYTES: usize = TileCounts::KEYS * size_of::<(Site, MolecularState)>();

    fn read(row: &mut RowDecoder<'_>) -> Result<Self, String> {
        Ok(Self {
            tile: row.take()?,
            calls: row.list(|r| r.take())?,
        })
    }
}

/// Numbers of calls, in the order of `MolecularState`.
type StateCounts = [u32; 3];

/// All calls of one molecule on one contig, in the order of `CytosineContext`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
struct ContigTotals {
    contig: u64,
    contexts: [StateCounts; 4],
    /// Resolved CC and CT calls, methylated then unmethylated.
    cpy: [u32; 2],
}

/// The final site calls of one molecule.
#[derive(Debug, Default, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct MolecularEvidence {
    totals: Vec<ContigTotals>,
    /// The sites of CpG calls, or of all calls if they are reported.
    tiles: Vec<TileCalls>,
    length_bin: Option<LengthBin>,
    pat_contig: Option<u64>,
}

impl MolecularEvidence {
    pub(crate) fn heap_bytes(&self) -> usize {
        let calls: usize = self.tiles.iter().map(|tile| vec_bytes(&tile.calls)).sum();
        vec_bytes(&self.totals) + vec_bytes(&self.tiles) + calls
    }

    #[cfg(test)]
    pub(crate) fn with_length(length: Option<u64>) -> Self {
        Self {
            length_bin: Some(LengthBin::of(length)),
            ..Default::default()
        }
    }

    pub(crate) fn decode(bytes: &[u8], capacity: Capacity) -> Result<Self, String> {
        let mut row = RowDecoder::new(bytes, capacity.limit_bytes());
        let result = Self {
            totals: row.list(|r| r.take())?,
            tiles: row.list(TileCalls::read)?,
            length_bin: row.take()?,
            pat_contig: row.take()?,
        };
        row.finish()?;
        Ok(result)
    }

    #[cfg(test)]
    fn new(weights: &mut [WeightedSite], all_sites: bool) -> Self {
        Self::reduce(weights, all_sites, usize::MAX).unwrap()
    }

    fn reduce(
        weights: &mut [WeightedSite],
        all_sites: bool,
        available: usize,
    ) -> Result<Self, EvidenceError> {
        // Molecules can be scored before duplicate selection. Multiple
        // correspondences to a single cytosine always belong in the same call.
        weights.sort_unstable_by_key(|row| (row.tile, row.site));
        // Count the final shapes before allocating anything while weights
        // are live. Empty tiles and repeated observations need no call slots.
        let keep = |site: Site| all_sites || site.context == CytosineContext::Cg;
        let count_calls = |chunk: &[WeightedSite]| {
            chunk
                .chunk_by(|a, b| a.site == b.site)
                .filter(|rows| keep(rows[0].site))
                .count()
        };
        let contigs = weights
            .chunk_by(|a, b| a.tile.contig == b.tile.contig)
            .count();
        let mut batches = 0usize;
        let mut sites = 0usize;
        for chunk in weights.chunk_by(|a, b| a.tile == b.tile) {
            let n = count_calls(chunk);
            batches += usize::from(n > 0);
            sites += n;
        }
        let required = contigs
            .saturating_mul(size_of::<ContigTotals>())
            .saturating_add(batches.saturating_mul(size_of::<TileCalls>()))
            .saturating_add(sites.saturating_mul(size_of::<(Site, MolecularState)>()));
        if required > available {
            return Err(EvidenceError::Resource(
                MemoryError::MemoryRequestTooLarge {
                    requested_bytes: required,
                    limit_bytes: available,
                },
            ));
        }
        let mut totals = Vec::<ContigTotals>::with_capacity(contigs);
        let mut tiles = Vec::with_capacity(batches);
        for chunk in weights.chunk_by(|a, b| a.tile == b.tile) {
            let tile = chunk[0].tile;
            if totals.last().is_none_or(|last| last.contig != tile.contig) {
                totals.push(ContigTotals {
                    contig: tile.contig,
                    contexts: Default::default(),
                    cpy: [0; 2],
                });
            }
            let counts = totals.last_mut().expect("just pushed");
            let mut calls = Vec::with_capacity(count_calls(chunk));
            for rows in chunk.chunk_by(|a, b| a.site == b.site) {
                let weight = rows.iter().map(|row| row.weight).sum();
                let (site, call) = (rows[0].site, MolecularState::from_weight(weight));
                counts.contexts[site.context as usize][call as usize] += 1;
                let cpy = rows[0].is_cpy;
                counts.cpy[0] += u32::from(cpy && call == MolecularState::Methylated);
                counts.cpy[1] += u32::from(cpy && call == MolecularState::Unmethylated);
                if keep(site) {
                    calls.push((site, call));
                }
            }
            if calls.is_empty() {
                continue;
            }
            tiles.push(TileCalls { tile, calls });
        }
        Ok(Self {
            totals,
            tiles,
            length_bin: None,
            pat_contig: None,
        })
    }

    fn pat_calls(&self) -> impl Iterator<Item = (u64, u8)> {
        // A PAT source has one conversion for both mates. Canonicalization
        // shifts every reverse call by one, preserving the reducer's strict order.
        self.tiles.iter().flat_map(|batch| {
            batch.calls.iter().filter_map(move |&(site, call)| {
                if site.context != CytosineContext::Cg {
                    return None;
                }
                let base = match call {
                    MolecularState::Methylated => b'C',
                    MolecularState::Unmethylated => b'T',
                    MolecularState::NoCall => return None,
                };
                let pos =
                    canonical_cpg(batch.tile.start + u64::from(site.offset), site.orientation);
                Some((pos, base))
            })
        })
    }
}

/// Orders the calls of single molecules by reference tile.
struct EvidenceCodec;

impl SortRecordCodec<TileCalls> for EvidenceCodec {
    fn encode_sort_key(
        &self,
        calls: &TileCalls,
        out: &mut SortEncoder<'_>,
    ) -> Result<(), postcard::Error> {
        out.extend(&calls.tile.contig.to_be_bytes())?;
        out.extend(&calls.tile.start.to_be_bytes())
    }

    fn encode_record(
        &self,
        calls: &TileCalls,
        out: &mut SortEncoder<'_>,
    ) -> Result<(), postcard::Error> {
        out.postcard(calls)
    }

    fn decode_record(&self, encoded: &[u8]) -> Result<TileCalls, String> {
        let mut row = RowDecoder::new(encoded, TileCalls::BYTES);
        let batch = TileCalls::read(&mut row)?;
        row.finish()?;
        Ok(batch)
    }
}

#[derive(Debug)]
pub(crate) enum EvidenceError {
    Invalid(String),
    Resource(MemoryError),
}

impl From<EvidenceError> for String {
    fn from(error: EvidenceError) -> Self {
        match error {
            EvidenceError::Invalid(message) => message,
            EvidenceError::Resource(error) => error.to_string(),
        }
    }
}

impl From<EvidenceError> for crate::fragment_record::artifact::ArtifactError {
    fn from(error: EvidenceError) -> Self {
        match error {
            EvidenceError::Invalid(message) => Self::Invalid(message),
            EvidenceError::Resource(error) => Self::Resource(error),
        }
    }
}

/// Turns one record at a time into evidence, away from the ordered consumer.
pub(crate) struct EvidenceBuilder<'a> {
    reference: &'a CanonicalReference,
    settings: MethylationSettings,
    /// The 3′ lengths of trim and then of ignore.
    three_prime: [([u64; 2], End3p); 2],
    cpg_only: bool,
    all_sites: bool,
    pat: bool,
    length_bins: bool,
    confidence_rejected_fragments: u64,
    mbias: Option<MbiasAccumulator<'a>>,
    weights: Vec<WeightedSite>,
    workspace: Capacity,
}

/// Where the site calls are added up.
enum CpgStore<'a> {
    /// The first molecule decides, when the memory of the output stages is known.
    Undecided,
    Array(CpgCounts<'a>),
    Sorter,
}

pub struct MolecularMethylationConsumer<'a> {
    reference: &'a CanonicalReference,
    coverage: BismarkCoverageConfig,
    builder: EvidenceBuilder<'a>,
    non_conversion: Option<NonConversion>,
    contig_calls: ContigCalls,
    cpgs: CpgStore<'a>,
    /// The site calls that do not go to the CpG array.
    sorter: ExternalSorter<'a, TileCalls, EvidenceCodec>,
    sites: Capacity,
    extra_output_bytes: usize,
    depths: GroupSizes<'a>,
    calibration: Option<CallRecords<'a>>,
    pat: Option<PatOutput<'a>>,
    length_cpg: Option<Box<LengthCpg>>,
}

impl<'a> MolecularMethylationConsumer<'a> {
    pub fn new(
        reference: &'a CanonicalReference,
        coverage: BismarkCoverageConfig,
        ends: FragmentEndIntervals,
        ignore_end_3p: End3p,
        external_sort: &ExternalSortConfig,
        memory: &Capacity,
        spill_tracker: &'a SpillDiskTracker,
    ) -> Result<Self, String> {
        // The array and sorted tiles are alternative representations. The
        // rank for PAT is shared with the array and is included only once.
        let fixed = reference
            .contigs()
            .len()
            .checked_mul(size_of::<ContextBreakdown>())
            .and_then(|bytes| {
                bytes.checked_add(if coverage.fragment_length_methylation_path.is_some() {
                    size_of::<LengthCpg>()
                } else {
                    0
                })
            })
            .ok_or("methylation counter size overflow")?;
        let available = memory.after(fixed)?;
        let columns = 3
            + usize::from(coverage.mbias_report)
            + usize::from(coverage.pat_root.is_some())
            + usize::from(coverage.calibration_calls.is_some());
        let share = available.share(columns)?;
        let depths = GroupSizes::new(external_sort, &share, spill_tracker)?;
        let sorter = ExternalSorter::new(EvidenceCodec, external_sort, &share, spill_tracker)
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
                    &share,
                    spill_tracker,
                )
            })
            .transpose()?;
        let calibration = coverage
            .calibration_calls
            .as_ref()
            .map(|_| CallRecords::new(external_sort, &share, spill_tracker))
            .transpose()?;
        let mbias = coverage
            .mbias_report
            .then(|| MbiasAccumulator::new(external_sort, &share, spill_tracker))
            .transpose()?;
        let length_cpg = coverage
            .fragment_length_methylation_path
            .as_ref()
            .map(|_| Box::default());
        let all_sites = coverage.cx_report_path.is_some();
        Ok(Self {
            reference,
            non_conversion: (!coverage.cpg_only)
                .then(|| NonConversion::new(coverage.non_conversion_filter)),
            contig_calls: ContigCalls::new(reference.contigs().len(), all_sites),
            // A calibration quantifies a small sample many times, which is
            // cheaper to sort than to look up in all CpGs of the reference.
            cpgs: if all_sites || coverage.cpg_only {
                CpgStore::Sorter
            } else {
                CpgStore::Undecided
            },
            builder: EvidenceBuilder {
                reference,
                settings: MethylationSettings {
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
                all_sites,
                pat: pat.is_some(),
                length_bins: length_cpg.is_some(),
                confidence_rejected_fragments: 0,
                mbias,
                weights: Vec::new(),
                workspace: share,
            },
            coverage,
            sorter,
            sites: share,
            extra_output_bytes: 0,
            depths,
            calibration,
            pat,
            length_cpg,
        })
    }

    pub(crate) fn settings(&self) -> MethylationSettings {
        self.builder.settings
    }

    // The input and search workspaces have closed before opening any
    // table writers. PAT and coverage write in sequence.
    pub(crate) fn output_capacity(&mut self, capacity: Capacity) {
        self.extra_output_bytes = capacity.limit_bytes();
    }

    pub(crate) fn retained_bytes(&self) -> usize {
        let array = match &self.cpgs {
            CpgStore::Array(counts) => counts.retained_bytes(),
            _ => 0,
        };
        array + vec_bytes(&self.contig_calls.calls) + vec_bytes(&self.builder.weights)
    }

    pub(crate) fn builder(&mut self) -> &mut EvidenceBuilder<'a> {
        &mut self.builder
    }
}

/// The base of R1 and of R2 in one column of an interval.
fn mate_keys(
    interval: &AlignedInterval,
    index: u32,
    steps: [i64; 2],
) -> [Option<RawObservationKey>; 2] {
    ReadRole::ALL.map(|role| {
        let first = i64::from(interval.read_start[role.index()]?);
        Some(RawObservationKey {
            role,
            raw_offset: (first + steps[role.index()] * i64::from(index)) as u64,
        })
    })
}

impl EvidenceBuilder<'_> {
    pub(crate) fn prepare<B: std::ops::Deref<Target = [u8]>>(
        &mut self,
        record: &FragmentRecord<B>,
        projection_bytes: usize,
    ) -> Result<MolecularEvidence, EvidenceError> {
        let mut mbias = self.mbias.as_mut();
        let weights = &mut self.weights;
        weights.clear();
        // The bases of one source without a close competitor all count, even if
        // no coordinate is certain.
        let mut confidence_eligible = matches!(
            &record.sources[..],
            [source] if source.effective_acceptance() == Some(&BaseAcceptance::Unrivaled)
        );
        #[cfg(feature = "diagnostics")]
        let mut acceptance = crate::diagnostics::AcceptanceTally::new(record);
        let end_mask = record.end_mask(self.settings.end_excluded_bases, &self.three_prime);
        // The fragment length, for each read that reaches the far end of the fragment.
        let reached_length = ReadRole::ALL.map(|role| {
            let read = record.raw_read(role)?;
            let length = record.physical.fragment_length?;
            (length <= read.sequence.len() as u64).then_some(length)
        });
        let mut contigs = ContigCursor::new(self.reference);

        // A whole pattern represents one independent source.
        let pat_contig = match &record.sources[..] {
            [source] if self.pat && !record.equal_best_distinct_identity => Some(source.contig_id),
            _ => None,
        };
        for source in &record.sources {
            #[cfg(not(feature = "diagnostics"))]
            if source.effective_acceptance().is_none() {
                continue;
            }
            let orientation = source.orientation;
            let chemistry = match source.chemistry {
                ChemistryComparison::C2T => Conversion::C2T,
                ChemistryComparison::G2A => Conversion::G2A,
                ChemistryComparison::Dna => continue,
            };
            let contig = contigs
                .get(source.contig_id)
                .map_err(EvidenceError::Invalid)?;
            let steps = ReadRole::ALL.map(|role| if orientation.reverses(role) { -1 } else { 1 });
            let certain = source.intervals.iter().filter(|i| i.is_certain());
            for (interval, index) in certain
                .flat_map(|interval| (0..interval.length).map(move |index| (interval, index)))
            {
                let reference_coordinate = interval.reference_start + u64::from(index);
                let accepted = source.accepts(reference_coordinate);
                #[cfg(feature = "diagnostics")]
                acceptance.add(source, accepted, interval);
                if !accepted {
                    continue;
                }
                confidence_eligible = true;
                // The base that each mate read. Each has its own exclusions, and
                // the other one still counts.
                let keys = mate_keys(interval, index, steps);
                let retained = keys
                    .map(|key| key.is_some_and(|raw| end_mask.retains(raw.role, raw.raw_offset)));
                let terminal_excluded = !retained[0] && !retained[1];
                if terminal_excluded && mbias.is_none() {
                    continue;
                }
                let Some(ClassifiedContext { context, is_cpy }) =
                    classified_context(self.reference, contig, reference_coordinate, chemistry)
                        .map_err(|error| EvidenceError::Invalid(error.to_string()))?
                else {
                    continue;
                };

                // A calibration reports native CpG calls only.
                if self.cpg_only && context != CytosineContext::Cg {
                    continue;
                }

                let observed = keys.map(|key| {
                    let key = key?;
                    let raw = record.raw_observation(key)?;
                    let direction = observation_direction(&raw, orientation, chemistry)?;
                    // FASTQ input and artifact decoding both validate the range.
                    debug_assert!((33..=126).contains(&raw.quality));
                    let quality = raw.quality - 33;
                    Some((key, RawMethylationEvidence { quality, direction }))
                });

                if let Some(report) = &mut mbias {
                    for &(key, RawMethylationEvidence { direction, quality }) in
                        observed.iter().flatten()
                    {
                        if !observation_can_call(quality) {
                            continue;
                        }
                        report
                            .observe(key, context, chemistry, direction)
                            .map_err(EvidenceError::Invalid)?;
                        if let Some(length) = reached_length[key.role.index()]
                            && let Some(far_offset) = length
                                .checked_sub(1)
                                .and_then(|end| end.checked_sub(key.raw_offset))
                        {
                            let position = RawObservationKey {
                                raw_offset: far_offset,
                                ..key
                            };
                            report
                                .observe_far_end(position, context, chemistry, direction)
                                .map_err(EvidenceError::Invalid)?;
                        }
                    }
                }
                if terminal_excluded {
                    continue;
                }

                let tile = Tile {
                    contig: source.contig_id,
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
                let kept = observed
                    .into_iter()
                    .flatten()
                    .filter_map(|(key, observation)| {
                        retained[key.role.index()].then_some(observation)
                    });
                if weights.len() == weights.capacity() {
                    // The old allocation can remain live until the new one is filled.
                    let old = vec_bytes(weights);
                    let max = (self.workspace.limit_bytes() - old) / size_of::<WeightedSite>();
                    let next = weights.len().saturating_mul(2).max(4).min(max);
                    if next <= weights.len() {
                        return Err(EvidenceError::Resource(
                            MemoryError::MemoryRequestTooLarge {
                                requested_bytes: old.saturating_add(
                                    (weights.len() + 1).saturating_mul(size_of::<WeightedSite>()),
                                ),
                                limit_bytes: self.workspace.limit_bytes(),
                            },
                        ));
                    }
                    weights
                        .try_reserve_exact(next - weights.len())
                        .map_err(|e| EvidenceError::Invalid(e.to_string()))?;
                }
                weights.push(WeightedSite {
                    tile,
                    site,
                    weight: signed_weight(kept),
                    is_cpy,
                });
            }
        }
        #[cfg(feature = "diagnostics")]
        acceptance.finish(record.ordinal);
        if !confidence_eligible {
            self.confidence_rejected_fragments += 1;
        }
        // Reduction can only decrease the number of calls in any u32 counter.
        u32::try_from(weights.len()).map_err(|_| {
            EvidenceError::Invalid("too many weighted observations in one fragment".into())
        })?;
        let available = self.workspace.limit_bytes() - vec_bytes(weights);
        let mut molecular =
            MolecularEvidence::reduce(weights, self.all_sites, available.min(projection_bytes))?;
        molecular.pat_contig = pat_contig;
        if self.length_bins {
            molecular.length_bin = Some(LengthBin::of(record.physical.fragment_length));
        }
        Ok(molecular)
    }
}

impl<'a> MolecularMethylationConsumer<'a> {
    pub(crate) fn evidence_capacity(&self) -> Capacity {
        self.builder.workspace
    }

    /// Coordinate grouping knows this upper bound before it emits any winners.
    /// Ungrouped records stream directly to push_group without a hint.
    pub(crate) fn set_eligible_fragments(&mut self, count: u64) -> Result<(), String> {
        // The grouped pass decodes one representative in the space used by
        // weights and reduced evidence during ordered projection.
        self.builder.weights = Vec::new();
        // A complete CpG report already visits every reference CpG. Otherwise
        // sort the observed tiles below one eligible fragment per ten CpGs.
        if matches!(self.cpgs, CpgStore::Undecided)
            && self.coverage.cpg_report_path.is_none()
            && count > 0
            && CpgCounts::prefer_sorter(self.reference, count)?
        {
            self.cpgs = CpgStore::Sorter;
        }
        Ok(())
    }

    /// Capture native calls only after production has chosen its duplicate representative.
    pub(crate) fn compare_member(
        &mut self,
        key: &[u8],
        ordinal: u64,
        representative: Option<&MolecularEvidence>,
    ) -> Result<(), String> {
        let Some(journal) = self.calibration.as_mut() else {
            return Ok(());
        };
        let item = match representative {
            Some(evidence) => {
                let calls = evidence.tiles.iter().flat_map(|batch| {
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
                });
                let count = calls.clone().count();
                let live = vec_bytes(&self.builder.weights)
                    .saturating_add(evidence.heap_bytes())
                    .saturating_add(key.len())
                    .saturating_add(count.saturating_mul(size_of::<(Locus, u8)>()));
                self.builder
                    .workspace
                    .check(live)
                    .map_err(|e| e.to_string())?;
                let mut sites = Vec::with_capacity(count);
                sites.extend(calls);
                Item::Calls(GroupCalls {
                    representative: ordinal,
                    sites,
                })
            }
            None => Item::Duplicate(ordinal),
        };
        journal.push(key, item)
    }

    #[cfg_attr(not(feature = "diagnostics"), allow(unused_variables))]
    pub(crate) fn push_group(
        &mut self,
        evidence: MolecularEvidence,
        group_ordinal: u64,
    ) -> Result<(), String> {
        if let Some(qc) = &mut self.non_conversion
            && qc.exclude(&evidence.totals)?
        {
            return Ok(());
        }
        if let Some(pat) = &mut self.pat
            && let Some(contig) = evidence.pat_contig
        {
            pat.push_molecule(contig, evidence.pat_calls())?;
        }
        // Calls are already reduced once per CpG after mate overlap and
        // representative selection. The site reducer only adds their finalized states.
        let mut length_counts = [0, 0];
        for total in &evidence.totals {
            let calls = &mut self.contig_calls.calls[total.contig as usize];
            use CytosineContext::{Cg, Chg, Chh, Unresolved};
            for (context, &counts) in [Cg, Chg, Chh, Unresolved].into_iter().zip(&total.contexts) {
                calls.get_mut(context).add_calls(counts);
            }
            if self.length_cpg.is_some() {
                let [methylated, unmethylated, _] = total.contexts[Cg as usize];
                length_counts[0] += u64::from(methylated);
                length_counts[1] += u64::from(unmethylated);
            }
        }
        if let Some(report) = &mut self.length_cpg {
            let bin = evidence
                .length_bin
                .ok_or("missing fragment-length category")?;
            report.record(bin, length_counts[0], length_counts[1]);
        }
        if let CpgStore::Undecided = self.cpgs {
            let rank = self.pat.as_ref().map(|pat| &pat.rank);
            self.cpgs = match CpgCounts::new(self.reference, rank, &self.sites)? {
                Some(counts) => CpgStore::Array(counts),
                None => CpgStore::Sorter,
            };
        }
        for batch in evidence.tiles {
            #[cfg(feature = "diagnostics")]
            for &(site, call) in &batch.calls {
                call.trace(group_ordinal, batch.tile, site);
            }
            if let CpgStore::Array(counts) = &mut self.cpgs {
                for (site, call) in batch.calls {
                    let position = batch.tile.start + u64::from(site.offset);
                    counts.add(batch.tile.contig, position, site.orientation, call)?;
                }
                continue;
            }
            self.sorter.push(batch).map_err(|error| error.to_string())?;
        }
        Ok(())
    }

    pub fn finish(self) -> Result<MolecularMethylationMetrics, String> {
        let threads = self.coverage.output_threads.max(1);
        self.finish_with_threads(threads)
    }

    pub(crate) fn finish_with_threads(
        mut self,
        output_threads: usize,
    ) -> Result<MolecularMethylationMetrics, String> {
        let output_threads = output_threads.max(1);
        let coverage = self.coverage;
        self.builder.weights = Vec::new();
        // Each completed QC column retains at most its dense quarter.
        // The evidence vector is gone, then the site store and depth sort
        // close before deferred table compression and PAT begin.
        let column = self.sites.limit_bytes();
        let freed_qc = column - column / 4;
        let mbias = self
            .builder
            .mbias
            .take()
            .map(MbiasAccumulator::into_data)
            .transpose()?;
        let during = self
            .extra_output_bytes
            .checked_add(column)
            .and_then(|n| n.checked_add(usize::from(mbias.is_some()) * freed_qc))
            .ok_or("table workspace overflow")?;
        let after = during
            .checked_add(column)
            .and_then(|n| n.checked_add(freed_qc))
            .ok_or("table workspace overflow")?;
        let during = Capacity::new(during).map_err(|e| e.to_string())?;
        // Only sorted calls need a tile accumulator. It coexists with one
        // decoded batch and the table streams until the last site is sent.
        let (during, counts) = if matches!(self.cpgs, CpgStore::Sorter) {
            (
                during.after(TileCounts::BYTES + TileCalls::BYTES)?,
                TileCounts::new(),
            )
        } else {
            (during, TileCounts::default())
        };
        let after = Capacity::new(after).map_err(|e| e.to_string())?;
        if let Some(pat) = &mut self.pat {
            pat.set_output_capacity(after);
        }
        let writer =
            CoverageWriter::create(self.reference, &coverage, output_threads, &during, &after)
                .map_err(|error| error.to_string())?;
        let mut reducer = Reducer::new(writer, &mut self.contig_calls.calls, self.depths, counts);
        let result = match self.cpgs {
            CpgStore::Array(counts) => {
                drop(self.sorter);
                counts.finish(|key, calls| reducer.publish(key, calls))
            }
            CpgStore::Undecided | CpgStore::Sorter => self
                .sorter
                .finish(|batch| reducer.push_calls(batch))
                .map_err(|error| error.to_string()),
        };
        if let Err(error) = result {
            // Dropping `reducer` drops all open `TableWriter`s (joining their
            // background threads and removing their `.partial` files).
            drop(reducer);
            return Err(error);
        }
        reducer.finish()?;
        let Reducer {
            writer,
            site_depth_histogram,
            covered_cpgs,
            counts,
            ..
        } = reducer;
        drop(counts);
        let mut context_calls = ContextBreakdown::counting_sites(self.builder.all_sites);
        for calls in &self.contig_calls.calls {
            context_calls.add(*calls);
        }
        // A calibration does not report coverage.
        let cpg_coverage = if self.builder.cpg_only {
            CpgCoverage::default()
        } else {
            let reference_cpgs = self.reference.cpg_count().map_err(|e| e.to_string())?;
            CpgCoverage::new(reference_cpgs, covered_cpgs)
        };
        let site_depth_histogram = site_depth_histogram.finish()?;
        let coverage_stats = writer.finish().map_err(|error| error.to_string())?;
        let mut metrics = MolecularMethylationMetrics {
            confidence_rejected_fragments: self.builder.confidence_rejected_fragments,
            ..Default::default()
        };
        if let Some(report) = self.length_cpg {
            let path = coverage
                .fragment_length_methylation_path
                .expect("path for enabled fragment-length report");
            report.finish(
                &path,
                [context_calls.cg.methylated, context_calls.cg.unmethylated],
            )?;
            metrics.fragment_length_methylation = Some(path);
        }
        metrics.cx_report = coverage_stats.cx_report;
        metrics.cpg_report = coverage_stats.cpg_report;
        metrics.merged_coverage = coverage_stats.merged_coverage;
        metrics.path = coverage.coverage_path;
        metrics.sites = coverage_stats.records_written;
        if let Some(calibration) = self.calibration {
            calibration.finish(
                coverage
                    .calibration_calls
                    .as_deref()
                    .expect("requested comparison journal"),
            )?;
        }
        metrics.details.non_conversion = self.non_conversion.map(NonConversion::finish);
        metrics.details.context_calls = context_calls;
        metrics.details.site_depth_histogram = site_depth_histogram;
        metrics.details.cpg_coverage = cpg_coverage;
        metrics.contig_calls = Some(self.contig_calls);
        metrics.pat = self.pat.map(|pat| pat.finish(output_threads)).transpose()?;
        metrics.mbias = mbias;
        Ok(metrics)
    }
}

// The index is reused across tiles. A slot is current only if its resident
// row has the same site, so an empty/sparse tile need not clear the index.
#[derive(Default)]
struct TileCounts {
    slots: Box<[u16]>,
    rows: Vec<(Site, [u64; 3])>,
}

impl TileCounts {
    const ORIENTATIONS: usize = 2;
    const CONTEXTS: usize = 4;
    const KEYS: usize = TILE_SIZE as usize * Self::ORIENTATIONS * Self::CONTEXTS;

    const BYTES: usize = Self::KEYS * (size_of::<u16>() + size_of::<(Site, [u64; 3])>());

    fn slot(site: Site) -> usize {
        let (strand, context) = (site.orientation as usize, site.context as usize);
        (usize::from(site.offset) * Self::ORIENTATIONS + strand) * Self::CONTEXTS + context
    }

    fn new() -> Self {
        Self {
            slots: vec![0; Self::KEYS].into_boxed_slice(),
            rows: Vec::with_capacity(Self::KEYS),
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
    /// Has the calls already. The sites are counted here.
    contig_calls: &'stats mut [ContextBreakdown],
    writer: CoverageWriter<'a>,
    tile: Option<Tile>,
    counts: TileCounts,
    site_depth_histogram: GroupSizes<'a>,
    /// CpGs with a methylated or unmethylated call on each strand.
    covered_cpgs: [u64; 2],
}
impl<'a, 'stats> Reducer<'a, 'stats> {
    fn new(
        writer: CoverageWriter<'a>,
        contig_calls: &'stats mut [ContextBreakdown],
        site_depth_histogram: GroupSizes<'a>,
        counts: TileCounts,
    ) -> Self {
        Self {
            contig_calls,
            writer,
            tile: None,
            counts,
            site_depth_histogram,
            covered_cpgs: [0; 2],
        }
    }

    fn select_tile(&mut self, tile: Tile) -> Result<(), String> {
        if self.tile != Some(tile) {
            self.finish()?;
            self.tile = Some(tile);
        }
        Ok(())
    }

    fn push_calls(&mut self, batch: TileCalls) -> Result<(), String> {
        self.select_tile(batch.tile)?;
        for (site, call) in batch.calls {
            self.counts.add(site, call);
        }
        Ok(())
    }

    fn finish(&mut self) -> Result<(), String> {
        let Some(tile) = self.tile.take() else {
            return Ok(());
        };
        // Calls arrive in batches within a tile. Publish each site once, in order.
        let mut counts = std::mem::take(&mut self.counts);
        let result = counts
            .drain()
            .try_for_each(|(site, [methylated, unmethylated, _])| {
                self.publish(tile.key(site), [methylated, unmethylated])
            });
        self.counts = counts;
        result
    }

    /// Takes a site with at least one call or NoCall.
    fn publish(
        &mut self,
        key: MethylationSiteKey,
        [methylated, unmethylated]: [u64; 2],
    ) -> Result<(), String> {
        let depth = methylated + unmethylated;
        let covered = u64::from(depth != 0);
        let calls = self.contig_calls[key.contig_id as usize].get_mut(key.context);
        *calls.callable_sites.as_mut().expect("counted context") += covered;
        if key.context == CytosineContext::Cg {
            self.site_depth_histogram.add(depth)?;
            self.covered_cpgs[key.genomic_orientation as usize] += covered;
        }
        if key.context == CytosineContext::Unresolved {
            return Ok(());
        }
        self.writer.write_site(key, methylated, unmethylated)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::methylation::context::reference_context;

    fn weighted(tile: Tile, site: Site, weight: i128) -> WeightedSite {
        WeightedSite {
            tile,
            site,
            weight,
            is_cpy: false,
        }
    }

    #[test]
    fn cpy_is_counted_after_consensus_and_survives_candidate_encoding() {
        #[cfg(target_arch = "x86_64")]
        {
            assert_eq!(size_of::<Site>(), 4);
            assert_eq!(size_of::<WeightedSite>(), 48);
            assert_eq!(size_of::<MolecularEvidence>(), 72);
            assert_eq!(size_of::<ContigTotals>(), 64);
        }
        let row = |contig, offset, weight| WeightedSite {
            tile: Tile { contig, start: 0 },
            site: Site {
                offset,
                orientation: GenomicOrientation::Reverse,
                context: CytosineContext::Chh,
            },
            weight,
            is_cpy: true,
        };
        let q = CALL_THRESHOLD_Q32;
        let mut rows = [
            row(0, 0, q - 1),
            row(0, 0, q - 1),
            row(0, 1, -q),
            row(0, 2, q),
            row(0, 2, -q),
        ];
        let expected = size_of::<ContigTotals>()
            + size_of::<TileCalls>()
            + 3 * size_of::<(Site, MolecularState)>();
        assert!(MolecularEvidence::reduce(&mut rows, true, expected - 1).is_err());
        let full = MolecularEvidence::reduce(&mut rows, true, expected).unwrap();
        assert_eq!(full.heap_bytes(), expected);
        let bytes = postcard::to_allocvec(&full).unwrap();
        assert_eq!(
            MolecularEvidence::decode(&bytes, Capacity::new(expected).unwrap()).unwrap(),
            full
        );
        assert!(MolecularEvidence::decode(&bytes, Capacity::new(expected - 1).unwrap()).is_err());
        let single = MolecularEvidence::new(&mut rows, false);
        assert_eq!(single.totals[0].cpy, [1, 1]);
        assert_eq!(single.totals[0].contexts[2], [1, 1, 1]);
        assert_eq!(single.heap_bytes(), size_of::<ContigTotals>());
        let mut split = rows.to_vec();
        split.extend((0..65536).map(|i| {
            let mut entry = row(1, (i % TILE_SIZE) as u16, q);
            entry.tile.start = i / TILE_SIZE * TILE_SIZE;
            entry
        }));
        let evidence = MolecularEvidence::new(&mut split, false);
        assert!(evidence.tiles.is_empty());
        assert_eq!(evidence.totals[1].cpy, [65536, 0]);
        assert_eq!(
            evidence.heap_bytes(),
            evidence.totals.capacity() * size_of::<ContigTotals>()
        );
        let bytes = postcard::to_allocvec(&evidence).unwrap();
        assert_eq!(
            postcard::from_bytes::<MolecularEvidence>(&bytes).unwrap(),
            evidence
        );
        assert_eq!(
            postcard::to_allocvec(&MolecularEvidence::default())
                .unwrap()
                .len(),
            4
        );
    }

    #[test]
    fn tile_counts_reuse_slots_without_losing_distinct_sites() {
        use CytosineContext::{Cg, Chg, Chh, Unresolved};
        use GenomicOrientation::{Forward, Reverse};
        use MolecularState::{Methylated, NoCall, Unmethylated};
        let mut dense = TileCounts::new();
        assert_eq!(
            std::mem::size_of_val(&*dense.slots) + vec_bytes(&dense.rows),
            TileCounts::BYTES
        );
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
    fn two_subthreshold_observations_can_support_one_call() {
        assert!(!observation_can_call(8));
        assert!(observation_can_call(9));
        let observation = Some(RawMethylationEvidence {
            quality: 8,
            direction: EvidenceDirection::Methylated,
        });
        assert_eq!(
            MolecularState::from_weight(signed_weight(observation.into_iter())),
            MolecularState::NoCall
        );
        assert_eq!(
            MolecularState::from_weight(signed_weight(
                [observation, observation].into_iter().flatten()
            )),
            MolecularState::Methylated
        );
    }

    #[test]
    fn calibration_does_not_read_the_cpg_rank() {
        let temp = tempfile::tempdir().unwrap();
        let (fasta, root) = (temp.path().join("ref.fa"), temp.path().join("ref"));
        std::fs::write(&fasta, ">c\nTTCGTT\n").unwrap();
        crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
        std::fs::write(root.join("reference/cpg-rank.bin"), b"truncated").unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        assert!(reference.cpg_count().is_err());

        let run = |config| {
            let memory = Capacity::new(64 * 1024 * 1024).unwrap();
            let spill = SpillDiskTracker::new();
            let sort = ExternalSortConfig {
                temp_root: temp.path().join("sort"),
                run_budget_divisor: 8,
                merge_fan_in: 8,
            };
            let mut consumer = MolecularMethylationConsumer::new(
                &reference,
                config,
                Default::default(),
                End3p::Read,
                &sort,
                &memory,
                &spill,
            )?;
            let tile = Tile {
                contig: 0,
                start: 0,
            };
            let site = Site {
                offset: 2,
                orientation: GenomicOrientation::Forward,
                context: CytosineContext::Cg,
            };
            let evidence =
                MolecularEvidence::new(&mut [weighted(tile, site, CALL_THRESHOLD_Q32)], false);
            consumer.push_group(evidence, 0)?;
            consumer.finish().map(|metrics| metrics.details)
        };
        let details = run(BismarkCoverageConfig::calibration(None)).unwrap();
        assert!(details.non_conversion.is_none());
        assert_eq!(details.context_calls.cg.methylated, 1);
        assert_eq!(details.cpg_coverage.reference_cpgs, 0);
        assert!(run(BismarkCoverageConfig::cpg(None)).is_err());
    }

    #[test]
    fn contig_end_omissions_do_not_change_strand_coverage() {
        use std::io::Read;
        use GenomicOrientation::{Forward, Reverse};

        let temp = tempfile::tempdir().unwrap();
        let (fasta, root) = (temp.path().join("ref.fa"), temp.path().join("ref"));
        std::fs::write(&fasta, ">first\nCGA\n>last\nACG\n").unwrap();
        crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let memory = Capacity::new(64 * 1024 * 1024).unwrap();
        let spill = SpillDiskTracker::new();
        let sort = ExternalSortConfig {
            temp_root: temp.path().join("sort"),
            run_budget_divisor: 8,
            merge_fan_in: 8,
        };
        let mut config = BismarkCoverageConfig::cpg(None);
        let cpg = temp.path().join("cpg.gz");
        let cx = temp.path().join("cx.gz");
        config.cpg_report_path = Some(cpg.clone());
        config.cx_report_path = Some(cx.clone());
        let mut consumer = MolecularMethylationConsumer::new(
            &reference,
            config,
            Default::default(),
            End3p::Read,
            &sort,
            &memory,
            &spill,
        )
        .unwrap();
        for (contig, offset, orientation) in [(0, 1, Reverse), (1, 1, Forward)] {
            let tile = Tile { contig, start: 0 };
            let site = Site {
                offset,
                orientation,
                context: CytosineContext::Cg,
            };
            let evidence =
                MolecularEvidence::new(&mut [weighted(tile, site, CALL_THRESHOLD_Q32)], true);
            consumer.push_group(evidence, contig).unwrap();
        }
        let coverage = consumer.finish().unwrap().details.cpg_coverage;
        assert_eq!(coverage.reference_cpgs, 2);
        for strand in [coverage.forward, coverage.reverse] {
            assert_eq!(strand.covered_cpgs, 1);
            assert_eq!(strand.fraction, Some(0.5));
        }
        // Only the uncovered forward cytosine on the first contig survives.
        for (path, expected) in [(cpg, "first\t1\t+\t0\t0\tCG\tCGA\n"), (cx, "")] {
            let mut text = String::new();
            flate2::read::MultiGzDecoder::new(std::fs::File::open(path).unwrap())
                .read_to_string(&mut text)
                .unwrap();
            assert_eq!(text, expected);
        }
    }

    #[test]
    fn cpg_array_and_sorter_give_the_same_outputs() {
        use std::io::Read;
        const SMALL: usize = 512 * 1024;
        let temp = tempfile::tempdir().unwrap();
        let fasta = temp.path().join("ref.fa");
        // CpGs across blocks, tiles and words, at both ends of the contigs, and a
        // contig without any. The array takes more than a third of the small budget.
        let filler = b"CGACGTTNCGCGAT".repeat(10_010);
        let mut first = b"CGCGCGCAAG".to_vec();
        first.resize(1023, b'A');
        first.extend(b"CGCG");
        let contigs: [&[u8]; 5] = [&first, &filler, b"GATTC", b"G", b"ACG"];
        let mut text = Vec::new();
        for (i, contig) in contigs.iter().enumerate() {
            text.extend(format!(">c{i}\n").bytes().chain(contig.iter().copied()));
            text.push(b'\n');
        }
        std::fs::write(&fasta, text).unwrap();
        let root = temp.path().join("ref");
        crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let cpgs = reference.cpg_count().unwrap();
        assert_eq!(cpgs, 4 * 10_010 + 6);
        assert!(cpgs as usize * 32 > SMALL / 3);

        // Cytosines in reference order.
        let mut cytosines = Vec::new();
        for contig in reference.contigs() {
            for position in 0..contig.base_length {
                for chemistry in [Conversion::C2T, Conversion::G2A] {
                    let context = reference_context(&reference, contig, position, chemistry);
                    if let Some(context) = context.unwrap() {
                        let tile = Tile {
                            contig: contig.internal_id,
                            start: position / TILE_SIZE * TILE_SIZE,
                        };
                        let site = Site {
                            offset: (position % TILE_SIZE) as u16,
                            orientation: match chemistry {
                                Conversion::C2T => GenomicOrientation::Forward,
                                Conversion::G2A => GenomicOrientation::Reverse,
                            },
                            context,
                        };
                        cytosines.push((tile, site));
                    }
                }
            }
        }
        let weights = |molecule: usize| {
            // Far apart, unordered, and often on the same sites.
            let first = molecule * 7_919 % 400 * (cytosines.len() / 400);
            (first..(first + 12 + molecule % 5).min(cytosines.len()))
                .chain((molecule % 50 == 0).then_some(cytosines.len() - 1))
                .map(|i| {
                    let (tile, site) = cytosines[i];
                    // Some cytosines have NoCalls only.
                    let weight = match (i % 11, (i + molecule) % 4) {
                        (0, _) | (_, 0) => 0,
                        (_, 1) => -CALL_THRESHOLD_Q32,
                        _ => CALL_THRESHOLD_Q32,
                    };
                    weighted(tile, site, weight)
                })
                .collect::<Vec<_>>()
        };

        let run = |name: &str, bytes, cx: bool, report: bool, hint, array: bool| {
            let out = temp.path().join(name);
            std::fs::create_dir(&out).unwrap();
            let mut config = BismarkCoverageConfig::cpg(Some(out.join("cov.gz")));
            config.merged_coverage_path = Some(out.join("merged.gz"));
            config.cpg_report_path = report.then(|| out.join("cpg.gz"));
            config.fragment_length_methylation_path = Some(out.join("length.tsv"));
            config.pat_root = (bytes != SMALL).then(|| out.clone());
            config.cx_report_path = cx.then(|| temp.path().join("cx.gz"));
            config.compression_level = 1;
            let memory = Capacity::new(bytes).unwrap();
            let spill = SpillDiskTracker::new();
            let sort = ExternalSortConfig {
                temp_root: temp.path().join("sort"),
                run_budget_divisor: 8,
                merge_fan_in: 8,
            };
            let ends = Default::default();
            let mut consumer = MolecularMethylationConsumer::new(
                &reference,
                config,
                ends,
                End3p::Read,
                &sort,
                &memory,
                &spill,
            )
            .unwrap();
            if let Some(count) = hint {
                consumer.set_eligible_fragments(count).unwrap();
            }
            // Mixed observations can span contigs and conversions, so keep them out of PAT.
            for molecule in 0..4_000 {
                let mut evidence = MolecularEvidence::new(&mut weights(molecule), cx);
                evidence.length_bin = Some(LengthBin::of(Some(100 + molecule as u64 % 300)));
                consumer.push_group(evidence, molecule as u64).unwrap();
            }
            // Leave the third CpG unobserved. The second is a NoCall.
            // The reverse calls at 1 and 1024 map to 0 and 1023.
            for (ordinal, orientation, sign) in [
                (4000, GenomicOrientation::Forward, 1),
                (4001, GenomicOrientation::Reverse, -1),
            ] {
                // Each strand of c0 has three CpGs, a CHH and two more CpGs.
                let mut weights: Vec<_> = cytosines
                    .iter()
                    .take_while(|(tile, _)| tile.contig == 0)
                    .filter(|(_, site)| site.orientation == orientation)
                    .zip([Some(1), Some(0), None, Some(1), Some(-1), Some(1)])
                    .filter_map(|(&(tile, site), state)| {
                        Some(weighted(tile, site, state? * sign * CALL_THRESHOLD_Q32))
                    })
                    .collect();
                if orientation == GenomicOrientation::Reverse {
                    // Exercise the reducer's ordering across tiles and within each tile.
                    weights.reverse();
                }
                let mut evidence = MolecularEvidence::new(&mut weights, cx);
                if orientation == GenomicOrientation::Reverse {
                    assert_eq!(
                        evidence.pat_calls().collect::<Vec<_>>(),
                        [(0, b'T'), (1023, b'C'), (1025, b'T')]
                    );
                }
                evidence.length_bin = Some(LengthBin::of(Some(1027)));
                evidence.pat_contig = Some(0);
                consumer.push_group(evidence, ordinal).unwrap();
            }
            assert_eq!(matches!(consumer.cpgs, CpgStore::Array(_)), array, "{name}");
            assert_eq!(matches!(consumer.cpgs, CpgStore::Sorter), !array, "{name}");
            // The report writer has no room next to the small sorter.
            if bytes == SMALL {
                consumer.output_capacity(Capacity::new(SMALL).unwrap());
            }
            let metrics = consumer.finish().unwrap();
            assert_eq!(spill.high_water_bytes() > 0, bytes == SMALL, "{name}");
            let per_contig = metrics.contig_calls.as_ref().unwrap().calls.clone();
            let files: BTreeMap<_, _> = std::fs::read_dir(&out)
                .unwrap()
                .map(|file| file.unwrap())
                .map(|file| (file.file_name(), std::fs::read(file.path()).unwrap()))
                .collect();
            drop(metrics.contig_calls);
            assert_eq!(spill.live_bytes(), 0);
            let details = serde_json::to_value(&metrics.details).unwrap();
            (files, details, serde_json::to_value(per_contig).unwrap())
        };
        let ample = 64 * 1024 * 1024;
        // Without a grouping pass there is no estimate. Keep the memory-only policy.
        let ungrouped = run("no-dedup", ample, false, false, None, true);
        let sparse = Some(cpgs / 10);
        assert_eq!(ungrouped, run("sparse", ample, false, false, sparse, false));
        let dense = Some(cpgs.div_ceil(10));
        assert_eq!(ungrouped, run("boundary", ample, false, false, dense, true));

        // Listing every reference CpG keeps the array even with a sparse hint.
        let mut array = run("array", ample, false, true, sparse, true);
        let covered = &array.1["cpg_coverage"];
        assert_eq!(covered["reference_cpgs"], cpgs);
        let [forward, reverse] = ["forward", "reverse"].map(|strand| {
            let covered_cpgs = covered[strand]["covered_cpgs"].as_u64().unwrap();
            let fraction = covered[strand]["fraction"].as_f64().unwrap();
            assert_eq!(fraction, covered_cpgs as f64 / cpgs as f64);
            covered_cpgs
        });
        let calls = &array.1["context_calls"];
        assert_eq!(calls["cg"]["callable_sites"], forward + reverse);
        assert!(forward > 0 && reverse > 0 && calls["chg"]["callable_sites"].is_null());
        let depths = array.1["site_depth_histogram"].as_object().unwrap();
        assert!(depths["0"].as_u64().unwrap() > 0);
        let covered: u64 = depths
            .iter()
            .filter(|(depth, _)| *depth != "0")
            .map(|(_, n)| n.as_u64().unwrap())
            .sum();
        assert_eq!(covered, forward + reverse);

        // Keeping all contexts takes the sorter and adds only their sites.
        let mut all = run("all", ample, true, true, dense, false);
        let mut patterns = String::new();
        flate2::read::MultiGzDecoder::new(
            array.0[std::ffi::OsStr::new("methylation.pat.gz")].as_slice(),
        )
        .read_to_string(&mut patterns)
        .unwrap();
        assert_eq!(patterns, "c0\t1\tC..TC\t1\nc0\t1\tT..CT\t1\n");
        assert_eq!(array.0.len(), 6);
        assert_eq!(array.0, all.0);
        let rows = all.2.as_array_mut().unwrap();
        for calls in rows.iter_mut().chain([&mut all.1["context_calls"]]) {
            for context in ["chg", "chh", "unresolved"] {
                assert!(calls[context]["callable_sites"].take().is_u64());
            }
        }
        assert_eq!((&array.1, &array.2), (&all.1, &all.2));

        let sorted = run("sorted", SMALL, false, true, dense, false);
        array
            .0
            .retain(|name, _| !name.to_str().unwrap().contains(".pat."));
        assert_eq!(array.0.len(), 4);
        assert_eq!(array, sorted);
    }

    #[test]
    fn molecule_site_counts_once_and_requires_likelihood_odds() {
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
        let config = BismarkCoverageConfig::cpg(Some(path.clone()));
        let memory = Capacity::new(1024 * 1024).unwrap();
        let writer = CoverageWriter::create(&reference, &config, 1, &memory, &memory).unwrap();
        let mut per_contig = [ContextBreakdown::counting_sites(true)];
        let mut totals = StateCounts::default();
        let spill = SpillDiskTracker::new();
        let config = ExternalSortConfig {
            temp_root: temp.path().to_owned(),
            merge_fan_in: 2,
            run_budget_divisor: 4,
        };
        let sizes = GroupSizes::new(&config, &memory, &spill).unwrap();
        let mut reducer = Reducer::new(writer, &mut per_contig, sizes, TileCounts::new());
        // Two molecules independently contribute a completed call at the
        // same coordinate as the molecules below.
        let tile = Tile {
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
            &mut [
                weighted(tile, site, weak),
                weighted(next, site, CALL_THRESHOLD_Q32),
                weighted(tile, site, weak),
            ],
            false,
        );
        let mut add = |evidence: &MolecularEvidence| {
            assert_eq!(evidence.totals.len(), 1);
            let cg = evidence.totals[0].contexts[CytosineContext::Cg as usize];
            for (total, count) in totals.iter_mut().zip(cg) {
                *total += count;
            }
        };
        add(&packed);
        let mut batches = packed.tiles.into_iter();
        reducer.push_calls(batches.next().unwrap()).unwrap();
        reducer
            .push_calls(TileCalls {
                tile,
                calls: vec![(site, MolecularState::Unmethylated)],
            })
            .unwrap();
        // a: repeated observations still produce one molecule/site call;
        // b: Q2 lacks 95% odds; c: confident U; d: conflicting equal Q cancels.
        use EvidenceDirection::{Methylated, Unmethylated};
        for molecule in [
            &[(40, Methylated), (40, Methylated)][..],
            &[(2, Methylated)],
            &[(40, Unmethylated)],
            &[(40, Methylated), (40, Unmethylated)],
        ] {
            let weights = molecule.iter().map(|&(quality, direction)| {
                let observation = RawMethylationEvidence { quality, direction };
                weighted(tile, site, signed_weight(std::iter::once(observation)))
            });
            let evidence = MolecularEvidence::new(&mut weights.collect::<Vec<_>>(), false);
            add(&evidence);
            reducer
                .push_calls(evidence.tiles.into_iter().next().unwrap())
                .unwrap();
        }
        reducer.push_calls(batches.next().unwrap()).unwrap();
        assert!(batches.next().is_none());
        reducer.finish().unwrap();
        let depths = reducer.site_depth_histogram.finish().unwrap();
        assert_eq!(
            serde_json::to_value(depths).unwrap(),
            serde_json::json!({"1":1,"4":1})
        );
        assert_eq!(reducer.covered_cpgs, [2, 0]);
        reducer.writer.finish().unwrap();
        // Without the call that did not come from evidence.
        assert_eq!(totals, [3, 1, 2]);
        assert_eq!(per_contig[0].cg.callable_sites, Some(2));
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
}
