//! Stage trace of the production pipeline for `benchmarks/placement_bench`.
//!
//! Compiled only with `--features diagnostics`. Every hook is a no-op until
//! [`run`] opens the one session of the process, and none of them feeds back
//! into mapping. Only the two explicit overrides, enlarged search limits and
//! injected true loci, change what the mapper sees.
use std::cell::RefCell;
use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::{Mutex, MutexGuard, OnceLock};

use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use serde::Serialize;
use serde_json::{json, Value};

use crate::fragment_record::{
    AllBestInvariant, ChemistryComparison, CorrespondenceAcceptance, FragmentRecord,
    GenomicOrientation, MappingState, MapqEvidence, PhysicalResolution, RawObservationKey,
    RawReferenceInvariant, SegmentTransitionKind,
};
use crate::mapper::align::{ComparisonPolicy, MethConversion};
use crate::mapper::evidence::EvidenceAtom;
use crate::reference::CanonicalReference;

/// Overrides that leave production behavior. The default is a plain trace.
#[derive(Debug, Default, Clone)]
pub struct Options {
    pub enlarge_budget: bool,
    /// `truth.tsv.gz` whose loci are offered as additional anchors.
    pub inject_truth: Option<PathBuf>,
}

#[derive(Default)]
struct Session {
    enlarge: bool,
    truth: HashMap<Vec<u8>, Truth>,
    contigs: OnceLock<Vec<String>>,
    collected: Mutex<Collected>,
}

#[derive(Default)]
struct Collected {
    fragments: BTreeMap<u64, FragmentTrace>,
    /// Group ordinal to the global ordinal of the fragment that represents it.
    representatives: HashMap<u64, u64>,
    calls: Vec<Call>,
    no_calls: u64,
    sites: SiteSuppression,
}

static SESSION: OnceLock<Session> = OnceLock::new();

thread_local! {
    static MAPPING: RefCell<Option<Box<MappingTrace>>> = const { RefCell::new(None) };
}

fn collected() -> Option<MutexGuard<'static, Collected>> {
    let session = SESSION.get()?;
    Some(session.collected.lock().expect("diagnostic collector"))
}

fn fragment(ordinal: u64, update: impl FnOnce(&mut FragmentTrace)) {
    if let Some(mut all) = collected() {
        update(all.fragments.entry(ordinal).or_default());
    }
}

fn mapping(update: impl FnOnce(&mut MappingTrace)) {
    MAPPING.with_borrow_mut(|trace| {
        if let Some(trace) = trace {
            update(trace);
        }
    });
}

/// Scale a finite search limit when the enlarged diagnostic arm is requested.
pub(crate) fn scaled(limit: usize, factor: usize) -> usize {
    if enlarged() {
        limit * factor
    } else {
        limit
    }
}

pub(crate) fn enlarged() -> bool {
    SESSION.get().is_some_and(|s| s.enlarge)
}

pub(crate) fn set_contigs(reference: &CanonicalReference) {
    if let Some(session) = SESSION.get() {
        session
            .contigs
            .get_or_init(|| reference.contigs().iter().map(|c| c.name.clone()).collect());
    }
}

pub(crate) fn contig_name(id: u64) -> &'static str {
    SESSION
        .get()
        .and_then(|s| s.contigs.get())
        .and_then(|names| names.get(id as usize))
        .map_or("", String::as_str)
}

// ---- Trace of one fragment ------------------------------------------------

#[derive(Default, Serialize)]
struct FragmentTrace {
    ordinal: u64,
    name: String,
    mapping: Box<MappingTrace>,
    report: Option<ReportTrace>,
    quantification: QuantificationTrace,
}

#[derive(Default, Serialize)]
struct MappingTrace {
    primary_words: WordCounts,
    rescue_words: WordCounts,
    /// Hits of repeated words left out by per-word thinning, without a limit flag.
    thinned_hits: u64,
    seed_limit_reached: bool,
    rescue: RescueTrace,
    /// A raw overlap was questioned and the separated mates were searched too.
    separated_fallback: bool,
    anchors: Vec<AnchorTrace>,
    placement: Option<PlacementTrace>,
    masked_atoms: MaskCounts,
}

#[derive(Default, Clone, Copy, Serialize)]
struct WordCounts {
    words: u64,
    occurrences: u64,
    /// Located by no one: available after the flank search but not examined.
    true_truncation_occurrences: u64,
    /// Outside the matching right-flank range, so known to extend worse.
    flank_rejected_occurrences: u64,
    /// Examined, then displaced by a longer flank match.
    maximal_flank_dropped_hits: u64,
    /// The part of the dropped hits that missed even the minimum flank.
    below_minimum_flank_hits: u64,
}

impl WordCounts {
    fn add(&mut self, other: &Self) {
        self.words += other.words;
        self.occurrences += other.occurrences;
        self.true_truncation_occurrences += other.true_truncation_occurrences;
        self.flank_rejected_occurrences += other.flank_rejected_occurrences;
        self.maximal_flank_dropped_hits += other.maximal_flank_dropped_hits;
        self.below_minimum_flank_hits += other.below_minimum_flank_hits;
    }
}

/// Fate of the examined occurrences of one posting list.
#[derive(Default)]
pub(crate) struct WordTally {
    dropped: u64,
    below_minimum: u64,
}

impl WordTally {
    pub(crate) fn dropped(&mut self, flank: usize, minimum: usize) {
        self.dropped += 1;
        self.below_minimum += u64::from(flank < minimum);
    }

    pub(crate) fn displaced(&mut self, hits: usize) {
        self.dropped += hits as u64;
    }

    pub(crate) fn finish(
        self,
        neighbourhood: bool,
        occurrences: usize,
        available: usize,
        examined: usize,
    ) {
        mapping(|trace| {
            let words = if neighbourhood {
                &mut trace.rescue_words
            } else {
                &mut trace.primary_words
            };
            words.add(&WordCounts {
                words: 1,
                occurrences: occurrences as u64,
                true_truncation_occurrences: (available - examined) as u64,
                flank_rejected_occurrences: (occurrences - available) as u64,
                maximal_flank_dropped_hits: self.dropped,
                below_minimum_flank_hits: self.below_minimum,
            });
        });
    }
}

pub(crate) fn thinned(hits: usize) {
    mapping(|trace| trace.thinned_hits += hits as u64);
}

pub(crate) fn seed_limit_reached() {
    mapping(|trace| trace.seed_limit_reached = true);
}

#[derive(Default, Clone, Copy, Serialize)]
pub(crate) struct RescueTrace {
    pub(crate) eligible_primary_anchors: u64,
    pub(crate) ran: bool,
    pub(crate) truncated: bool,
    pub(crate) anchors_added: u64,
}

pub(crate) fn rescue(value: RescueTrace) {
    mapping(|trace| {
        let rescue = &mut trace.rescue;
        rescue.eligible_primary_anchors += value.eligible_primary_anchors;
        rescue.ran |= value.ran;
        rescue.truncated |= value.truncated;
        rescue.anchors_added += value.anchors_added;
    });
}

#[derive(Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub(crate) enum AnchorOrigin {
    Primary,
    Rescue,
    Injected,
}

#[derive(Serialize)]
pub(crate) struct AnchorTrace {
    pub(crate) origin: AnchorOrigin,
    pub(crate) contig: &'static str,
    pub(crate) support_reference_start: u64,
    pub(crate) support_reference_end: u64,
    pub(crate) physical_start: usize,
    pub(crate) physical_end: usize,
    pub(crate) mate: u8,
    pub(crate) orientation: char,
    pub(crate) comparison: &'static str,
    pub(crate) subsampled: bool,
}

/// Anchors arrive in retained order: primary, then rescue, then injected.
pub(crate) fn anchors(mut anchors: Vec<AnchorTrace>, injected: usize) {
    mapping(|trace| {
        let found = anchors.len() - injected;
        // Rescue counts add up over the searches of a fragment.
        let known = trace
            .anchors
            .iter()
            .filter(|a| a.origin == AnchorOrigin::Rescue);
        let primary = found - (trace.rescue.anchors_added as usize - known.count());
        for (i, anchor) in anchors.iter_mut().enumerate() {
            anchor.origin = if i < primary {
                AnchorOrigin::Primary
            } else if i < found {
                AnchorOrigin::Rescue
            } else {
                AnchorOrigin::Injected
            };
        }
        trace.anchors.extend(anchors);
    });
}

pub(crate) fn strand(orientation: GenomicOrientation) -> char {
    match orientation {
        GenomicOrientation::Forward => '+',
        GenomicOrientation::Reverse => '-',
    }
}

pub(crate) fn comparison_name(comparison: ComparisonPolicy) -> &'static str {
    match comparison {
        ComparisonPolicy::Dna => "DNA",
        ComparisonPolicy::Meth(MethConversion::C2T) => "C2T",
        ComparisonPolicy::Meth(MethConversion::G2A) => "G2A",
    }
}

#[derive(Default, Serialize)]
pub(crate) struct PlacementTrace {
    pub(crate) domains: usize,
    pub(crate) overlap_domains: usize,
    pub(crate) scheduled_relations: usize,
    pub(crate) selected_relation: Option<String>,
    pub(crate) witnesses: Vec<WitnessTrace>,
    /// Per selected source, in fragment order.
    pub(crate) components: Vec<ComponentTrace>,
}

#[derive(Serialize)]
pub(crate) struct WitnessTrace {
    pub(crate) score: i64,
    pub(crate) relation: String,
    pub(crate) components: Vec<SpanTrace>,
}

#[derive(Serialize)]
pub(crate) struct SpanTrace {
    contig: &'static str,
    start: u64,
    end: u64,
    orientation: char,
    comparison: &'static str,
}

impl SpanTrace {
    pub(crate) fn new(
        span: crate::mapper::placement::CanonicalSpan,
        comparison: ComparisonPolicy,
    ) -> Self {
        Self {
            contig: contig_name(span.contig),
            start: span.start,
            end: span.end,
            orientation: strand(span.orientation),
            comparison: comparison_name(comparison),
        }
    }
}

#[derive(Serialize)]
pub(crate) struct ComponentTrace {
    pub(crate) unresolved_competitor: bool,
    pub(crate) periodic_competitor: bool,
}

/// Search sizes of one physical interpretation. A fragment searched again
/// with its mates separated adds them up.
pub(crate) fn searched([domains, overlap_domains, scheduled_relations]: [usize; 3]) {
    mapping(|trace| {
        let placement = trace.placement.get_or_insert_default();
        placement.domains += domains;
        placement.overlap_domains += overlap_domains;
        placement.scheduled_relations += scheduled_relations;
    });
}

/// The witnesses that all searches of the fragment left.
pub(crate) fn placement(value: PlacementTrace) {
    mapping(|trace| {
        let placement = trace.placement.get_or_insert_default();
        placement.selected_relation = value.selected_relation;
        placement.witnesses = value.witnesses;
    });
}

pub(crate) fn separated_fallback() {
    mapping(|trace| trace.separated_fallback = true);
}

pub(crate) fn components(value: Vec<ComponentTrace>) {
    mapping(|trace| {
        if let Some(placement) = &mut trace.placement {
            placement.components = value;
        }
    });
}

#[derive(Default, Clone, Copy, Serialize)]
struct MaskCounts {
    unconverted_edge: u64,
    microhomology_shift: u64,
    uncertain_extension: u64,
    unanchored_tail: u64,
    state_dependent_cpg: u64,
}

#[derive(Clone, Copy)]
pub(crate) enum Mask {
    UnconvertedEdge,
    MicrohomologyShift,
    UncertainExtension,
    UnanchoredTail,
    StateDependentCpg,
}

/// Count an atom for the first pass that withdraws its coordinate.
pub(crate) fn masked(pass: Mask, common: &AllBestInvariant, atom: EvidenceAtom) {
    mapping(|trace| {
        let key = RawObservationKey {
            role: atom.first.mate(),
            raw_offset: atom.first.raw_offset() as u64,
        };
        let known = common
            .raw_reference
            .binary_search_by_key(&key, |r| r.raw)
            .is_ok_and(|i| common.raw_reference[i].reference_coordinate.is_some());
        if known {
            *match pass {
                Mask::UnconvertedEdge => &mut trace.masked_atoms.unconverted_edge,
                Mask::MicrohomologyShift => &mut trace.masked_atoms.microhomology_shift,
                Mask::UncertainExtension => &mut trace.masked_atoms.uncertain_extension,
                Mask::UnanchoredTail => &mut trace.masked_atoms.unanchored_tail,
                Mask::StateDependentCpg => &mut trace.masked_atoms.state_dependent_cpg,
            } += 1;
        }
    });
}

/// Start the trace of the next fragment on this worker.
pub(crate) fn begin_mapping() {
    if SESSION.get().is_some() {
        MAPPING.set(Some(Box::default()));
    }
}

/// Counts of a trace on this thread, for tests without a session.
#[cfg(test)]
pub(crate) struct SearchCounts {
    pub(crate) dropped: u64,
    pub(crate) below_minimum: u64,
    pub(crate) thinned: u64,
}

#[cfg(test)]
pub(crate) fn begin_test() {
    MAPPING.set(Some(Box::default()));
}

#[cfg(test)]
pub(crate) fn search_counts() -> SearchCounts {
    let mut counts = None;
    mapping(|trace| {
        counts = Some(SearchCounts {
            dropped: trace.primary_words.maximal_flank_dropped_hits,
            below_minimum: trace.primary_words.below_minimum_flank_hits,
            thinned: trace.thinned_hits,
        });
    });
    counts.expect("a trace")
}

pub(crate) fn finish_mapping(ordinal: u64) {
    if let Some(trace) = MAPPING.take() {
        fragment(ordinal, |f| f.mapping = trace);
    }
}

// ---- Reported record --------------------------------------------------------

#[derive(Serialize)]
struct ReportTrace {
    mapped: bool,
    physical_resolution: &'static str,
    fragment_length: Option<u64>,
    adapter_read_through: bool,
    overlap_adapter_conflict: bool,
    /// Raw bases of each read before its inferred technical suffix.
    template_ends: [u64; 2],
    read_lengths: [usize; 2],
    equal_best_distinct_identity: bool,
    search_limited: bool,
    anchor_budget_reached: bool,
    mapq: Option<u8>,
    mapq_evidence: Option<MapqEvidence>,
    segments: Vec<SegmentTrace>,
    transitions: Vec<&'static str>,
}

#[derive(Serialize)]
struct SegmentTrace {
    contig: &'static str,
    start: u64,
    end: u64,
    orientation: char,
    comparison: &'static str,
    mapq: Option<u8>,
    evidence: Option<MapqEvidence>,
}

fn chemistry_name(chemistry: ChemistryComparison) -> &'static str {
    match chemistry {
        ChemistryComparison::Dna => "DNA",
        ChemistryComparison::C2T => "C2T",
        ChemistryComparison::G2A => "G2A",
    }
}

pub(crate) fn record(record: &FragmentRecord) {
    if SESSION.get().is_none() {
        return;
    }
    let physical = &record.physical;
    let representative = record.representative.as_ref();
    let report = ReportTrace {
        mapped: record.state == MappingState::Mapped,
        physical_resolution: match physical.resolution {
            PhysicalResolution::Unresolved => "unresolved",
            PhysicalResolution::SingleEnd => "single_end",
            PhysicalResolution::DirectOverlap => "direct_overlap",
            PhysicalResolution::AdapterSupported => "adapter_supported",
            PhysicalResolution::ReferenceSupported => "reference_supported",
        },
        fragment_length: physical.fragment_length,
        adapter_read_through: physical.adapter_read_through,
        overlap_adapter_conflict: physical.overlap_adapter_conflict,
        template_ends: crate::input::ReadRole::ALL.map(|role| record.raw_template_end(role)),
        read_lengths: [
            record.r1.sequence.len(),
            record.r2.as_ref().map_or(0, |r| r.sequence.len()),
        ],
        equal_best_distinct_identity: record.equal_best_distinct_identity,
        search_limited: record.search.limited(),
        anchor_budget_reached: record.search.anchor_budget_reached,
        mapq: record.projected_mapq(None),
        mapq_evidence: record.mapq_evidence,
        segments: representative.map_or_else(Vec::new, |r| {
            r.segments
                .iter()
                .enumerate()
                .map(|(i, s)| {
                    let component = record.component_confidence.get(i);
                    SegmentTrace {
                        contig: contig_name(s.contig_id),
                        start: s.reference_range.start,
                        end: s.reference_range.end,
                        orientation: strand(s.orientation),
                        comparison: component
                            .map_or("", |c| chemistry_name(c.assignment.chemistry)),
                        mapq: record.projected_mapq(Some(i)),
                        evidence: component.map(|c| c.evidence.placement),
                    }
                })
                .collect()
        }),
        transitions: representative.map_or_else(Vec::new, |r| {
            r.transitions
                .iter()
                .map(|t| match t {
                    SegmentTransitionKind::ObservedSplit => "observed_split",
                    SegmentTransitionKind::UnobservedTransition => "unobserved_transition",
                })
                .collect()
        }),
    };
    fragment(record.global_ordinal, |f| {
        f.ordinal = record.global_ordinal;
        f.name = String::from_utf8_lossy(&record.qname).into_owned();
        f.report = Some(report);
    });
}

// ---- Quantification -----------------------------------------------------------

#[derive(Default, Serialize)]
struct QuantificationTrace {
    /// `complete` and `partial` evidence was prepared; `unavailable` was not.
    route: Option<&'static str>,
    acceptance: AcceptanceTally,
    group: Option<u64>,
    /// Ordinal of the representative of a fragment marked as a duplicate.
    duplicate_of: Option<u64>,
    /// Why a partial fragment did not reach the site reducer on its own.
    partial_outcome: Option<&'static str>,
}

/// Raw observations by the rule that admits their correspondence.
#[derive(Default, Clone, Copy, Serialize)]
pub(crate) struct AcceptanceTally {
    mapq_ge_20: u64,
    shared_range_exception: u64,
    tied_single_source_exception: u64,
    rejected: u64,
    /// Withdrawn by the finalizer or never aligned, whatever the confidence.
    without_coordinate: u64,
}

impl AcceptanceTally {
    pub(crate) fn add(&mut self, record: &FragmentRecord, invariant: &RawReferenceInvariant) {
        *if invariant.reference_coordinate.is_none() {
            &mut self.without_coordinate
        } else {
            match record.correspondence_acceptance(invariant) {
                Some(CorrespondenceAcceptance::Mapq) => &mut self.mapq_ge_20,
                Some(CorrespondenceAcceptance::SharedRange) => &mut self.shared_range_exception,
                Some(CorrespondenceAcceptance::TiedSingleSource) => {
                    &mut self.tied_single_source_exception
                }
                None => &mut self.rejected,
            }
        } += 1;
    }

    pub(crate) fn finish(self, ordinal: u64, partial: bool) {
        fragment(ordinal, |f| {
            f.quantification.route = Some(if partial { "partial" } else { "complete" });
            f.quantification.acceptance = self;
        });
    }
}

pub(crate) fn quantification_unavailable(ordinal: u64) {
    fragment(ordinal, |f| {
        f.quantification.route = Some("unavailable");
    });
}

pub(crate) fn grouped(group: u64, ordinal: u64, duplicate: bool) {
    if let Some(mut all) = collected() {
        if !duplicate {
            all.representatives.insert(group, ordinal);
        }
        let quantification = &mut all.fragments.entry(ordinal).or_default().quantification;
        quantification.group = Some(group);
    }
}

/// A partial copy joined another partial copy, or shares an end with a
/// complete molecule and is withheld.
pub(crate) fn partial_joined(ordinal: u64, blocked: bool) {
    fragment(ordinal, |f| {
        f.quantification.partial_outcome = Some(if blocked {
            "blocked_by_complete"
        } else {
            "merged_with_partial"
        });
    });
}

#[derive(Default, Clone, Copy, Serialize)]
struct SiteSuppression {
    collapsed_partial_rows: u64,
    conflicting_partial_sites: u64,
    blocked_opposite_rows: u64,
}

pub(crate) fn partial_rows_collapsed() {
    if let Some(mut all) = collected() {
        all.sites.collapsed_partial_rows += 1;
    }
}

pub(crate) fn partial_site_conflict() {
    if let Some(mut all) = collected() {
        all.sites.conflicting_partial_sites += 1;
    }
}

pub(crate) fn opposite_row_blocked() {
    if let Some(mut all) = collected() {
        all.sites.blocked_opposite_rows += 1;
    }
}

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize)]
#[serde(rename_all = "snake_case")]
pub(crate) enum Attribution {
    #[default]
    Complete,
    PartialDirect,
    PartialOpposite,
    /// Partial rows from several fragments were reduced to this one call, so
    /// it does not identify a single molecule.
    Unattributable,
}

impl Attribution {
    fn name(self) -> &'static str {
        match self {
            Self::Complete => "complete",
            Self::PartialDirect => "partial_direct",
            Self::PartialOpposite => "partial_opposite",
            Self::Unattributable => "unattributable",
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Call {
    group: u64,
    contig: u64,
    position: u64,
    forward: bool,
    methylated: bool,
    attribution: Attribution,
}

/// One reduced CpG call. `None` is evidence below the calling threshold.
pub(crate) fn cpg_call(
    group: u64,
    contig: u64,
    position: u64,
    orientation: GenomicOrientation,
    methylated: Option<bool>,
    attribution: Attribution,
) {
    if let Some(mut all) = collected() {
        match methylated {
            Some(methylated) => all.calls.push(Call {
                group,
                contig,
                position,
                forward: orientation == GenomicOrientation::Forward,
                methylated,
                attribution,
            }),
            None => all.no_calls += 1,
        }
    }
}

// ---- True loci ------------------------------------------------------------------

/// An ungapped piece of the true alignment, in fragment (R1) coordinates.
#[derive(Debug, Clone, PartialEq, Eq)]
struct TruthBlock {
    first: usize,
    length: usize,
    contig: String,
    start: u64,
    forward: bool,
    comparison: &'static str,
}

/// Parse `contig:start-end:strand:chemistry:CIGAR` segments joined by `;`,
/// with `ins:N` for bases without a genomic source. The CIGAR ascends the
/// reference; segments follow R1.
fn parse_segments(text: &str) -> Option<Vec<TruthBlock>> {
    let mut blocks = Vec::new();
    let mut query = 0_usize;
    for segment in text.split(';') {
        if let Some(length) = segment.strip_prefix("ins:") {
            query += length.parse::<usize>().ok()?;
            continue;
        }
        let mut fields = segment.rsplitn(5, ':');
        let cigar = fields.next()?;
        let comparison = match fields.next()? {
            "C2T" => "C2T",
            "G2A" => "G2A",
            "DNA" => "DNA",
            _ => return None,
        };
        let forward = fields.next()? == "+";
        let (start, _) = fields.next()?.split_once('-')?;
        let contig = fields.next()?;
        let mut reference = start.parse::<u64>().ok()?;
        let mut length = 0_u64;
        let mut pieces = Vec::new();
        for op in cigar.bytes() {
            match op {
                b'0'..=b'9' => {
                    length = length * 10 + u64::from(op - b'0');
                    continue;
                }
                b'=' | b'X' => {
                    pieces.push((length as usize, Some(reference)));
                    reference += length;
                }
                b'I' => pieces.push((length as usize, None)),
                b'D' => reference += length,
                _ => return None,
            }
            length = 0;
        }
        if !forward {
            pieces.reverse();
        }
        for (length, reference) in pieces {
            if let Some(start) = reference {
                blocks.push(TruthBlock {
                    first: query,
                    length,
                    contig: contig.to_owned(),
                    start,
                    forward,
                    comparison,
                });
            }
            query += length;
        }
    }
    Some(blocks)
}

struct Truth {
    length: usize,
    blocks: Vec<TruthBlock>,
}

fn load_truth(path: &Path) -> Result<HashMap<Vec<u8>, Truth>, String> {
    let file = File::open(path).map_err(|e| format!("open {}: {e}", path.display()))?;
    let mut lines = BufReader::new(MultiGzDecoder::new(file)).lines();
    let mut next = || {
        lines
            .next()
            .transpose()
            .map_err(|e| format!("read {}: {e}", path.display()))
    };
    let header = next()?.ok_or("empty truth table")?;
    let column = |name: &str| {
        header
            .split('\t')
            .position(|c| c == name)
            .ok_or(format!("truth table lacks the column {name}"))
    };
    let (name, segments) = (column("read_name")?, column("segments")?);
    let length = column("true_fragment_len")?;
    let mut truth = HashMap::new();
    while let Some(line) = next()? {
        let fields: Vec<_> = line.split('\t').collect();
        let row = fields
            .get(length)
            .and_then(|n| {
                Some(Truth {
                    length: n.parse().ok()?,
                    blocks: parse_segments(fields.get(segments)?)?,
                })
            })
            .ok_or_else(|| format!("invalid truth row: {line}"))?;
        truth.insert(fields[name].as_bytes().to_vec(), row);
    }
    Ok(truth)
}

/// True coordinates of one fragment by position from the 5′ end of R1.
pub(crate) struct TrueFragment {
    pub(crate) length: usize,
    blocks: Vec<(u64, &'static TruthBlock)>,
}

impl TrueFragment {
    pub(crate) fn find(name: &[u8]) -> Option<Self> {
        let session = SESSION.get()?;
        let truth = session.truth.get(name)?;
        let contigs = session.contigs.get()?;
        let blocks = truth.blocks.iter().map(|b| {
            let contig = contigs.iter().position(|n| *n == b.contig)?;
            Some((contig as u64, b))
        });
        Some(Self {
            length: truth.length,
            blocks: blocks.collect::<Option<_>>()?,
        })
    }

    /// The contig and position, if this route could observe the base there.
    pub(crate) fn locate(
        &self,
        query: usize,
        orientation: GenomicOrientation,
        comparison: ComparisonPolicy,
    ) -> Option<(u64, u64)> {
        let &(contig, block) = self
            .blocks
            .iter()
            .find(|(_, b)| (b.first..b.first + b.length).contains(&query))?;
        if block.forward != (orientation == GenomicOrientation::Forward)
            || block.comparison != comparison_name(comparison)
        {
            return None;
        }
        let offset = (query - block.first) as u64;
        let position = if block.forward {
            block.start + offset
        } else {
            block.start + block.length as u64 - 1 - offset
        };
        Some((contig, position))
    }
}

// ---- Running and writing ----------------------------------------------------------

/// Run `citlali` with these arguments through the production command, then add
/// the diagnostic files to its output directory. One session per process.
pub fn run(arguments: &[String], output: &Path, options: &Options) -> Result<(), String> {
    let truth = options
        .inject_truth
        .as_deref()
        .map(load_truth)
        .transpose()?
        .unwrap_or_default();
    SESSION
        .set(Session {
            enlarge: options.enlarge_budget,
            truth,
            ..Session::default()
        })
        .map_err(|_| "a process can hold one diagnostic session")?;
    crate::cli::run_arguments(arguments)?;
    write(output, options)
}

fn gzip(path: &Path) -> Result<BufWriter<GzEncoder<File>>, String> {
    let file = File::create(path).map_err(|e| format!("create {}: {e}", path.display()))?;
    Ok(BufWriter::new(GzEncoder::new(file, Compression::default())))
}

fn close(writer: BufWriter<GzEncoder<File>>) -> std::io::Result<()> {
    writer
        .into_inner()
        .map_err(std::io::IntoInnerError::into_error)?
        .finish()?;
    Ok(())
}

type SiteTotals = BTreeMap<(String, u64), [u64; 2]>;

fn read_coverage(path: &Path) -> Result<SiteTotals, String> {
    let invalid = || format!("unexpected row in {}", path.display());
    let file = File::open(path).map_err(|e| format!("open {}: {e}", path.display()))?;
    let mut totals = SiteTotals::new();
    for line in BufReader::new(MultiGzDecoder::new(file)).lines() {
        let line = line.map_err(|e| format!("read {}: {e}", path.display()))?;
        let fields: Vec<_> = line.split('\t').collect();
        let [contig, start, _, _, m, u] = fields[..] else {
            return Err(invalid());
        };
        let number = |s: &str| s.parse::<u64>().map_err(|_| invalid());
        totals.insert(
            (contig.to_owned(), number(start)? - 1),
            [number(m)?, number(u)?],
        );
    }
    Ok(totals)
}

fn coverage_parity(path: &Path, calls: &SiteTotals) -> Result<Value, String> {
    if !path.exists() {
        return Ok(Value::Null);
    }
    let coverage = read_coverage(path)?;
    let sum = |t: &SiteTotals| {
        t.values()
            .fold([0, 0], |a, b| [a[0] + b[0], a[1] + b[1]])
            .to_vec()
    };
    let mismatched = calls
        .keys()
        .chain(coverage.keys())
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .filter(|key| calls.get(*key) != coverage.get(*key))
        .count();
    Ok(json!({
        "identical": mismatched == 0,
        "sites": coverage.len(),
        "mismatched_sites": mismatched,
        "molecule_calls_mu": sum(calls),
        "coverage_mu": sum(&coverage),
    }))
}

fn write(output: &Path, options: &Options) -> Result<(), String> {
    let io = |e: std::io::Error| format!("write diagnostics in {}: {e}", output.display());
    let mut all = collected().expect("open session");
    let Collected {
        fragments,
        representatives,
        calls,
        no_calls,
        sites,
    } = &mut *all;
    let owner = |group: u64| representatives.get(&group).copied().unwrap_or(group);
    for (ordinal, f) in fragments.iter_mut() {
        f.quantification.duplicate_of = f
            .quantification
            .group
            .map(owner)
            .filter(|representative| representative != ordinal);
    }

    let mut trace = gzip(&output.join("stage_trace.jsonl.gz"))?;
    for f in fragments.values() {
        serde_json::to_writer(&mut trace, f).map_err(|e| e.to_string())?;
        trace.write_all(b"\n").map_err(io)?;
    }
    close(trace).map_err(io)?;

    calls.sort_unstable_by_key(|c| (owner(c.group), *c));
    let mut table = gzip(&output.join("molecule_cpg_calls.tsv.gz"))?;
    writeln!(
        table,
        "read_name\tglobal_ordinal\tgroup_ordinal\tcontig\tpos_0based\tstrand\tstate\tattribution_kind"
    )
    .map_err(io)?;
    let mut totals = SiteTotals::new();
    let mut attribution = BTreeMap::<&str, [u64; 2]>::new();
    for c in calls.iter() {
        let ordinal = owner(c.group);
        let contig = contig_name(c.contig);
        writeln!(
            table,
            "{}\t{ordinal}\t{}\t{contig}\t{}\t{}\t{}\t{}",
            fragments[&ordinal].name,
            c.group,
            c.position,
            if c.forward { '+' } else { '-' },
            if c.methylated { 'M' } else { 'U' },
            c.attribution.name(),
        )
        .map_err(io)?;
        let state = usize::from(!c.methylated);
        totals.entry((contig.to_owned(), c.position)).or_default()[state] += 1;
        attribution.entry(c.attribution.name()).or_default()[state] += 1;
    }
    close(table).map_err(io)?;

    let parity = coverage_parity(&output.join("methylation.cov.gz"), &totals)?;
    let mut summary = summarize(fragments.values());
    summary["options"] = json!({
        "enlarge_budget": options.enlarge_budget,
        "inject_truth": options.inject_truth.is_some(),
    });
    summary["cpg_calls"] = json!({
        "calls": calls.len(),
        "no_calls": no_calls,
        "by_attribution_mu": attribution,
        "partial_site_reduction": sites,
    });
    summary["cov_gz_parity"] = parity.clone();
    let text = serde_json::to_string_pretty(&summary).map_err(|e| e.to_string())?;
    std::fs::write(output.join("summary.json"), text + "\n").map_err(io)?;
    if parity["identical"] == false {
        return Err(format!(
            "molecule calls do not add up to methylation.cov.gz: {parity}"
        ));
    }
    Ok(())
}

/// Counters over all fragments. Each group names its own denominator.
fn summarize<'a>(fragments: impl Iterator<Item = &'a FragmentTrace>) -> Value {
    let mut counts = BTreeMap::<&str, u64>::new();
    let mut resolutions = BTreeMap::<&str, u64>::new();
    let mut routes = BTreeMap::<&str, u64>::new();
    let mut words = [WordCounts::default(); 2];
    let mut masks = MaskCounts::default();
    let mut acceptance = AcceptanceTally::default();
    for f in fragments {
        let m = &f.mapping;
        words[0].add(&m.primary_words);
        words[1].add(&m.rescue_words);
        let truncated = m.primary_words.true_truncation_occurrences
            + m.rescue_words.true_truncation_occurrences
            > 0;
        let rejected = m.primary_words.flank_rejected_occurrences
            + m.rescue_words.flank_rejected_occurrences
            > 0;
        let dropped = m.primary_words.maximal_flank_dropped_hits
            + m.rescue_words.maximal_flank_dropped_hits
            > 0;
        let report = f.report.as_ref();
        let limited = report.is_some_and(|r| r.search_limited);
        for (name, yes) in [
            ("fragments", true),
            ("mapped", report.is_some_and(|r| r.mapped)),
            (
                "tied",
                report.is_some_and(|r| r.equal_best_distinct_identity),
            ),
            (
                "overlap_adapter_conflict",
                report.is_some_and(|r| r.overlap_adapter_conflict),
            ),
            ("search_limited", limited),
            ("limited_with_true_truncation", limited && truncated),
            (
                "limited_only_by_flank_rejection",
                limited
                    && rejected
                    && !truncated
                    && report.is_some_and(|r| !r.anchor_budget_reached),
            ),
            (
                "limited_by_anchor_budget",
                report.is_some_and(|r| r.anchor_budget_reached),
            ),
            ("unflagged_maximal_flank_drop", !limited && dropped),
            ("seed_limit_reached", m.seed_limit_reached),
            ("rescue_eligible", m.rescue.eligible_primary_anchors > 0),
            ("rescue_ran", m.rescue.ran),
            ("rescue_truncated", m.rescue.truncated),
            ("rescue_added_anchors", m.rescue.anchors_added > 0),
            (
                "injected_anchors",
                m.anchors.iter().any(|a| a.origin == AnchorOrigin::Injected),
            ),
        ] {
            *counts.entry(name).or_default() += u64::from(yes);
        }
        if let Some(report) = report {
            *resolutions.entry(report.physical_resolution).or_default() += 1;
        }
        *routes
            .entry(f.quantification.route.unwrap_or("none"))
            .or_default() += 1;
        masks.unconverted_edge += m.masked_atoms.unconverted_edge;
        masks.microhomology_shift += m.masked_atoms.microhomology_shift;
        masks.uncertain_extension += m.masked_atoms.uncertain_extension;
        masks.unanchored_tail += m.masked_atoms.unanchored_tail;
        masks.state_dependent_cpg += m.masked_atoms.state_dependent_cpg;
        let a = &f.quantification.acceptance;
        acceptance.mapq_ge_20 += a.mapq_ge_20;
        acceptance.shared_range_exception += a.shared_range_exception;
        acceptance.tied_single_source_exception += a.tied_single_source_exception;
        acceptance.rejected += a.rejected;
        acceptance.without_coordinate += a.without_coordinate;
    }
    json!({
        "fragment_counts": counts,
        "physical_resolution_fragments": resolutions,
        "primary_word_totals": words[0],
        "rescue_word_totals": words[1],
        "masked_atoms": masks,
        "quantification_route_fragments": routes,
        "acceptance_raw_observations": acceptance,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn segments_follow_the_fragment_and_cigars_follow_the_reference() {
        let block = |first, length, start, forward, comparison| TruthBlock {
            first,
            length,
            contig: "c:1".to_owned(),
            start,
            forward,
            comparison,
        };
        assert_eq!(
            parse_segments("c:1:10-20:+:C2T:4=2D3=1X2I;ins:3;c:1:50-60:-:G2A:6=1I4=").unwrap(),
            [
                block(0, 4, 10, true, "C2T"),
                block(4, 3, 16, true, "C2T"),
                block(7, 1, 19, true, "C2T"),
                block(13, 4, 56, false, "G2A"),
                block(18, 6, 50, false, "G2A"),
            ]
        );
        assert!(parse_segments("c:1-2:+:C2T:1Z").is_none());
    }
}
