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
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::{Mutex, MutexGuard, OnceLock};

use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use serde::Serialize;
use serde_json::{json, Value};

use crate::fragment_record::{
    AlignedInterval, AlignedSource, BaseAcceptance, CapturedFragmentRecord, ChemistryComparison,
    FragmentRecord, GenomicOrientation, MappingState, PhysicalResolution,
};
use crate::input::ReadRole;
use crate::mapper::align::{ComparisonPolicy, MethConversion};
use crate::mapper::mapq::MapqEvidence;
use crate::mapper::model::SegmentTransitionKind;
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
    truth_path: Option<PathBuf>,
    reference: OnceLock<TraceReference>,
    collected: Mutex<Collected>,
}

#[derive(Default)]
struct Collected {
    fragments: BTreeMap<u64, FragmentTrace>,
    /// Group ordinal to the global ordinal of the fragment that represents it.
    representatives: HashMap<u64, u64>,
    calls: Vec<Call>,
    no_calls: u64,
}

static SESSION: OnceLock<Session> = OnceLock::new();

thread_local! {
    static MAPPING: RefCell<Option<MappingTrace>> = const { RefCell::new(None) };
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

#[cfg(test)]
thread_local! {
    pub(crate) static TEST_ENLARGE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

pub(crate) fn active() -> bool {
    #[cfg(test)]
    if TEST_ENLARGE.get() {
        return true;
    }
    SESSION.get().is_some()
}

pub(crate) fn enlarged() -> bool {
    #[cfg(test)]
    if TEST_ENLARGE.get() {
        return true;
    }
    SESSION.get().is_some_and(|s| s.enlarge)
}

struct TraceReference {
    names: Vec<String>,
    truth: HashMap<Vec<u8>, TrueFragment>,
}

pub(crate) fn set_contigs(reference: &CanonicalReference) -> Result<(), String> {
    let Some(session) = SESSION.get() else {
        return Ok(());
    };
    let names: Vec<_> = reference.contigs().iter().map(|c| c.name.clone()).collect();
    let truth = match session.truth_path.as_deref() {
        Some(path) => load_truth(path, &names)?,
        None => HashMap::new(),
    };
    session
        .reference
        .set(TraceReference { names, truth })
        .map_err(|_| "a diagnostic session must use one reference".to_owned())
}

pub(crate) fn contig_name(id: u64) -> &'static str {
    SESSION
        .get()
        .and_then(|s| s.reference.get())
        .and_then(|r| r.names.get(id as usize))
        .map_or("", String::as_str)
}

// ---- Trace of one fragment ------------------------------------------------

#[derive(Default, Serialize)]
struct FragmentTrace {
    ordinal: u64,
    name: String,
    mapping: MappingTrace,
    report: Option<ReportTrace>,
    quantification: QuantificationTrace,
}

#[derive(Default, Serialize)]
struct MappingTrace {
    primary_words: WordCounts,
    seed_limit_reached: bool,
    anchor_budget_reached: bool,
    anchors: Vec<AnchorTrace>,
    placement: Option<PlacementTrace>,
    masked_atoms: MaskCounts,
}

#[derive(Default, Clone, Copy, Serialize)]
struct WordCounts {
    words: u64,
    occurrences: u64,
    /// Distinct (seed, position) nominations before grouping by projection.
    nominated: u64,
    /// Index coordinate reads, including repeated reads and unsuccessful probes.
    probes: u64,
}

impl WordCounts {
    fn add(&mut self, other: &Self) {
        self.words += other.words;
        self.occurrences += other.occurrences;
        self.nominated += other.nominated;
        self.probes += other.probes;
    }
}

/// Joint discovery can skip whole ranges without inspecting every row.
pub(crate) fn words([words, occurrences, nominated, probes]: [usize; 4], limited: bool) {
    mapping(|trace| {
        trace.primary_words.add(&WordCounts {
            words: words as u64,
            occurrences: occurrences as u64,
            nominated: nominated as u64,
            probes: probes as u64,
        });
        trace.seed_limit_reached |= limited;
    });
}

pub(crate) fn anchor_budget_reached() {
    mapping(|trace| trace.anchor_budget_reached = true);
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
    pub(crate) reads: [Option<Range<u64>>; 2],
    pub(crate) orientation: char,
    pub(crate) comparison: &'static str,
}

pub(crate) fn anchors(anchors: Vec<AnchorTrace>) {
    // Pipeline::solve reports nominations once, before assembly adds rescues.
    mapping(|trace| {
        debug_assert!(trace.anchors.is_empty());
        trace.anchors = anchors;
    });
}

/// Only a new placement beside a mapped mate counts as mate rescue.
/// An intersection of repeated syncmers remains a sampled primary anchor.
pub(crate) fn rescued(source: &AlignedSource, role: ReadRole) {
    mapping(|trace| {
        let mut ranges = source.read_ranges(role).map(|(_, r)| r);
        let Some(first) = ranges.next() else {
            return;
        };
        let span = ranges.fold(first, |a, b| a.start.min(b.start)..a.end.max(b.end));
        trace.anchors.push(AnchorTrace {
            origin: AnchorOrigin::Rescue,
            contig: contig_name(source.contig_id),
            support_reference_start: source.intervals[0].reference_start,
            support_reference_end: source.intervals.last().unwrap().reference_end(),
            reads: ReadRole::ALL.map(|r| (r == role).then(|| span.clone())),
            orientation: strand(source.orientation),
            comparison: chemistry_name(source.chemistry),
        });
    });
}

pub(crate) fn state_dependent_mask(count: impl FnOnce() -> u64) {
    mapping(|trace| trace.masked_atoms.state_dependent += count());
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
    /// Raw cycles covered by this ungapped run, in R1 and R2 order.
    reads: [Option<Range<u64>>; 2],
}

impl SpanTrace {
    pub(crate) fn new(source: &AlignedSource, run: &AlignedInterval) -> Self {
        Self {
            contig: contig_name(source.contig_id),
            start: run.reference_start,
            end: run.reference_end(),
            orientation: strand(source.orientation),
            comparison: chemistry_name(source.chemistry),
            reads: ReadRole::ALL.map(|r| run.read_range(r, source.orientation.reverses(r))),
        }
    }
}

/// Number of retained projections, those on a shared span, and the
/// physical interpretations considered for this fragment.
pub(crate) fn searched([domains, overlap_domains, scheduled_relations]: [usize; 3]) {
    mapping(|trace| {
        let placement = trace.placement.get_or_insert_default();
        placement.domains += domains;
        placement.overlap_domains += overlap_domains;
        placement.scheduled_relations += scheduled_relations;
    });
}

/// Selected placement and the competing placements used to compute MAPQ.
pub(crate) fn placement(build: impl FnOnce() -> PlacementTrace) {
    mapping(|trace| {
        let value = build();
        let placement = trace.placement.get_or_insert_default();
        placement.selected_relation = value.selected_relation;
        placement.witnesses = value.witnesses;
    });
}

#[derive(Default, Clone, Copy, Serialize)]
struct MaskCounts {
    state_dependent: u64,
}

pub(crate) struct MappingGuard(u64);

/// Always drain this worker's trace, including on a mapping error.
pub(crate) fn begin_mapping(ordinal: u64) -> MappingGuard {
    if active() {
        MAPPING.set(Some(MappingTrace::default()));
    }
    MappingGuard(ordinal)
}

impl Drop for MappingGuard {
    fn drop(&mut self) {
        if let Some(trace) = MAPPING.take() {
            fragment(self.0, |f| f.mapping = trace);
        }
    }
}

// ---- Reported record --------------------------------------------------------

#[derive(Serialize)]
struct ReportTrace {
    mapped: bool,
    physical_resolution: &'static str,
    fragment_length: Option<u64>,
    /// Raw bases of each read before its inferred technical suffix.
    template_ends: [u64; 2],
    read_lengths: [usize; 2],
    equal_best_distinct_identity: bool,
    search_limited: bool,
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
    mapq: u8,
    evidence: MapqEvidence,
}

pub(crate) fn chemistry_name(chemistry: ChemistryComparison) -> &'static str {
    match chemistry {
        ChemistryComparison::Dna => "DNA",
        ChemistryComparison::C2T => "C2T",
        ChemistryComparison::G2A => "G2A",
    }
}

/// The record with the evidence that it does not keep.
pub(crate) fn record(captured: &CapturedFragmentRecord<impl std::ops::Deref<Target = [u8]>>) {
    if SESSION.get().is_none() {
        return;
    }
    let (record, evidence) = (captured.as_record(), captured.evidence());
    let physical = &record.physical;
    let report = ReportTrace {
        mapped: record.state() == MappingState::Mapped,
        physical_resolution: match physical.resolution {
            PhysicalResolution::Unresolved => "unresolved",
            PhysicalResolution::SingleEnd => "single_end",
            PhysicalResolution::DirectOverlap => "direct_overlap",
            PhysicalResolution::AdapterSupported => "adapter_supported",
            PhysicalResolution::ReferenceSupported => "reference_supported",
        },
        fragment_length: physical.fragment_length,
        template_ends: ReadRole::ALL.map(|role| record.raw_template_end(role)),
        read_lengths: [
            record.r1.sequence.len(),
            record.r2.as_ref().map_or(0, |r| r.sequence.len()),
        ],
        equal_best_distinct_identity: record.equal_best_distinct_identity,
        search_limited: record.search_limited,
        mapq_evidence: evidence.fragment,
        segments: (record.sources.iter())
            .zip(&evidence.sources)
            .map(|(source, component)| {
                let (start, end) = source
                    .intervals
                    .iter()
                    .map(|interval| (interval.reference_start, interval.reference_end()))
                    .reduce(|(lo, hi), (start, end)| (lo.min(start), hi.max(end)))
                    .expect("a source has intervals");
                SegmentTrace {
                    contig: contig_name(source.contig_id),
                    start,
                    end,
                    orientation: strand(source.orientation),
                    comparison: chemistry_name(source.chemistry),
                    mapq: source.mapq,
                    evidence: *component,
                }
            })
            .collect(),
        transitions: (evidence.transitions.iter())
            .map(|transition| match transition {
                SegmentTransitionKind::ObservedSplit => "observed_split",
                SegmentTransitionKind::UnobservedTransition => "unobserved_transition",
            })
            .collect(),
    };
    fragment(record.ordinal, |f| {
        f.ordinal = record.ordinal;
        f.name = String::from_utf8_lossy(&record.qname).into_owned();
        f.report = Some(report);
    });
}

// ---- Quantification -----------------------------------------------------------

#[derive(Default, Serialize)]
struct QuantificationTrace {
    /// `complete` evidence was prepared; `unavailable` was not.
    route: Option<&'static str>,
    acceptance: AcceptanceTally,
    group: Option<u64>,
    /// Ordinal of the representative of a fragment marked as a duplicate.
    duplicate_of: Option<u64>,
    /// Only one mate is placed, and a pair with its end stands for it.
    represented_by_pair: bool,
}

/// Raw observations by the rule that admits their correspondence.
#[derive(Default, Clone, Copy, Serialize)]
pub(crate) struct AcceptanceTally {
    no_close_competitor: u64,
    shared_by_close_competitors: u64,
    rejected: u64,
    /// Withdrawn by the finalizer or never aligned, whatever the confidence.
    without_coordinate: u64,
}

impl AcceptanceTally {
    /// Every base of the template lacks a coordinate until `add` finds it.
    pub(crate) fn new<B: std::ops::Deref<Target = [u8]>>(record: &FragmentRecord<B>) -> Self {
        Self {
            without_coordinate: (ReadRole::ALL.into_iter())
                .map(|role| record.raw_template_end(role))
                .sum(),
            ..Self::default()
        }
    }

    /// Count the bases of one certain column.
    pub(crate) fn add(
        &mut self,
        source: &AlignedSource,
        accepted: bool,
        interval: &AlignedInterval,
    ) {
        let bases = interval.read_start.iter().flatten().count() as u64;
        self.without_coordinate -= bases;
        *match source.effective_acceptance() {
            Some(BaseAcceptance::Unrivaled) => &mut self.no_close_competitor,
            Some(BaseAcceptance::Shared(_)) if accepted => &mut self.shared_by_close_competitors,
            _ => &mut self.rejected,
        } += bases;
    }

    pub(crate) fn finish(self, ordinal: u64) {
        fragment(ordinal, |f| {
            f.quantification.route = Some("complete");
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

/// Only one mate is placed, and at least one pair has the same end.
pub(crate) fn represented_by_pair(ordinal: u64) {
    fragment(ordinal, |f| f.quantification.represented_by_pair = true);
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Call {
    group: u64,
    contig: u64,
    position: u64,
    forward: bool,
    methylated: bool,
}

/// One reduced CpG call. `None` is evidence below the calling threshold.
pub(crate) fn cpg_call(
    group: u64,
    contig: u64,
    position: u64,
    orientation: GenomicOrientation,
    methylated: Option<bool>,
) {
    if let Some(mut all) = collected() {
        match methylated {
            Some(methylated) => all.calls.push(Call {
                group,
                contig,
                position,
                forward: orientation == GenomicOrientation::Forward,
                methylated,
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
    start: u64,
    forward: bool,
    comparison: &'static str,
}

/// Parse `contig:start-end:strand:chemistry:CIGAR` segments joined by `;`,
/// with `ins:N` for bases without a genomic source. The CIGAR ascends the
/// reference; segments follow R1.
fn parse_segments(text: &str, fragment_len: usize) -> Option<Vec<(&str, TruthBlock)>> {
    let mut blocks = Vec::new();
    let mut query = 0_usize;
    for segment in text.split(';') {
        if let Some(length) = segment.strip_prefix("ins:") {
            query = query.checked_add(length.parse::<usize>().ok()?)?;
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
        let forward = match fields.next()? {
            "+" => true,
            "-" => false,
            _ => return None,
        };
        let (start, end) = fields.next()?.split_once('-')?;
        let contig = fields.next().filter(|name| !name.is_empty())?;
        if !cigar.ends_with(['=', 'X', 'I', 'D']) {
            return None;
        }
        let mut reference = start.parse::<u64>().ok()?;
        let mut length = 0_u64;
        let mut pieces = Vec::new();
        for op in cigar.bytes() {
            match op {
                b'0'..=b'9' => {
                    length = length.checked_mul(10)?.checked_add(u64::from(op - b'0'))?;
                    continue;
                }
                _ if length == 0 => return None,
                b'=' | b'X' => {
                    pieces.push((usize::try_from(length).ok()?, Some(reference)));
                    reference = reference.checked_add(length)?;
                }
                b'I' => pieces.push((usize::try_from(length).ok()?, None)),
                b'D' => reference = reference.checked_add(length)?,
                _ => return None,
            }
            length = 0;
        }
        if reference != end.parse::<u64>().ok()? {
            return None;
        }
        if !forward {
            pieces.reverse();
        }
        for (length, reference) in pieces {
            if let Some(start) = reference {
                blocks.push((
                    contig,
                    TruthBlock {
                        first: query,
                        length,
                        start,
                        forward,
                        comparison,
                    },
                ));
            }
            query = query.checked_add(length)?;
        }
    }
    (query == fragment_len).then_some(blocks)
}

fn load_truth(path: &Path, names: &[String]) -> Result<HashMap<Vec<u8>, TrueFragment>, String> {
    let ids: HashMap<_, _> = names
        .iter()
        .enumerate()
        .map(|(id, name)| (name.as_str(), id as u64))
        .collect();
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
        let invalid = || format!("invalid truth row: {line}");
        let key = fields.get(name).ok_or_else(invalid)?;
        let length = fields
            .get(length)
            .and_then(|s| s.parse().ok())
            .ok_or_else(invalid)?;
        let blocks = fields
            .get(segments)
            .and_then(|s| parse_segments(s, length))
            .ok_or_else(invalid)?;
        // A missing source disqualifies the whole fragment, including
        // otherwise usable prefixes. Resolve names once, before mapping.
        let Some(blocks) = blocks
            .into_iter()
            .map(|(name, block)| Some((block, *ids.get(name)?)))
            .collect::<Option<Vec<_>>>()
        else {
            continue;
        };
        if !blocks.is_empty()
            && truth
                .insert(key.as_bytes().to_vec(), TrueFragment { length, blocks })
                .is_some()
        {
            return Err(format!("duplicate read_name in truth table: {key}"));
        }
    }
    if truth.is_empty() {
        return Err(format!(
            "no complete fragment in {} matches the reference contig names",
            path.display()
        ));
    }
    Ok(truth)
}

/// True coordinates of one fragment by position from the 5′ end of R1.
pub(crate) struct TrueFragment {
    pub(crate) length: usize,
    blocks: Vec<(TruthBlock, u64)>,
}

impl TrueFragment {
    pub(crate) fn find(name: &[u8]) -> Option<&'static Self> {
        SESSION.get()?.reference.get()?.truth.get(name)
    }

    /// The contig and position, if this route could observe the base there.
    pub(crate) fn locate(
        &self,
        query: usize,
        orientation: GenomicOrientation,
        comparison: ComparisonPolicy,
    ) -> Option<(u64, u64)> {
        let (block, contig) = self
            .blocks
            .iter()
            .find(|(b, _)| (b.first..b.first + b.length).contains(&query))?;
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
        Some((*contig, position))
    }
}

// ---- Running and writing ----------------------------------------------------------

/// Run `citlali` with these arguments through the production command, then add
/// the diagnostic files to its output directory. One session per process.
pub fn run(arguments: &[String], output: &Path, options: &Options) -> Result<(), String> {
    SESSION
        .set(Session {
            enlarge: options.enlarge_budget,
            truth_path: options.inject_truth.clone(),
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

type SiteTotals = BTreeMap<&'static str, BTreeMap<u64, [u64; 2]>>;

/// The coverage writer emits one row per site. Consume matching calls as we
/// read, leaving just the sites that were absent from the coverage file.
fn coverage_parity(path: &Path, mut calls: SiteTotals) -> Result<Value, String> {
    let file = match File::open(path) {
        Ok(file) => file,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(Value::Null),
        Err(e) => return Err(format!("open {}: {e}", path.display())),
    };
    let invalid = || format!("unexpected row in {}", path.display());
    let mut sites = 0_usize;
    let mut mismatched = 0_usize;
    let mut coverage_mu = [0_u64; 2];
    let molecule_calls_mu = calls
        .values()
        .flat_map(|positions| positions.values())
        .fold([0, 0], |a, b| [a[0] + b[0], a[1] + b[1]]);
    for line in BufReader::new(MultiGzDecoder::new(file)).lines() {
        let line = line.map_err(|e| format!("read {}: {e}", path.display()))?;
        let mut fields = line.split('\t');
        let row: [_; 7] = std::array::from_fn(|_| fields.next());
        let [Some(contig), Some(start), Some(_), Some(_), Some(m), Some(u), None] = row else {
            return Err(invalid());
        };
        let number = |s: &str| s.parse::<u64>().map_err(|_| invalid());
        let position = number(start)?.checked_sub(1).ok_or_else(invalid)?;
        let counts = [number(m)?, number(u)?];
        sites += 1;
        for (total, count) in coverage_mu.iter_mut().zip(counts) {
            *total = total.checked_add(count).ok_or_else(invalid)?;
        }
        let expected = calls
            .get_mut(contig)
            .and_then(|positions| positions.remove(&position));
        mismatched += usize::from(expected != Some(counts));
    }
    mismatched += calls.values().map(BTreeMap::len).sum::<usize>();
    Ok(json!({
        "identical": mismatched == 0,
        "sites": sites,
        "mismatched_sites": mismatched,
        "molecule_calls_mu": molecule_calls_mu,
        "coverage_mu": coverage_mu,
    }))
}

fn write(output: &Path, options: &Options) -> Result<(), String> {
    let io = |e: std::io::Error| format!("write diagnostics in {}: {e}", output.display());
    // run_arguments has joined the workers. Release the collector lock before I/O
    // and let the accumulated traces go when writing finishes or fails.
    let Collected {
        mut fragments,
        representatives,
        mut calls,
        no_calls,
    } = std::mem::take(&mut *collected().expect("open session"));
    let owner = |group: u64| representatives.get(&group).copied().unwrap_or(group);
    let mut trace = gzip(&output.join("stage_trace.jsonl.gz"))?;
    for (ordinal, f) in fragments.iter_mut() {
        f.quantification.duplicate_of = f
            .quantification
            .group
            .map(owner)
            .filter(|representative| representative != ordinal);
        serde_json::to_writer(&mut trace, f).map_err(|e| e.to_string())?;
        trace.write_all(b"\n").map_err(io)?;
    }
    close(trace).map_err(io)?;

    calls.sort_unstable_by_key(|c| (owner(c.group), *c));
    let mut table = gzip(&output.join("molecule_cpg_calls.tsv.gz"))?;
    // Every call belongs to one molecule. The benchmark scorer also reads files
    // from versions that had other kinds of attribution.
    writeln!(
        table,
        "read_name\tordinal\tgroup_ordinal\tcontig\tpos_0based\tstrand\tstate\tattribution_kind"
    )
    .map_err(io)?;
    let mut totals = SiteTotals::new();
    let call_count = calls.len();
    for c in calls {
        let ordinal = owner(c.group);
        let contig = contig_name(c.contig);
        writeln!(
            table,
            "{}\t{ordinal}\t{}\t{contig}\t{}\t{}\t{}\tcomplete",
            fragments[&ordinal].name,
            c.group,
            c.position,
            if c.forward { '+' } else { '-' },
            if c.methylated { 'M' } else { 'U' },
        )
        .map_err(io)?;
        let state = usize::from(!c.methylated);
        totals
            .entry(contig)
            .or_default()
            .entry(c.position)
            .or_default()[state] += 1;
    }
    close(table).map_err(io)?;

    let mut summary = summarize(fragments.values());
    drop(fragments);
    let parity = coverage_parity(&output.join("methylation.cov.gz"), totals)?;
    summary["options"] = json!({
        "enlarge_budget": options.enlarge_budget,
        "inject_truth": options.inject_truth.is_some(),
    });
    summary["cpg_calls"] = json!({
        "calls": call_count,
        "no_calls": no_calls,
    });
    summary["cov_gz_parity"] = parity;
    let text = serde_json::to_string_pretty(&summary).map_err(|e| e.to_string())?;
    std::fs::write(output.join("summary.json"), text + "\n").map_err(io)?;
    let parity = &summary["cov_gz_parity"];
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
    let mut words = WordCounts::default();
    let mut masks = MaskCounts::default();
    let mut acceptance = AcceptanceTally::default();
    for f in fragments {
        let m = &f.mapping;
        words.add(&m.primary_words);
        let report = f.report.as_ref();
        let limited = report.is_some_and(|r| r.search_limited);
        for (name, yes) in [
            ("fragments", true),
            ("mapped", report.is_some_and(|r| r.mapped)),
            (
                "tied",
                report.is_some_and(|r| r.equal_best_distinct_identity),
            ),
            ("search_limited", limited),
            ("limited_by_anchor_budget", m.anchor_budget_reached),
            ("seed_limit_reached", m.seed_limit_reached),
            (
                "rescue_added_anchors",
                m.anchors.iter().any(|a| a.origin == AnchorOrigin::Rescue),
            ),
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
        masks.state_dependent += m.masked_atoms.state_dependent;
        let a = &f.quantification.acceptance;
        acceptance.no_close_competitor += a.no_close_competitor;
        acceptance.shared_by_close_competitors += a.shared_by_close_competitors;
        acceptance.rejected += a.rejected;
        acceptance.without_coordinate += a.without_coordinate;
    }
    json!({
        "fragment_counts": counts,
        "physical_resolution_fragments": resolutions,
        "primary_word_totals": words,
        "masked_atoms": masks,
        "quantification_route_fragments": routes,
        "acceptance_raw_observations": acceptance,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parity_distinguishes_missing_extra_and_swapped_calls() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("methylation.cov.gz");
        assert_eq!(
            coverage_parity(&path, SiteTotals::new()).unwrap(),
            Value::Null
        );
        let mut writer = gzip(&path).unwrap();
        writer
            .write_all(b"a\t1\t1\t100\t1\t0\na\t2\t2\t0\t0\t1\nb\t1\t1\t100\t1\t0\n")
            .unwrap();
        close(writer).unwrap();
        // One match, one reversed state, one extra row on b, one absent on c.
        // Equal grand totals must not conceal a discrepancy at individual sites.
        let calls = SiteTotals::from([
            ("a", BTreeMap::from([(0, [1, 0]), (1, [1, 0])])),
            ("c", BTreeMap::from([(0, [0, 1])])),
        ]);
        assert_eq!(
            coverage_parity(&path, calls).unwrap(),
            json!({
                "identical": false, "sites": 3, "mismatched_sites": 3,
                "molecule_calls_mu": [2, 1], "coverage_mu": [2, 1],
            })
        );

        let mut writer = gzip(&path).unwrap();
        writer.write_all(b"a\t0\t0\t100\t1\t0\n").unwrap();
        close(writer).unwrap();
        assert!(coverage_parity(&path, SiteTotals::new()).is_err());
    }

    #[test]
    fn truncated_truth_row_with_the_name_last_is_an_input_error() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("truth.tsv.gz");
        let mut writer = gzip(&path).unwrap();
        writer
            .write_all(b"segments\ttrue_fragment_len\tread_name\nc:1-2:+:DNA:1=\t1\n")
            .unwrap();
        close(writer).unwrap();
        assert!(matches!(load_truth(&path, &[]), Err(e) if e.contains("invalid truth row")));
    }

    #[test]
    fn segments_follow_the_fragment_and_cigars_follow_the_reference() {
        let block = |first, length, start, forward, comparison| {
            (
                "c:1",
                TruthBlock {
                    first,
                    length,
                    start,
                    forward,
                    comparison,
                },
            )
        };
        assert_eq!(
            parse_segments(
                "c:1:10-20:+:C2T:4=2D3=1X2I;ins:3;c:1:50-60:-:G2A:6=1I4=",
                24
            )
            .unwrap(),
            [
                block(0, 4, 10, true, "C2T"),
                block(4, 3, 16, true, "C2T"),
                block(7, 1, 19, true, "C2T"),
                block(13, 4, 56, false, "G2A"),
                block(18, 6, 50, false, "G2A"),
            ]
        );
        for invalid in [
            "c:1-2:+:C2T:1Z",
            "c:1-2:?:C2T:1=",
            "c:1-2:+:C2T:1=5",
            "c:1-2:+:C2T:1=0",
            "c:1-3:+:C2T:1=",
            "c:1-2:+:C2T:1=2I",
            "c:1-2:+:DNA:18446744073709551616=",
            "c:1-2:+:DNA:18446744073709551615D",
        ] {
            assert!(parse_segments(invalid, 1).is_none(), "{invalid}");
        }
        assert!(parse_segments(&format!("ins:{};c:1-2:+:DNA:1=", usize::MAX), 1).is_none());
    }
}
