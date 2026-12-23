//! Build one search problem per fragment. Raw and shared queries use the
//! same discovery and retain their raw provenance through the selected seeds.
pub(super) mod candidate;
pub(crate) use candidate::search_space;

use self::candidate::CandidateWindow;
use super::error::MapperError;
use crate::fragment::{FragmentEvidenceView, ObservedBlock};
use crate::input::ReadRole;
use crate::mapper::align::ComparisonPolicy;
use crate::mapper::mapq::SearchDiagnostics;
use crate::mapper::model::{AnalysisMode, GenomicOrientation};
use crate::mapper::policy::SearchPolicy;
use crate::reference::CanonicalReference;
use crate::runtime::memory::{MemoryBudget, MemoryCredit, MemoryError};
use crate::search::{SearchIndex, SearchSpace};
use std::ops::Range;

enum RouteEvidence {
    Raw(ObservedBlock),
    Physical {
        first: usize,
        observations: Vec<PhysicalSearchObservation>,
    },
}

struct SearchRoute {
    // The original observations are retained by the input batch. These
    // oriented bases are a temporary selection for discovery only.
    bases: Vec<u8>,
    /// Phred quality of each base, only to choose where to search.
    quality: Vec<u8>,
    evidence: RouteEvidence,
    orientation: GenomicOrientation,
    comparison: ComparisonPolicy,
}

impl SearchRoute {
    fn role(&self) -> Option<ReadRole> {
        match self.evidence {
            RouteEvidence::Raw(block) => Some(block.role),
            RouteEvidence::Physical { .. } => None,
        }
    }

    fn offset(&self) -> usize {
        match self.evidence {
            RouteEvidence::Raw(block) => block.start,
            RouteEvidence::Physical { first, .. } => first,
        }
    }

    fn space(&self) -> SearchSpace {
        candidate::search_space(self.comparison)
    }

    fn owner(&self) -> usize {
        self.role().map_or(2, ReadRole::index)
    }

    fn reverse(&self) -> bool {
        self.orientation
            .reverses(self.role().unwrap_or(ReadRole::R1))
    }

    fn observed_range(&self, start: usize, end: usize) -> Range<usize> {
        let offset = self.offset();
        if self.reverse() {
            offset + self.bases.len() - end..offset + self.bases.len() - start
        } else {
            offset + start..offset + end
        }
    }

    fn project(&self, seed: CandidateWindow, template: [usize; 2]) -> SeedAnchor {
        let start = self.offset();
        let end = start + self.bases.len();
        let (a, b, mate) = match self.role() {
            Some(ReadRole::R2) => {
                let length: usize = template.iter().sum();
                (length - end, length - start, u8::from(template[0] > 0))
            }
            _ => (start, end, 0),
        };
        let physical = match self.orientation {
            GenomicOrientation::Forward => a + seed.query_start..a + seed.query_end,
            GenomicOrientation::Reverse => b - seed.query_end..b - seed.query_start,
        };
        SeedAnchor {
            physical,
            raw_role: self.role(),
            mate,
            orientation: self.orientation,
            comparison: self.comparison,
            contig_id: seed.contig_id,
            support_reference_start: seed.support_reference_start,
            support_reference_end: seed.support_reference_end,
            subsampled: seed.subsampled,
        }
    }
}

/// A genomic hit already projected onto the discovery-time physical relation.
/// Alternative overlap geometry cannot retroactively shorten its query.
pub(super) struct SeedAnchor {
    pub(super) physical: Range<usize>,
    pub(super) raw_role: Option<ReadRole>,
    pub(super) mate: u8,
    pub(super) orientation: GenomicOrientation,
    pub(super) comparison: ComparisonPolicy,
    pub(super) contig_id: u64,
    pub(super) support_reference_start: u64,
    pub(super) support_reference_end: u64,
    pub(super) subsampled: bool,
}

/// How much of a fragment to search.
#[derive(Clone, Copy)]
pub(crate) enum Search<'a> {
    Complete,
    /// Only look for a placement of the separated mates that challenges the
    /// overlap placed from these windows.
    Challenge {
        overlap: FragmentEvidenceView<'a, 'a>,
        windows: &'a CandidateWindows,
    },
}

pub(crate) struct CandidateWindows {
    pub(super) max_mate_gap: u64,
    pub(super) mode: AnalysisMode,
    pub(super) diagnostics: SearchDiagnostics,
    pub(super) anchors: Vec<SeedAnchor>,
    seed_observations: [Vec<bool>; 2],
    _memory: Option<MemoryCredit>,
}

impl CandidateWindows {
    #[cfg(test)]
    pub(super) fn seed_observations(&self) -> &[Vec<bool>; 2] {
        &self.seed_observations
    }

    /// Raw bases that seeded the same reads under another interpretation.
    pub(super) fn adopt_seeds(&mut self, other: &Self) {
        for (mine, theirs) in self
            .seed_observations
            .iter_mut()
            .zip(&other.seed_observations)
        {
            for (mine, theirs) in mine.iter_mut().zip(theirs) {
                *mine |= theirs;
            }
        }
    }

    /// Keep only the seeded raw bases.
    pub(super) fn release_anchors(&mut self) {
        self.anchors = Vec::new();
        let bytes = self.seed_observations.iter().map(Vec::capacity).sum();
        let seeds = self._memory.as_mut().and_then(|m| m.split_off_bytes(bytes));
        if seeds.is_some() {
            self._memory = seeds;
        }
    }

    /// The loci of an overlap search as anchors of the two separated mates.
    fn separated(
        &self,
        overlap: FragmentEvidenceView<'_, '_>,
        open: FragmentEvidenceView<'_, '_>,
    ) -> impl Iterator<Item = SeedAnchor> {
        let length = overlap.physical_overlap().expect("an overlap search");
        let r2_mate = u8::from(!open.template_offsets(ReadRole::R1).is_empty());
        let total = open.template_observation_count();
        self.anchors.iter().flat_map(move |a| {
            ReadRole::ALL.into_iter().filter_map(move |role| {
                let raw = overlap.observation_interval(role, a.physical.clone(), length)?;
                if raw.len() < SearchPolicy::MIN_SEED {
                    return None;
                }
                // The same raw bases in the overlap and in the separated pair.
                let (shared, physical, mate) = match role {
                    ReadRole::R1 => (raw.clone(), raw, 0),
                    ReadRole::R2 => (
                        length - raw.end..length - raw.start,
                        total - raw.end..total - raw.start,
                        r2_mate,
                    ),
                };
                let before = (shared.start - a.physical.start) as u64;
                let after = (a.physical.end - shared.end) as u64;
                let (before, after) = match a.orientation {
                    GenomicOrientation::Forward => (before, after),
                    GenomicOrientation::Reverse => (after, before),
                };
                Some(SeedAnchor {
                    physical,
                    raw_role: Some(role),
                    mate,
                    support_reference_start: a.support_reference_start + before,
                    support_reference_end: a.support_reference_end - after,
                    ..*a
                })
            })
        })
    }

    pub(super) fn supports(&self, id: crate::mapper::evidence::RawObservationId) -> bool {
        self.seed_observations[id.mate().index()][id.raw_offset()]
    }
}

fn read_lengths(evidence: FragmentEvidenceView<'_, '_>) -> [usize; 2] {
    ReadRole::ALL.map(|role| evidence.read(role).map_or(0, |r| r.sequence().len()))
}

fn retained_bytes(evidence: FragmentEvidenceView<'_, '_>, search: Search<'_>) -> usize {
    let separated = match search {
        Search::Complete => 0,
        Search::Challenge { windows, .. } => 2 * windows.anchors.len(),
    };
    read_lengths(evidence)
        .into_iter()
        .sum::<usize>()
        .saturating_add((SearchPolicy::anchors() + separated) * std::mem::size_of::<SeedAnchor>())
}

fn discovery_scratch(
    evidence: FragmentEvidenceView<'_, '_>,
    mode: AnalysisMode,
    max_mate_gap: u64,
) -> usize {
    let raw = evidence.template_observation_count();
    let per_route = evidence.physical_overlap().unwrap_or(raw);
    let symbols = per_route.saturating_mul(if mode == AnalysisMode::Meth { 4 } else { 2 });
    let projection = 3 * std::mem::size_of::<PhysicalSearchObservation>()
        + 2 * std::mem::size_of::<SearchRoute>()
        + std::mem::size_of::<PhysicalBlock>();
    candidate::workspace_bytes(symbols, max_mate_gap)
        .saturating_add(symbols.saturating_mul(projection))
        .saturating_add(SearchPolicy::anchors() * std::mem::size_of::<CandidateWindow>())
}

#[cfg(test)]
pub(crate) fn discover_candidate_windows(
    evidence: FragmentEvidenceView<'_, '_>,
    reference: &CanonicalReference,
    indexes: &[SearchIndex],
    mode: AnalysisMode,
    memory: &MemoryBudget,
    progress_reserve_bytes: usize,
) -> Result<CandidateWindows, MapperError> {
    let policy = SearchPolicy::default();
    let credit = admit_candidate_discovery(
        evidence,
        Search::Complete,
        mode,
        policy.max_mate_gap,
        memory,
        progress_reserve_bytes,
    )?;
    discover_candidate_windows_admitted(
        evidence,
        Search::Complete,
        reference,
        indexes,
        mode,
        policy,
        credit,
    )
}

pub(crate) fn admit_candidate_discovery(
    evidence: FragmentEvidenceView<'_, '_>,
    search: Search<'_>,
    mode: AnalysisMode,
    max_mate_gap: u64,
    memory: &MemoryBudget,
    progress_reserve_bytes: usize,
) -> Result<MemoryCredit, MemoryError> {
    // A search for a challenge needs less working storage than a complete one.
    let bytes = retained_bytes(evidence, search).saturating_add(discovery_scratch(
        evidence,
        mode,
        max_mate_gap,
    ));
    memory
        .try_acquire_now(bytes, progress_reserve_bytes)?
        .ok_or_else(|| {
            let snapshot = memory.snapshot();
            MemoryError::MemoryUnavailable {
                requested_bytes: bytes,
                reserved_progress_bytes: progress_reserve_bytes,
                current_bytes: snapshot.current_bytes,
                limit_bytes: snapshot.limit_bytes,
            }
        })
}

pub(crate) fn discover_candidate_windows_admitted(
    evidence: FragmentEvidenceView<'_, '_>,
    search: Search<'_>,
    reference: &CanonicalReference,
    indexes: &[SearchIndex],
    mode: AnalysisMode,
    policy: SearchPolicy,
    mut credit: MemoryCredit,
) -> Result<CandidateWindows, MapperError> {
    let retained = credit
        .split_off_bytes(retained_bytes(evidence, search))
        .expect("discovery reserves the retained windows and transient workspace");
    discover_one(
        evidence,
        search,
        reference,
        indexes,
        mode,
        policy,
        SearchPolicy::anchors(),
        Some(retained),
    )
}

fn oriented_base(raw: u8, reverse: bool) -> u8 {
    match (raw.to_ascii_uppercase(), reverse) {
        (b'A', true) => b'T',
        (b'T', true) => b'A',
        (b'G', true) => b'C',
        (b'C', true) => b'G',
        (base, false) => base,
        _ => b'N',
    }
}

fn oriented_search_symbol(raw: u8, reverse: bool, space: SearchSpace) -> Option<u8> {
    space.digit(oriented_base(raw, reverse))
}

fn phred(symbol: u8) -> u8 {
    symbol.saturating_sub(b'!')
}

impl PhysicalBlock {
    fn into_route(self, evidence: FragmentEvidenceView<'_, '_>) -> SearchRoute {
        let reverse = self.orientation == GenomicOrientation::Reverse;
        let r1 = evidence.raw().r1().sequence();
        let r2 = evidence.read(ReadRole::R2).unwrap().sequence();
        let mut bases: Vec<_> = self
            .observations
            .iter()
            .map(|o| {
                if let Some(i) = o.r1 {
                    oriented_base(r1[i], reverse)
                } else {
                    oriented_base(r2[o.r2.expect("physical evidence")], !reverse)
                }
            })
            .collect();
        let q1 = evidence.raw().r1().quality();
        let q2 = evidence.read(ReadRole::R2).unwrap().quality();
        let mut quality: Vec<_> = self
            .observations
            .iter()
            .map(|o| {
                let q1 = o.r1.map_or(0, |i| phred(q1[i]));
                q1.max(o.r2.map_or(0, |i| phred(q2[i])))
            })
            .collect();
        if reverse {
            bases.reverse();
            quality.reverse();
        }
        SearchRoute {
            bases,
            quality,
            evidence: RouteEvidence::Physical {
                first: self.first,
                observations: self.observations,
            },
            orientation: self.orientation,
            comparison: self.comparison,
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub(super) fn discover_one(
    evidence: FragmentEvidenceView<'_, '_>,
    search: Search<'_>,
    reference: &CanonicalReference,
    indexes: &[SearchIndex],
    mode: AnalysisMode,
    policy: SearchPolicy,
    budget: usize,
    memory: Option<MemoryCredit>,
) -> Result<CandidateWindows, MapperError> {
    let mut result = CandidateWindows {
        max_mate_gap: policy.max_mate_gap,
        mode,
        diagnostics: Default::default(),
        anchors: Vec::new(),
        seed_observations: read_lengths(evidence).map(|n| vec![false; n]),
        _memory: memory,
    };
    let mut routes = Vec::new();
    if evidence.physical_overlap().is_some() {
        routes.extend(
            physical_search_blocks(evidence, mode)
                .into_iter()
                .map(|block| block.into_route(evidence)),
        );
    } else {
        for role in ReadRole::ALL {
            let Some(read) = evidence.read(role) else {
                continue;
            };
            for block in evidence
                .mapping_blocks(role)
                .filter(|b| b.len() >= SearchPolicy::MIN_SEED)
            {
                for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
                    let reverse = orientation.reverses(role);
                    for &comparison in mode.comparisons() {
                        if !mode.allows(comparison, orientation) {
                            continue;
                        }
                        let mut bases: Vec<_> = read.sequence()[block.start..block.end]
                            .iter()
                            .map(|&b| oriented_base(b, reverse))
                            .collect();
                        let mut quality: Vec<_> = read.quality()[block.start..block.end]
                            .iter()
                            .map(|&q| phred(q))
                            .collect();
                        if reverse {
                            bases.reverse();
                            quality.reverse();
                        }
                        routes.push(SearchRoute {
                            bases,
                            quality,
                            evidence: RouteEvidence::Raw(block),
                            orientation,
                            comparison,
                        });
                    }
                }
            }
        }
    }
    let discover = match search {
        Search::Complete => candidate::discover,
        Search::Challenge { .. } => candidate::discover_challenge,
    };
    let (anchors, diagnostics) =
        discover(reference, indexes, &routes, budget, policy.max_mate_gap)?;
    #[cfg(feature = "diagnostics")]
    let (anchors, injected) = inject_truth(evidence, reference, &routes, anchors)?;
    result.diagnostics = diagnostics;
    result.anchors.reserve_exact(anchors.len());
    let template = ReadRole::ALL.map(|role| evidence.template_offsets(role).len());
    for seed in anchors {
        let route = &routes[seed.query];
        let slot = diagnostic_route(route.owner(), route.orientation, route.comparison);
        result.diagnostics.route_anchors[slot] += 1;
        let range = route.observed_range(seed.query_start, seed.query_end);
        match &route.evidence {
            RouteEvidence::Raw(block) => {
                result.seed_observations[block.role.index()][range].fill(true);
            }
            RouteEvidence::Physical { observations, .. } => {
                let start = route.offset();
                for o in &observations[range.start - start..range.end - start] {
                    for (role, offset) in [(ReadRole::R1, o.r1), (ReadRole::R2, o.r2)] {
                        if let Some(offset) = offset {
                            result.seed_observations[role.index()][offset] = true;
                        }
                    }
                }
            }
        }
        result.anchors.push(route.project(seed, template));
    }
    #[cfg(feature = "diagnostics")]
    crate::diagnostics::anchors(result.anchors.iter().map(trace_anchor).collect(), injected);
    if let Search::Challenge { overlap, windows } = search {
        result.anchors.reserve_exact(2 * windows.anchors.len());
        result.anchors.extend(windows.separated(overlap, evidence));
    }
    Ok(result)
}

#[cfg(feature = "diagnostics")]
fn trace_anchor(a: &SeedAnchor) -> crate::diagnostics::AnchorTrace {
    use crate::diagnostics::{comparison_name, contig_name, strand, AnchorOrigin};
    crate::diagnostics::AnchorTrace {
        origin: AnchorOrigin::Primary,
        contig: contig_name(a.contig_id),
        support_reference_start: a.support_reference_start,
        support_reference_end: a.support_reference_end,
        physical_start: a.physical.start,
        physical_end: a.physical.end,
        mate: a.mate,
        orientation: strand(a.orientation),
        comparison: comparison_name(a.comparison),
        subsampled: a.subsampled,
    }
}

/// Offer the true diagonals of a fragment as ordinary anchors. A true locus
/// that still loses was lost by refinement or scoring, not by discovery.
#[cfg(feature = "diagnostics")]
fn inject_truth(
    evidence: FragmentEvidenceView<'_, '_>,
    reference: &CanonicalReference,
    routes: &[SearchRoute],
    mut anchors: Vec<CandidateWindow>,
) -> Result<(Vec<CandidateWindow>, usize), MapperError> {
    let found = anchors.len();
    let Some(truth) = crate::diagnostics::TrueFragment::find(evidence.raw().r1().identity()) else {
        return Ok((anchors, 0));
    };
    for (id, route) in routes.iter().enumerate() {
        let locate = |i: usize| {
            let offset = route.observed_range(i, i + 1).start;
            let from_r2 = |raw: usize| truth.length.checked_sub(raw + 1);
            let position = match &route.evidence {
                RouteEvidence::Raw(block) if block.role == ReadRole::R1 => offset,
                RouteEvidence::Raw(_) => from_r2(offset)?,
                RouteEvidence::Physical {
                    first,
                    observations,
                } => {
                    let o = observations[offset - first];
                    o.r1.or_else(|| from_r2(o.r2?))?
                }
            };
            truth.locate(position, route.orientation, route.comparison)
        };
        // The longest compatible run on each contiguous true diagonal.
        let mut best: Option<(Range<usize>, (u64, u64))> = None;
        let mut run: Option<(Range<usize>, (u64, u64))> = None;
        let mut previous = None;
        for i in 0..=route.bases.len() {
            let here = (i < route.bases.len()).then(|| locate(i)).flatten();
            let continues =
                previous.is_some_and(|(contig, position)| here == Some((contig, position + 1)));
            let matches = match here {
                Some((contig, position)) => {
                    let base = reference
                        .base_by_internal_id(contig, position)
                        .map_err(|e| MapperError::Invalid(e.to_string()))?;
                    let digit = route.space().digit(route.bases[i]);
                    digit.is_some() && digit == route.space().digit(base)
                }
                None => false,
            };
            if !(continues && matches) {
                if let Some(run) = run.take() {
                    if best.as_ref().is_none_or(|b| b.0.len() < run.0.len()) {
                        best = Some(run);
                    }
                }
            }
            if !continues {
                if let Some((range, start)) = best.take() {
                    if range.len() >= SearchPolicy::MIN_SEED {
                        anchors.extend(CandidateWindow::injected(id, range, start, &anchors));
                    }
                }
            }
            if matches {
                let (range, _) = run.get_or_insert((i..i, here.unwrap()));
                range.end = i + 1;
            }
            previous = here;
        }
    }
    let injected = anchors.len() - found;
    Ok((anchors, injected))
}

#[derive(Clone, Copy)]
struct PhysicalSearchObservation {
    r1: Option<usize>,
    r2: Option<usize>,
}

struct PhysicalBlock {
    first: usize,
    observations: Vec<PhysicalSearchObservation>,
    orientation: GenomicOrientation,
    comparison: ComparisonPolicy,
}

fn diagnostic_route(
    owner: usize,
    orientation: GenomicOrientation,
    comparison: ComparisonPolicy,
) -> usize {
    let chemistry = match comparison {
        ComparisonPolicy::Dna => 0,
        ComparisonPolicy::Meth(crate::mapper::align::MethConversion::C2T) => 1,
        ComparisonPolicy::Meth(crate::mapper::align::MethConversion::G2A) => 2,
    };
    (owner * 2 + usize::from(orientation == GenomicOrientation::Reverse)) * 3 + chemistry
}

fn physical_search_blocks(
    evidence: FragmentEvidenceView<'_, '_>,
    mode: AnalysisMode,
) -> Vec<PhysicalBlock> {
    if evidence.physical_overlap().is_none() {
        return Vec::new();
    }
    // Fragment geometry and provenance are established once, then borrowed by
    // every orientation and DNA/C2T/G2A search representation.
    let physical: Vec<_> = evidence
        .physical_observations()
        .map(|(index, r1, r2)| {
            (
                index,
                r1.filter(|&offset| evidence.mapping_eligible(ReadRole::R1, offset)),
                r2.filter(|&offset| evidence.mapping_eligible(ReadRole::R2, offset)),
            )
        })
        .collect();
    let first = evidence.raw().r1();
    let second = evidence.read(ReadRole::R2).unwrap();
    let mut blocks = Vec::new();
    for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
        for &comparison in mode.comparisons() {
            if !mode.allows(comparison, orientation) {
                continue;
            }
            let space = candidate::search_space(comparison);
            let mut current: Option<PhysicalBlock> = None;
            for &(index, r1, r2) in &physical {
                let first_symbol = r1.and_then(|offset| {
                    oriented_search_symbol(
                        first.sequence()[offset],
                        orientation.reverses(ReadRole::R1),
                        space,
                    )
                });
                let second_symbol = r2.and_then(|offset| {
                    oriented_search_symbol(
                        second.sequence()[offset],
                        orientation.reverses(ReadRole::R2),
                        space,
                    )
                });
                let selected = match (first_symbol, second_symbol) {
                    (Some(a), Some(b)) if a == b => Some(PhysicalSearchObservation { r1, r2 }),
                    (Some(_), Some(_)) => {
                        let a = r1.unwrap();
                        let b = r2.unwrap();
                        if first.quality()[a] > second.quality()[b] {
                            Some(PhysicalSearchObservation { r1, r2: None })
                        } else if second.quality()[b] > first.quality()[a] {
                            Some(PhysicalSearchObservation { r1: None, r2 })
                        } else {
                            None
                        }
                    }
                    (Some(_), None) => Some(PhysicalSearchObservation { r1, r2: None }),
                    (None, Some(_)) => Some(PhysicalSearchObservation { r1: None, r2 }),
                    (None, None) => None,
                };
                if let Some(observation) = selected {
                    if current
                        .as_ref()
                        .is_some_and(|b| b.first + b.observations.len() != index)
                    {
                        blocks.push(current.take().unwrap());
                    }
                    current
                        .get_or_insert_with(|| PhysicalBlock {
                            first: index,
                            observations: Vec::new(),
                            orientation,
                            comparison,
                        })
                        .observations
                        .push(observation);
                } else if let Some(block) = current.take() {
                    blocks.push(block);
                }
            }
            blocks.extend(current);
        }
    }
    blocks
        .retain(|block| block.observations.len() >= crate::mapper::policy::SearchPolicy::MIN_SEED);
    blocks.sort_by_key(|b| (b.orientation, b.comparison, b.first, b.observations.len()));
    blocks
}

#[cfg(test)]
impl CandidateWindows {
    pub(super) fn empty(evidence: FragmentEvidenceView<'_, '_>, mode: AnalysisMode) -> Self {
        Self {
            max_mate_gap: SearchPolicy::DEFAULT_MAX_MATE_GAP,
            mode,
            diagnostics: Default::default(),
            anchors: Vec::new(),
            seed_observations: read_lengths(evidence).map(|n| vec![false; n]),
            _memory: None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment::{AdapterProfile, FragmentInterpreter};
    use crate::input::{InputReader, InputSource};

    #[test]
    fn the_loci_of_an_overlap_anchor_the_separated_mates() {
        let temp = tempfile::tempdir().unwrap();
        let mut state = 584_u64;
        let genome: Vec<_> = (0..600)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(state >> 62) as usize]
            })
            .collect();
        let reversed = |bases: &[u8]| -> Vec<_> {
            bases
                .iter()
                .rev()
                .map(|&b| oriented_base(b, true))
                .collect()
        };
        let (fasta, artifact) = (temp.path().join("r.fa"), temp.path().join("ref"));
        std::fs::write(&fasta, [b">r\n", &genome[..], b"\n"].concat()).unwrap();
        crate::reference::prepare_reference(&fasta, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        let index =
            SearchIndex::open(&artifact, SearchSpace::Dna, reference.reference_id()).unwrap();
        let memory = MemoryBudget::new(64 << 20).unwrap();
        for reverse in [false, true] {
            // Reads of 60 and 50 bases over a fragment of 80.
            let fragment = &genome[200..280];
            let fragment = if reverse {
                reversed(fragment)
            } else {
                fragment.to_vec()
            };
            let paths = ["r1.fq", "r2.fq"].map(|name| temp.path().join(name));
            for (path, read) in paths
                .iter()
                .zip([fragment[..60].to_vec(), reversed(&fragment[30..])])
            {
                let quality = vec![b'I'; read.len()];
                let record = [b"@f\n", &read[..], b"\n+\n", &quality, b"\n"].concat();
                std::fs::write(path, record).unwrap();
            }
            let [r1, r2] = paths;
            let batch = InputReader::new(vec![InputSource::paired(1, r1, r2)], 4096)
                .unwrap()
                .next_batch()
                .unwrap()
                .unwrap();
            let raw = batch.fragment(0).unwrap();
            let interpretation = FragmentInterpreter::new(AdapterProfile::none())
                .interpret(raw)
                .unwrap();
            let open = interpretation.without_direct_overlap().unwrap();
            let overlap = FragmentEvidenceView::new(raw, &interpretation);
            let open = FragmentEvidenceView::new(raw, &open);
            assert_eq!(overlap.physical_overlap(), Some(80));
            let windows = discover_candidate_windows(
                overlap,
                &reference,
                std::slice::from_ref(&index),
                AnalysisMode::Dna,
                &memory,
                0,
            )
            .unwrap();
            // Both mates of the separated pair, 110 bases in a row.
            let bases = [&fragment[..60], &fragment[30..]].concat();
            let anchors: Vec<_> = windows.separated(overlap, open).collect();
            assert_eq!(anchors.iter().map(|a| a.mate).max(), Some(1));
            for a in &anchors {
                assert_eq!(a.raw_role.unwrap().index(), usize::from(a.mate));
                let span = a.support_reference_start as usize..a.support_reference_end as usize;
                let mut expected = genome[span].to_vec();
                if a.orientation == GenomicOrientation::Reverse {
                    expected = reversed(&expected);
                }
                assert_eq!(bases[a.physical.clone()], expected);
            }
            // The admitted memory holds both projections of every anchor.
            assert!(anchors.len() <= 2 * windows.anchors.len());
            let challenge = Search::Challenge {
                overlap,
                windows: &windows,
            };
            assert_eq!(
                retained_bytes(open, challenge) - retained_bytes(open, Search::Complete),
                2 * windows.anchors.len() * std::mem::size_of::<SeedAnchor>()
            );
        }
    }

    #[test]
    fn raw_disagreement_uses_one_quality_selected_physical_query() {
        let temp = tempfile::tempdir().unwrap();
        let sequence = b"GACTTGACCTAGTCGATGCA";
        let mut first = sequence.to_vec();
        first[5] = if first[5] == b'A' { b'C' } else { b'A' };
        let mut second: Vec<_> = sequence
            .iter()
            .rev()
            .map(|base| match base {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                _ => unreachable!(),
            })
            .collect();
        let adapter = b"AGATCGGAAGAGCACA";
        first.extend_from_slice(adapter);
        second.extend_from_slice(adapter);
        let mut first_quality = vec![b'I'; first.len()];
        first_quality[5] = b'!';
        let r1 = temp.path().join("r1.fq");
        let r2 = temp.path().join("r2.fq");
        for (path, read, quality) in [
            (&r1, &first, first_quality),
            (&r2, &second, vec![b'I'; second.len()]),
        ] {
            std::fs::write(
                path,
                [b"@physical\n".as_slice(), read, b"\n+\n", &quality, b"\n"].concat(),
            )
            .unwrap();
        }
        let mut reader = InputReader::new(vec![InputSource::paired(1, r1, r2)], 4096).unwrap();
        let batch = reader.next_batch().unwrap().unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new(AdapterProfile {
            r1: Some(adapter),
            r2: Some(adapter),
        })
        .interpret(raw)
        .unwrap();
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        assert_eq!(evidence.physical_overlap(), Some(sequence.len()));
        let blocks = physical_search_blocks(evidence, AnalysisMode::Dna);
        for orientation in [GenomicOrientation::Forward, GenomicOrientation::Reverse] {
            let blocks: Vec<_> = blocks
                .iter()
                .filter(|b| b.orientation == orientation)
                .collect();
            assert_eq!(blocks.len(), 1);
            assert_eq!(blocks[0].observations.len(), sequence.len());
            assert_eq!(blocks[0].observations[5].r1, None);
            assert_eq!(blocks[0].observations[5].r2, Some(14));
        }
    }

    #[test]
    fn meth_equivalent_raw_disagreement_shares_the_physical_search_position() {
        let temp = tempfile::tempdir().unwrap();
        let first = b"GACTTGACCTAGTCGATGCA";
        let mut second: Vec<_> = first
            .iter()
            .rev()
            .map(|base| match base {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                _ => unreachable!(),
            })
            .collect();
        // Physical position 2 is C in R1 and T in reverse-complemented
        // R2. C2T-forward and G2A-reverse yield equal search symbols.
        second[first.len() - 1 - 2] = b'A';
        let r1 = temp.path().join("r1.fq");
        let r2 = temp.path().join("r2.fq");
        for (path, seq) in [(&r1, first.as_slice()), (&r2, second.as_slice())] {
            std::fs::write(
                path,
                [
                    b"@methyl\n".as_slice(),
                    seq,
                    b"\n+\n",
                    &vec![b'I'; seq.len()],
                    b"\n",
                ]
                .concat(),
            )
            .unwrap();
        }
        let mut reader = InputReader::new(vec![InputSource::paired(1, r1, r2)], 4096).unwrap();
        let batch = reader.next_batch().unwrap().unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new(AdapterProfile::none())
            .interpret(raw)
            .unwrap();
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        assert_eq!(evidence.physical_overlap(), Some(first.len()));
        let blocks = physical_search_blocks(evidence, AnalysisMode::Meth);
        for (orientation, conversion) in [
            (
                GenomicOrientation::Forward,
                crate::mapper::align::MethConversion::C2T,
            ),
            (
                GenomicOrientation::Reverse,
                crate::mapper::align::MethConversion::G2A,
            ),
        ] {
            let block = blocks
                .iter()
                .find(|block| {
                    block.orientation == orientation
                        && block.comparison == ComparisonPolicy::Meth(conversion)
                        && block.first <= 2
                        && block.first + block.observations.len() > 2
                })
                .unwrap();
            let site = block.observations[2 - block.first];
            assert_eq!((site.r1, site.r2), (Some(2), Some(17)));
        }
        let dna = physical_search_blocks(evidence, AnalysisMode::Dna);
        assert!(dna
            .iter()
            .all(|block| { block.first > 2 || block.first + block.observations.len() <= 2 }));
    }

    #[test]
    fn resolved_search_borrows_one_physical_union_in_every_legal_route() {
        let temp = tempfile::tempdir().unwrap();
        let mut random = 583u64;
        let sequence: Vec<_> = (0..36)
            .map(|_| {
                random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(random >> 62) as usize]
            })
            .collect();
        let reverse: Vec<_> = sequence
            .iter()
            .rev()
            .map(|base| match base {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                _ => unreachable!(),
            })
            .collect();
        let r1 = temp.path().join("r1.fq");
        let r2 = temp.path().join("r2.fq");
        for (path, read) in [(&r1, &sequence[..24]), (&r2, &reverse[..24])] {
            std::fs::write(
                path,
                [
                    b"@physical\n".as_slice(),
                    read,
                    b"\n+\n",
                    &vec![b'I'; read.len()],
                    b"\n",
                ]
                .concat(),
            )
            .unwrap();
        }
        let mut reader = InputReader::new(vec![InputSource::paired(1, r1, r2)], 4096).unwrap();
        let batch = reader.next_batch().unwrap().unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new(AdapterProfile::none())
            .interpret(raw)
            .unwrap();
        let evidence = FragmentEvidenceView::new(raw, &interpretation);
        let physical = evidence.physical_overlap().unwrap();
        assert_eq!(
            (
                physical,
                evidence
                    .physical_observations()
                    .find(|(_, _, b)| b.is_some())
                    .unwrap()
                    .0
            ),
            (36, 12)
        );
        for mode in [
            AnalysisMode::Dna,
            AnalysisMode::Meth,
            AnalysisMode::MethDirectional,
            AnalysisMode::MethPbat,
        ] {
            let blocks = physical_search_blocks(evidence, mode);
            assert_eq!(blocks.len(), if mode == AnalysisMode::Meth { 4 } else { 2 });
            for block in blocks {
                assert_eq!(block.first, 0);
                assert_eq!(block.observations.len(), 36);
                assert_eq!(
                    block
                        .observations
                        .iter()
                        .filter(|o| o.r1.is_some() && o.r2.is_some())
                        .count(),
                    12
                );
                let orientation = block.orientation;
                let actual = block.into_route(evidence).bases;
                assert_eq!(
                    actual,
                    if orientation == GenomicOrientation::Forward {
                        sequence.clone()
                    } else {
                        reverse.clone()
                    }
                );
            }
        }
    }
}
