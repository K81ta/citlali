//! Build one search problem per fragment. Raw and shared queries use the
//! same discovery and retain their raw provenance through the selected seeds.
pub(super) mod candidate;
mod meth;
mod sampling;
pub(crate) use candidate::search_space;
pub(super) use sampling::Sampling;

use self::candidate::CandidateWindow;
use super::error::MapperError;
use crate::fragment::{FragmentEvidenceView, ObservedBlock};
use crate::input::ReadRole;
use crate::mapper::align::ComparisonPolicy;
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
        #[cfg(any(test, feature = "diagnostics"))]
        observations: Vec<PhysicalSearchObservation>,
    },
}

struct SearchRoute {
    // The original observations are retained by the input batch. These
    // oriented bases are a temporary selection for discovery only.
    bases: Vec<u8>,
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
            sampling: seed.sampling,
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
    pub(super) sampling: Sampling,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) struct SeedDiagonal {
    raw_role: Option<ReadRole>,
    mate: u8,
    orientation: GenomicOrientation,
    comparison: ComparisonPolicy,
    contig: u64,
    intercept: i128,
}

impl SeedAnchor {
    pub(super) fn diagonal(&self) -> SeedDiagonal {
        SeedDiagonal {
            raw_role: self.raw_role,
            mate: self.mate,
            orientation: self.orientation,
            comparison: self.comparison,
            contig: self.contig_id,
            intercept: match self.orientation {
                GenomicOrientation::Forward => {
                    i128::from(self.support_reference_start) - self.physical.start as i128
                }
                GenomicOrientation::Reverse => {
                    i128::from(self.support_reference_end) + self.physical.start as i128
                }
            },
        }
    }
}

/// Signed diagonal offsets in physical molecule order, one bit per displacement.
#[derive(Clone, Copy, Default)]
pub(super) struct ClipShifts(pub(super) u8);

impl ClipShifts {
    #[cfg(test)]
    pub(super) fn all() -> Self {
        Self(u8::MAX)
    }
    pub(super) const OFFSETS: [i64; 8] = [-4, -3, -2, -1, 1, 2, 3, 4];

    pub(super) fn len(self) -> usize {
        self.0.count_ones() as usize
    }

    pub(super) fn offsets(mut self) -> impl Iterator<Item = isize> {
        std::iter::from_fn(move || {
            if self.0 == 0 {
                return None;
            }
            let bit = self.0.trailing_zeros();
            self.0 &= self.0 - 1;
            Some(Self::OFFSETS[bit as usize] as isize)
        })
    }
}

/// Already checked against the same contig, in the original interpretation.
/// Clip shifts propose continuations without contributing seed evidence.
pub(super) struct Verified(pub(super) [Option<(SeedAnchor, ClipShifts)>; 2]);

impl Verified {
    pub(super) fn len(&self) -> usize {
        self.0.iter().flatten().count()
    }

    pub(super) fn append_to(
        self,
        anchors: &mut Vec<SeedAnchor>,
    ) -> [Option<(SeedDiagonal, ClipShifts)>; 2] {
        // A verified arm supplies a missing diagonal, never extra seed bases.
        // Keep its shifts independent of which seeds survive a later overlap.
        self.0.map(|entry| {
            let (arm, shifts) = entry?;
            let key = arm.diagonal();
            if !anchors.iter().any(|a| a.diagonal() == key) {
                anchors.push(arm);
            }
            (shifts.len() > 0).then_some((key, shifts))
        })
    }
}

pub(crate) struct CandidateWindows {
    pub(super) max_mate_gap: u64,
    pub(super) mode: AnalysisMode,
    pub(super) search_limited: bool,
    pub(super) anchors: Vec<SeedAnchor>,
    pub(super) clip_shifts: [Option<(SeedDiagonal, ClipShifts)>; 2],
    #[cfg(any(test, feature = "diagnostics"))]
    seed_observations: [Vec<bool>; 2],
    _memory: Option<MemoryCredit>,
}

#[cfg(any(test, feature = "diagnostics"))]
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

    pub(super) fn supports(&self, id: crate::mapper::evidence::RawObservationId) -> bool {
        self.seed_observations[id.mate().index()][id.raw_offset()]
    }
}

fn read_lengths(evidence: FragmentEvidenceView<'_, '_>) -> [usize; 2] {
    ReadRole::ALL.map(|role| evidence.read(role).map_or(0, |r| r.sequence().len()))
}

fn retained_bytes(evidence: FragmentEvidenceView<'_, '_>, verified: Option<&Verified>) -> usize {
    retained_bytes_for_raw(
        read_lengths(evidence).into_iter().sum(),
        verified.map_or(0, Verified::len),
    )
}

fn retained_bytes_for_raw(raw_bases: usize, extra: usize) -> usize {
    raw_bases.saturating_add((SearchPolicy::anchors() + extra) * std::mem::size_of::<SeedAnchor>())
}

fn discovery_scratch(
    evidence: FragmentEvidenceView<'_, '_>,
    mode: AnalysisMode,
    max_mate_gap: u64,
) -> usize {
    let raw = evidence.template_observation_count();
    let per_route = evidence.physical_overlap().unwrap_or(raw);
    scratch_for_template(per_route, mode, max_mate_gap)
}

fn scratch_for_template(per_route: usize, mode: AnalysisMode, max_mate_gap: u64) -> usize {
    let symbols = per_route.saturating_mul(if mode == AnalysisMode::Meth { 4 } else { 2 });
    let projection = 3 * std::mem::size_of::<PhysicalSearchObservation>()
        + 2 * std::mem::size_of::<SearchRoute>()
        + std::mem::size_of::<PhysicalBlock>();
    let discover = meth::workspace_bytes(symbols, max_mate_gap);
    discover
        .saturating_add(symbols.saturating_mul(projection))
        .saturating_add(SearchPolicy::anchors() * std::mem::size_of::<CandidateWindow>())
}

/// Bound discovery before interpretation using untrimmed lengths. The
/// scheduler uses this only to choose whether to run an expensive fragment
/// without read-ahead. The mapper still admits its actual interpretation.
pub(crate) fn discovery_bound(raw_bases: usize, mode: AnalysisMode, max_mate_gap: u64) -> usize {
    retained_bytes_for_raw(raw_bases, if mode == AnalysisMode::Dna { 2 } else { 0 })
        .saturating_add(scratch_for_template(raw_bases, mode, max_mate_gap))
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
        mode,
        policy.max_mate_gap,
        None,
        memory,
        progress_reserve_bytes,
    )?;
    discover_candidate_windows_admitted(evidence, reference, indexes, mode, policy, credit, None)
}

pub(super) fn admit_candidate_discovery(
    evidence: FragmentEvidenceView<'_, '_>,
    mode: AnalysisMode,
    max_mate_gap: u64,
    verified: Option<&Verified>,
    memory: &MemoryBudget,
    progress_reserve_bytes: usize,
) -> Result<MemoryCredit, MemoryError> {
    let bytes = retained_bytes(evidence, verified).saturating_add(discovery_scratch(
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

pub(super) fn discover_candidate_windows_admitted(
    evidence: FragmentEvidenceView<'_, '_>,
    reference: &CanonicalReference,
    indexes: &[SearchIndex],
    mode: AnalysisMode,
    policy: SearchPolicy,
    mut credit: MemoryCredit,
    verified: Option<Verified>,
) -> Result<CandidateWindows, MapperError> {
    let retained = credit
        .split_off_bytes(retained_bytes(evidence, verified.as_ref()))
        .expect("discovery reserves the retained windows and transient workspace");
    discover_one(
        evidence,
        reference,
        indexes,
        mode,
        policy,
        Some(retained),
        verified,
    )
}

pub(super) fn oriented_base(raw: u8, reverse: bool) -> u8 {
    match (raw.to_ascii_uppercase(), reverse) {
        (b'A', true) => b'T',
        (b'T', true) => b'A',
        (b'G', true) => b'C',
        (b'C', true) => b'G',
        (base @ (b'A' | b'C' | b'G' | b'T'), false) => base,
        // Candidate comparison uses definite bases. Keep IUPAC likelihoods
        // for refinement, which reads the original observations.
        _ => b'N',
    }
}

fn oriented_search_symbol(raw: u8, reverse: bool, space: SearchSpace) -> Option<u8> {
    space.digit(oriented_base(raw, reverse))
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
        if reverse {
            bases.reverse();
        }
        SearchRoute {
            bases,
            evidence: RouteEvidence::Physical {
                first: self.first,
                #[cfg(any(test, feature = "diagnostics"))]
                observations: self.observations,
            },
            orientation: self.orientation,
            comparison: self.comparison,
        }
    }
}

pub(super) fn discover_one(
    evidence: FragmentEvidenceView<'_, '_>,
    reference: &CanonicalReference,
    indexes: &[SearchIndex],
    mode: AnalysisMode,
    policy: SearchPolicy,
    memory: Option<MemoryCredit>,
    verified: Option<Verified>,
) -> Result<CandidateWindows, MapperError> {
    let mut result = CandidateWindows {
        max_mate_gap: policy.max_mate_gap,
        mode,
        search_limited: false,
        anchors: Vec::new(),
        clip_shifts: [None; 2],
        #[cfg(any(test, feature = "diagnostics"))]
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
                        if reverse {
                            bases.reverse();
                        }
                        routes.push(SearchRoute {
                            bases,
                            evidence: RouteEvidence::Raw(block),
                            orientation,
                            comparison,
                        });
                    }
                }
            }
        }
    }
    let (anchors, search_limited) =
        meth::discover(reference, indexes, &routes, policy.max_mate_gap)?;
    #[cfg(feature = "diagnostics")]
    let (anchors, injected) = inject_truth(evidence, reference, &routes, anchors)?;
    result.search_limited = search_limited;
    // Verified arms bypass word selection, so only the projected vector
    // needs extra capacity. CandidateWindow scratch retains its usual cap.
    result
        .anchors
        .reserve_exact(anchors.len() + verified.as_ref().map_or(0, Verified::len));
    let template = ReadRole::ALL.map(|role| evidence.template_offsets(role).len());
    for seed in anchors {
        let route = &routes[seed.query];
        #[cfg(any(test, feature = "diagnostics"))]
        {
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
        }
        result.anchors.push(route.project(seed, template));
    }
    #[cfg(feature = "diagnostics")]
    let discovered = result.anchors.len();
    if let Some(verified) = verified {
        result.clip_shifts = verified.append_to(&mut result.anchors);
    }
    #[cfg(feature = "diagnostics")]
    crate::diagnostics::anchors(
        result.anchors.iter().map(trace_anchor).collect(),
        injected,
        discovered,
    );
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
        subsampled: a.sampling.marked(),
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
            search_limited: false,
            anchors: Vec::new(),
            clip_shifts: [None; 2],
            seed_observations: read_lengths(evidence).map(|n| vec![false; n]),
            _memory: None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
    use crate::input::{FastqInput, InputReader};

    #[test]
    fn verified_arms_preserve_full_discovery_and_deduplicate_projected_diagonals() {
        let capacity = SearchPolicy::anchors();
        let anchor = |contig_id, start, offset| SeedAnchor {
            physical: offset..offset + 10,
            raw_role: Some(ReadRole::R2),
            mate: 1,
            orientation: GenomicOrientation::Reverse,
            comparison: ComparisonPolicy::Dna,
            contig_id,
            support_reference_start: start,
            support_reference_end: start + 10,
            sampling: Sampling::NONE,
        };
        let mut anchors = Vec::with_capacity(capacity + 2);
        anchors.extend((0..capacity).map(|i| anchor(i as u64, 100, 110)));
        let arm =
            |contig, start, offset| Some((anchor(contig, start, offset), ClipShifts::default()));
        let verified = Verified([arm(0, 101, 110), arm(99, 100, 110)]);
        assert_eq!(
            retained_bytes_for_raw(200, verified.len()),
            200 + anchors.capacity() * size_of::<SeedAnchor>()
        );
        verified.append_to(&mut anchors);
        assert_eq!(anchors.len(), capacity + 2);
        assert_eq!(anchors[0].support_reference_start, 100);
        Verified([arm(0, 90, 120), arm(99, 95, 115)]).append_to(&mut anchors);
        assert_eq!(anchors.len(), capacity + 2);
        assert_eq!(anchors.capacity(), capacity + 2);
    }

    #[test]
    fn search_orientations_treat_ambiguous_bases_as_unknown() {
        for &base in b"NRYSWKMBDHVnryswkmbdhv" {
            for reverse in [false, true] {
                assert_eq!(oriented_base(base, reverse), b'N');
            }
        }
        for (&raw, &reverse) in b"acgt".iter().zip(b"TGCA") {
            assert_eq!(oriented_base(raw, false), raw.to_ascii_uppercase());
            assert_eq!(oriented_base(raw, true), reverse);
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
        let mut reader = InputReader::new(vec![FastqInput::paired(r1, r2)], 4096).unwrap();
        let batch = reader.next_batch().unwrap().unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([
            MateAdapter::Sequence(adapter),
            MateAdapter::Sequence(adapter),
        ])
        .interpret(raw);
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
        let mut reader = InputReader::new(vec![FastqInput::paired(r1, r2)], 4096).unwrap();
        let batch = reader.next_batch().unwrap().unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([MateAdapter::None; 2]).interpret(raw);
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
        let mut reader = InputReader::new(vec![FastqInput::paired(r1, r2)], 4096).unwrap();
        let batch = reader.next_batch().unwrap().unwrap();
        let raw = batch.fragment(0).unwrap();
        let interpretation = FragmentInterpreter::new([MateAdapter::None; 2]).interpret(raw);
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
