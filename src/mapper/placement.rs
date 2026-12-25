//! Finite candidate comparison and fragment-wide physical placement.
use crate::fragment::FragmentEvidenceView;
use crate::input::ReadRole;
use crate::mapper::align::{ComparisonPolicy, UNREACHABLE};
use crate::mapper::error::MapperError;
use crate::mapper::evidence::EvidenceAtom;
#[cfg(test)]
use crate::mapper::model::AnalysisMode;
use crate::mapper::model::GenomicOrientation;
use crate::mapper::policy::SearchPolicy;
use crate::mapper::score::WholeFragmentScorePolicy;
use crate::reference::CanonicalReference;
use crate::runtime::memory::{MemoryAccount, MemoryBudget, MemoryCredit, MemoryError};
#[cfg(test)]
use crate::search::SearchIndex;
use serde::{Deserialize, Serialize};
#[cfg(test)]
use std::collections::BTreeSet;

mod confidence;
mod domain;
mod periodic;
mod profiles;
mod refine;
mod state;
#[cfg(feature = "diagnostics")]
mod trace;
#[cfg(test)]
pub(crate) use super::discovery::discover_candidate_windows;
use super::discovery::CandidateWindows;
use periodic::JunctionBackground;
use profiles::{Profiles, Relation, RelationKey};
pub(crate) use state::is_cpg;
type Cost = i128;

pub(crate) use crate::fragment_record::FragmentRelation;
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub(crate) struct CanonicalSpan {
    pub contig: u64,
    pub start: u64,
    pub end: u64,
    pub orientation: GenomicOrientation,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct PiecePlacement {
    pub span: Option<CanonicalSpan>,
    pub score: i64,
    pub assigned_atoms: Box<[EvidenceAtom]>,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct SegmentPlacement {
    pub comparison: ComparisonPolicy,
    pub pieces: Vec<PiecePlacement>,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Placement {
    /// Nucleotide evidence less gaps and additional-source penalties.
    pub score: i64,
    pub relation: FragmentRelation,
    /// Selected raw physical geometry, used only until owned record capture.
    pub physical_overlap_length: Option<usize>,
    pub segments: Vec<SegmentPlacement>,
}
pub(crate) struct MappingResult {
    pub best: Option<Placement>,
    pub equal_best_distinct_identity: bool,
    pub search_limited: bool,
    pub mapq_evidence: Option<crate::mapper::mapq::MapqEvidence>,
    pub component_confidence: Vec<crate::fragment_record::ComponentConfidence>,
    /// Sources of the best placement that hold only for methylated CpGs.
    pub state_dependent: Vec<bool>,
    pub(crate) _memory: Option<MemoryCredit>,
}
impl MappingResult {
    pub(super) fn unmapped(search_limited: bool) -> Self {
        Self {
            best: None,
            equal_best_distinct_identity: false,
            search_limited,
            mapq_evidence: None,
            component_confidence: Vec::new(),
            state_dependent: Vec::new(),
            _memory: None,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Component {
    first: usize,
    end: usize,
    span: CanonicalSpan,
    comparison: ComparisonPolicy,
    score: i64,
}
impl Component {
    fn fixed_diagonal(&self, upper: Cost, policy: WholeFragmentScorePolicy) -> bool {
        self.end - self.first == (self.span.end - self.span.start) as usize
            && upper - Cost::from(self.score) < 2 * Cost::from(policy.gap_open_cost)
    }
    fn identity(&self) -> (usize, usize, CanonicalSpan, ComparisonPolicy) {
        (self.first, self.end, self.span, self.comparison)
    }
}

/// Ranked witnesses of one interpretation of the fragment ends, with the
/// search that found them.
pub(crate) struct Witnesses {
    ranked: Vec<Ranked>,
    overflow: Overflow,
    search_limited: bool,
    unsolved: Unsolved,
    _memory: MemoryAccount,
}

/// Distinct placements that were left out because the list was full.
#[derive(Clone, Copy, Debug, Default)]
struct Overflow {
    /// Whether some were left out before their refinement, which could have
    /// raised their scores. The last place in the refined list judges them.
    coarse_overflow: bool,
    /// Best score among those that were refined.
    omitted_score: Option<i64>,
}

impl Overflow {
    fn drop_refined(&mut self, best: Option<i64>) {
        self.omitted_score = self.omitted_score.max(best);
    }

    /// Add that of another relation, whose scores lack `support`.
    fn absorb(&mut self, other: Self, support: i64) {
        self.coarse_overflow |= other.coarse_overflow;
        self.drop_refined(other.omitted_score.map(|score| score + support));
    }

    /// Score that those left out can be assumed not to exceed.
    fn bound(&self, candidates: &[Ranked]) -> Option<i64> {
        let last = (candidates.get(SearchPolicy::witnesses() - 1)).or_else(|| candidates.last());
        let coarse_bound = last.filter(|_| self.coarse_overflow).map(|c| c.score);
        self.omitted_score.max(coarse_bound)
    }
}

/// Competitors on domains too weak to be solved. Their exact scores do not
/// matter for the MAPQ, but their existence does.
#[derive(Default)]
struct Unsolved {
    /// Score of the best one that ends on each domain.
    endings: Vec<i64>,
    /// Score of the best one that explains each raw observation by such a
    /// domain. It can share its other sources with the selected placement. Not
    /// truncated, so that every source finds its best competitor.
    explaining: Vec<i64>,
}

impl Unsolved {
    /// Room for so many raw observations and endings.
    fn room(raw_length: usize, endings: usize) -> usize {
        (raw_length + endings) * size_of::<i64>()
    }

    #[cfg(test)]
    fn bytes(&self) -> usize {
        (self.endings.capacity() + self.explaining.capacity()) * size_of::<i64>()
    }

    /// Add those of another relation, whose scores lack `support`.
    fn absorb(&mut self, other: Self, support: i64) {
        self.endings.reserve_exact(other.endings.len());
        self.endings
            .extend(other.endings.iter().map(|score| score + support));
        if self.explaining.is_empty() {
            self.explaining = vec![UNREACHABLE; other.explaining.len()];
        }
        for (mine, theirs) in self.explaining.iter_mut().zip(other.explaining) {
            if theirs > UNREACHABLE {
                *mine = (*mine).max(theirs + support);
            }
        }
    }
}

impl Witnesses {
    /// Dropped competitors never displace a solved one, which can be the only
    /// competitor of an earlier source.
    fn rank(&mut self, mapper: &Mapper<'_>) {
        debug_assert!(witness_bytes(&self.ranked) <= mapper.witness_bytes());
        self.overflow
            .drop_refined(mapper.rank_witnesses(&mut self.ranked));
        let endings = &mut self.unsolved.endings;
        endings.sort_unstable_by_key(|&score| std::cmp::Reverse(score));
        endings.truncate(SearchPolicy::witnesses());
    }

    /// Score below which another relation adds nothing to the best witnesses,
    /// counting those that were not solved.
    fn least(&self) -> Option<i64> {
        let ranked = self.ranked.iter().map(|w| w.score);
        let mut scores: Vec<_> = ranked
            .chain(self.unsolved.endings.iter().copied())
            .collect();
        scores.sort_unstable_by_key(|&score| std::cmp::Reverse(score));
        scores.get(SearchPolicy::witnesses() - 1).copied()
    }
}

/// A raw overlap whose placement was questioned. Its witnesses compete with
/// those of the separated mates.
pub(crate) struct Incumbent {
    relation: RelationKey,
    windows: CandidateWindows,
    found: Witnesses,
}

pub(crate) struct Mapper<'a> {
    reference: &'a CanonicalReference,
    policy: WholeFragmentScorePolicy,
    floor: i64,
    profiles: Profiles<'a>,
    memory: MemoryAccount,
    windows: CandidateWindows,
    incumbent: Option<Incumbent>,
    /// Whether the search is limited, or may be compared with one that is.
    limited: bool,
}
impl Incumbent {
    pub(crate) fn limited(&self) -> bool {
        self.found.search_limited
    }
}

/// Aligned bases that only one mate has read, from which they support the
/// position of this mate apart from the overlap. Unrelated converted bases
/// match this far without a mismatch in about 1 of 110,000 cases. With a
/// mismatch, the score questions the overlap.
const OWN_BASES: usize = 12;

impl<'a> Mapper<'a> {
    pub(crate) fn new(
        windows: CandidateWindows,
        evidence: FragmentEvidenceView<'a, 'a>,
        reference: &'a CanonicalReference,
        policy: WholeFragmentScorePolicy,
        floor: i64,
        budget: &MemoryBudget,
        reserve: usize,
    ) -> Result<Self, MapperError> {
        let mut memory = MemoryAccount::new(budget, reserve);
        memory.ensure(Profiles::workspace_bytes(
            evidence.template_observation_count(),
        ))?;
        Ok(Self {
            limited: windows.search_limited,
            reference,
            policy,
            floor,
            profiles: Profiles::new(evidence),
            memory,
            windows,
            incumbent: None,
        })
    }

    #[cfg(test)]
    pub(crate) fn map(&mut self) -> Result<MappingResult, MapperError> {
        let found = self.search()?;
        self.conclude(found, &std::env::temp_dir())
    }

    /// Allow for the limits of another search of the same reads. The final
    /// MAPQ can depend on them.
    pub(crate) fn expect_limit(&mut self) {
        self.limited = true;
    }

    /// Whether the exact score of a competitor no longer changes the MAPQ.
    fn negligible(&self, best: i64, competing: i64) -> bool {
        let margin = crate::mapper::mapq::margin_phred(best, competing);
        crate::mapper::mapq::negligible(margin, self.limited)
    }

    /// Whether a complete, ungapped and well separated single source leaves
    /// no reason to doubt the physical relation that was searched.
    pub(crate) fn settled(&self, found: &Witnesses) -> bool {
        let Some(best) = found.ranked.first() else {
            return false;
        };
        let [c] = best.components.as_slice() else {
            return false;
        };
        let relation = self.profiles.relation(best.relation);
        let margin = found
            .ranked
            .get(1)
            .map(|second| crate::mapper::mapq::margin_phred(best.score, second.score));
        self.settled_end(&relation, c, ReadRole::R1, 0..c.first)
            && self.settled_end(&relation, c, ReadRole::R2, c.end..relation.length)
            && (c.end - c.first) as u64 == c.span.end - c.span.start
            && margin
                .is_none_or(|m| m >= i128::from(crate::mapper::mapq::MIN_CORRESPONDENCE_QUALITY))
            && self.shortfall(&relation, c) < Cost::from(self.policy.substitution_cost)
    }

    /// Whether the end of the fragment that belongs to a mate leaves no reason
    /// to doubt the overlap. Unaligned bases are one only if the mate has read
    /// bases that the other has not, and too few of these are aligned.
    fn settled_end(
        &self,
        relation: &Relation,
        c: &Component,
        mate: ReadRole,
        mut unaligned: std::ops::Range<usize>,
    ) -> bool {
        let own = |&q: &usize| {
            self.profiles.retained(relation, q)
                && (self.profiles.atom(relation, q).observations()).all(|raw| raw.mate() == mate)
        };
        unaligned.all(|q| !self.profiles.retained(relation, q))
            || (c.first..c.end).filter(own).count() >= OWN_BASES
            || !(0..relation.length).any(|q| own(&q))
    }

    /// Score a source lacks to a perfect match of its reads, on its own
    /// strand and chemistry.
    fn shortfall(&self, relation: &Relation, c: &Component) -> Cost {
        let bases = b"ACGTN".map(crate::mapper::alignment_semantics::prepare_reference_base);
        let upper: Cost = (c.first..c.end)
            .map(|q| {
                let likelihoods = self.profiles.genomic_likelihoods(
                    relation,
                    q,
                    c.span.orientation,
                    c.comparison,
                );
                bases
                    .iter()
                    .map(|b| b.score(likelihoods, c.comparison, self.policy.substitution_cost))
                    .max()
                    .map_or(0, Cost::from)
            })
            .sum();
        upper - Cost::from(c.score)
    }

    /// Keep what a questioned overlap needs to compete, and release the
    /// working storage before the separated mates are searched.
    pub(crate) fn question(self, mut found: Witnesses) -> Result<Incumbent, MapperError> {
        for witness in &mut found.ranked {
            witness.components.shrink_to_fit();
        }
        found.ranked.shrink_to_fit();
        found.unsolved.endings.shrink_to_fit();
        let components: usize = found.ranked.iter().map(|w| w.components.len()).sum();
        // Retain room for the unsolved competitors even if none remain:
        // pruning a domain must not require a larger reservation.
        let bytes = found.ranked.len() * size_of::<Ranked>()
            + components * size_of::<Component>()
            + Unsolved::room(self.profiles.raw_length(), SearchPolicy::witnesses());
        found._memory.ensure(bytes)?;
        Ok(Incumbent {
            relation: self.profiles.basic_key(),
            windows: self.windows,
            found,
        })
    }

    /// Compare a questioned overlap with the relations this mapper found for
    /// the same two reads, under one score and with all witnesses retained.
    pub(crate) fn compete(
        &mut self,
        found: &mut Witnesses,
        mut incumbent: Incumbent,
    ) -> Result<(), MapperError> {
        let unsolved = std::mem::take(&mut incumbent.found.unsolved);
        found._memory.ensure(self.witness_bytes())?;
        found.ranked.append(&mut incumbent.found.ranked);
        found.overflow.absorb(incumbent.found.overflow, 0);
        found.unsolved.absorb(unsolved, 0);
        found.rank(self);
        found.search_limited |= incumbent.found.search_limited;
        self.windows.adopt_seeds(&incumbent.windows);
        self.incumbent = Some(incumbent);
        Ok(())
    }

    /// The questioned overlap, if it is the selected relation after all. Its
    /// two mates were searched as one sequence, so that search decides what
    /// is known about it. A search of either mate alone says less.
    fn confirmed_overlap(&self, selected: RelationKey) -> Option<&Incumbent> {
        self.incumbent
            .as_ref()
            .filter(|overlap| overlap.relation == selected)
    }

    /// Room for the retained witnesses and as many new ones, and for the
    /// competitors that were left out. The few witnesses beyond the limit fit
    /// too: a source needs several bases to pay for its junction, so no witness
    /// comes near one component for each observation.
    fn witness_bytes(&self) -> usize {
        2 * SearchPolicy::witnesses()
            * (self.profiles.len() * size_of::<Component>() + size_of::<Ranked>())
    }

    /// Whether the witnesses leave room to join two sets of competitors that
    /// were left out. A change of source costs more than two observations can
    /// earn, so the witnesses fill at most half of their room.
    fn has_room_for_unsolved(&self, domains: usize) -> bool {
        let endings = domains.max(SearchPolicy::witnesses());
        4 * Unsolved::room(self.profiles.raw_length(), endings) <= self.witness_bytes() / 2
    }

    pub(crate) fn search(&mut self) -> Result<Witnesses, MapperError> {
        let mut found = Witnesses {
            ranked: Vec::new(),
            overflow: Overflow::default(),
            search_limited: self.windows.search_limited,
            unsolved: Unsolved::default(),
            _memory: MemoryAccount::new(&self.memory.budget, self.memory.progress_reserve_bytes),
        };
        if self.profiles.maximum <= i128::from(self.floor) {
            return Ok(found);
        }
        let allowance = (self.profiles.maximum - Cost::from(self.floor)).max(0);
        let drift = (allowance / Cost::from(self.policy.gap_extend_cost)) as usize;
        let mut geometry_memory =
            MemoryAccount::new(&self.memory.budget, self.memory.progress_reserve_bytes);
        let basic_key = self.profiles.basic_key();
        let geometry_bytes = domain::geometry_bytes(&self.windows, &self.profiles)
            .saturating_add(3 * self.windows.anchors.len() * std::mem::size_of::<domain::Domain>());
        geometry_memory.ensure(geometry_bytes)?;
        let domains = domain::discover(&self.windows, &self.profiles, self.reference, drift);
        let schedule = domain::relation_schedule(&self.windows, &self.profiles, drift);
        let overlap_domains = if schedule.len() > 1 {
            domain::overlap(&domains)
        } else {
            Vec::new()
        };
        #[cfg(feature = "diagnostics")]
        let (overlaps, relations) = (overlap_domains.len(), schedule.len());
        let reference_windows = refine::ReferenceWindows::new(self, &domains, &overlap_domains)?;
        let windows = reference_windows.windows(&domains, &overlap_domains);
        found._memory.ensure(
            self.witness_bytes()
                + self.profiles.len() * std::mem::size_of::<std::ops::Range<usize>>(),
        )?;
        found.ranked.reserve(2 * SearchPolicy::witnesses());
        for (upper, key) in schedule {
            // An overlap has its own raw-to-physical correspondence. Even a
            // relation that cannot win can supply the closest competitor.
            // The schedule is ordered by decreasing raw emission bound.
            if upper <= Cost::from(self.floor)
                || found.least().is_some_and(|score| upper < Cost::from(score))
            {
                break;
            }
            let prepared = refine::PreparedRelation::new(self, key, &windows)?;
            if prepared.interior_upper <= Cost::from(self.floor) {
                continue;
            }
            let active = if key == basic_key {
                &windows.basic
            } else {
                &windows.overlap
            };
            let support = prepared.physical_support;
            let refine::Solution {
                paths,
                overflow,
                unsolved,
            } = refine::solve_witnesses(self, &prepared, active)?;
            // The reporting floor decides whether this physical
            // configuration can win. Keep weaker competing identities
            // in its margin even if they would not be reportable alone.
            if paths.first().is_some_and(|p| p.score > self.floor) {
                found.ranked.extend(paths.into_iter().map(|mut p| {
                    p.score += support;
                    p
                }));
                found.overflow.absorb(overflow, support);
                found.unsolved.absorb(unsolved, support);
            }
            found.rank(self);
        }
        drop(windows);
        drop(reference_windows);
        #[cfg(feature = "diagnostics")]
        crate::diagnostics::searched([domains.len(), overlaps, relations]);
        Ok(found)
    }

    pub(crate) fn conclude(
        &mut self,
        found: Witnesses,
        scratch_dir: &std::path::Path,
    ) -> Result<MappingResult, MapperError> {
        let Witnesses {
            ranked: candidates,
            overflow,
            search_limited,
            unsolved,
            _memory: mut witness_memory,
        } = found;
        let mut result = MappingResult::unmapped(search_limited);
        #[cfg(feature = "diagnostics")]
        self.trace_candidates(&candidates);
        let Some(selected) = candidates.first() else {
            return Ok(result);
        };
        if let Some(overlap) = self.confirmed_overlap(selected.relation) {
            result.search_limited = overlap.found.search_limited;
        }
        let second = candidates
            .get(1)
            .map(|c| c.score)
            .max(unsolved.endings.first().copied());
        let tied = second == Some(selected.score);
        let relation = self.profiles.relation(selected.relation);
        let groups = self.source_groups(&selected.components, &relation);
        witness_memory.ensure(
            self.witness_bytes() + groups.len() * std::mem::size_of::<std::ops::Range<usize>>(),
        )?;
        result.equal_best_distinct_identity = tied;
        let key = selected.relation;
        let mut features = crate::mapper::mapq::MapqEvidence::new(selected.score, second);
        features.observed_competitors = candidates.len().saturating_sub(1) as u64;
        features.equal_best_candidates = candidates
            .iter()
            .take_while(|c| c.score == selected.score)
            .count() as u64;
        features.physical_atoms = relation.length as u64;
        features.genomic_sources = 0;
        let atoms = relation.length;
        let components = selected.components.len();
        let sources = groups.len();
        let pieces = 3 * components + 2 * sources;
        let output_bytes = sources * std::mem::size_of::<SegmentPlacement>()
            + pieces * std::mem::size_of::<PiecePlacement>()
            + atoms * std::mem::size_of::<EvidenceAtom>()
            + sources * std::mem::size_of::<crate::fragment_record::ComponentConfidence>()
            + components * std::mem::size_of::<crate::fragment_record::ComponentAssignmentPiece>()
            + 2 * components * std::mem::size_of::<crate::fragment_record::ComponentRawInterval>()
            + sources * std::mem::size_of::<bool>();
        result._memory = self
            .memory
            .budget
            .try_acquire_now(output_bytes, self.memory.progress_reserve_bytes)?;
        if result._memory.is_none() {
            return Err(MemoryError::MemoryUnavailable {
                requested_bytes: output_bytes,
                reserved_progress_bytes: self.memory.progress_reserve_bytes,
                current_bytes: self.memory.budget.snapshot().current_bytes,
                limit_bytes: self.memory.budget.limit_bytes(),
            }
            .into());
        }
        let mut output_scratch =
            MemoryAccount::new(&self.memory.budget, self.memory.progress_reserve_bytes);
        output_scratch.ensure(
            atoms * (std::mem::size_of::<EvidenceAtom>() + std::mem::size_of::<(usize, i64)>())
                + (components
                    + candidates
                        .iter()
                        .map(|candidate| candidate.components.len())
                        .max()
                        .unwrap_or(0))
                    * std::mem::size_of::<std::ops::Range<usize>>()
                + sources * std::mem::size_of::<bool>(),
        )?;
        let mut segments = Vec::with_capacity(sources);
        let mut cursor = 0;
        features.genomic_sources = sources as u64;
        for group in &groups {
            let mut pieces = Vec::with_capacity(3 * group.len() + 2);
            for component in &selected.components[group.clone()] {
                self.insertions(&relation, cursor, component.first, &mut pieces);
                pieces.push(PiecePlacement {
                    span: Some(component.span),
                    score: component.score,
                    assigned_atoms: (component.first..component.end)
                        .map(|q| self.profiles.atom(&relation, q))
                        .collect(),
                });
                cursor = component.end;
            }
            segments.push(SegmentPlacement {
                comparison: selected.components[group.start].comparison,
                pieces,
            });
        }
        self.insertions(
            &relation,
            cursor,
            relation.length,
            &mut segments.last_mut().expect("nonempty placement").pieces,
        );
        features.seed_supported_atoms = (0..relation.length)
            .filter(|&q| self.profiles.seed_supported(&self.windows, &relation, q))
            .count() as u64;
        result.component_confidence = self.component_confidence(
            &candidates,
            overflow,
            &relation,
            &groups,
            result.search_limited,
        );
        for (group, source) in groups.iter().zip(&mut result.component_confidence) {
            let competitor = (selected.components[group.clone()].iter())
                .flat_map(|c| c.first..c.end)
                .flat_map(|q| self.profiles.raw_indices(&relation, q))
                .filter_map(|raw| unsolved.explaining.get(raw).copied())
                .max()
                .filter(|&score| score > UNREACHABLE);
            if let Some(score) = competitor {
                source.evidence.placement.bound_competitor(score);
            }
        }
        result.state_dependent = self.state_dependent(
            &candidates,
            &relation,
            &groups,
            result.search_limited,
            scratch_dir,
        )?;
        #[cfg(feature = "diagnostics")]
        self.trace_components(
            &result.component_confidence,
            &candidates[0],
            &relation,
            &groups,
        );
        features.unresolved_competitor = result
            .component_confidence
            .iter()
            .any(|component| component.evidence.placement.unresolved_competitor);
        result.mapq_evidence = Some(features);
        result.best = Some(Placement {
            score: selected.score,
            relation: relation.key,
            physical_overlap_length: match key {
                RelationKey::Overlap {
                    raw_fragment_length,
                } => Some(raw_fragment_length),
                _ => None,
            },
            segments,
        });
        Ok(result)
    }

    fn insertions(
        &self,
        relation: &Relation,
        first: usize,
        end: usize,
        pieces: &mut Vec<PiecePlacement>,
    ) {
        let cut = relation.boundary.filter(|&b| first < b && b < end);
        let mut start = first;
        for stop in cut.into_iter().chain([end]) {
            if start < stop {
                pieces.push(PiecePlacement {
                    span: None,
                    // Its contribution was scored when the placement was
                    // selected; there is no aligned span to reconstruct.
                    score: 0,
                    assigned_atoms: (start..stop)
                        .map(|q| self.profiles.atom(relation, q))
                        .collect(),
                });
            }
            start = stop;
        }
    }
}

#[cfg(test)]
mod oracle;
#[cfg(test)]
mod truth;

#[derive(Clone)]
struct Ranked {
    score: i64,
    relation: RelationKey,
    components: Vec<Component>,
}
impl Ranked {
    fn cmp_identity(&self, other: &Self) -> std::cmp::Ordering {
        self.relation.cmp(&other.relation).then_with(|| {
            self.components
                .iter()
                .map(Component::identity)
                .cmp(other.components.iter().map(Component::identity))
        })
    }
}
fn witness_bytes(ranked: &[Ranked]) -> usize {
    let components: usize = ranked.iter().map(|w| w.components.len()).sum();
    size_of_val(ranked) + components * size_of::<Component>()
}

impl Mapper<'_> {
    /// Keep the best distinct candidates. If copies of one source fill the
    /// list, another source of the best placement may have no competitor in
    /// it, so the best candidate that changes such a source is kept as well.
    /// Returns the best score among those left out.
    fn rank_witnesses(&self, candidates: &mut Vec<Ranked>) -> Option<i64> {
        candidates.sort_unstable_by(|a, b| a.cmp_identity(b).then_with(|| b.score.cmp(&a.score)));
        candidates.dedup_by(|a, b| a.cmp_identity(b).is_eq());
        candidates.sort_unstable_by(|a, b| b.score.cmp(&a.score).then_with(|| a.cmp_identity(b)));
        let limit = SearchPolicy::witnesses();
        if candidates.len() <= limit {
            return None;
        }
        let best = &candidates[0];
        let relation = self.profiles.relation(best.relation);
        let changes: Vec<_> = (self.source_groups(&best.components, &relation).into_iter())
            .filter_map(|group| {
                let source = &best.components[group];
                (candidates.iter()).position(|c| !self.keeps_source(&relation, source, c))
            })
            .collect();
        let mut omitted = None;
        let mut index = 0;
        candidates.retain(|c| {
            let kept = index < limit || changes.contains(&index);
            if !kept {
                omitted = omitted.max(Some(c.score));
            }
            index += 1;
            kept
        });
        omitted
    }

    /// Whether another placement has the same source with the same bases.
    fn keeps_source(&self, relation: &Relation, source: &[Component], other: &Ranked) -> bool {
        // Most changed sources need no grouping.
        if !other.components.iter().any(|c| c.span == source[0].span) {
            return false;
        }
        let competing = self.profiles.relation(other.relation);
        self.source_groups(&other.components, &competing)
            .into_iter()
            .any(|group| {
                confidence::same_source_assignment(
                    &self.profiles,
                    relation,
                    source,
                    &competing,
                    &other.components[group],
                )
            })
    }

    fn source_groups(
        &self,
        components: &[Component],
        relation: &Relation,
    ) -> Vec<std::ops::Range<usize>> {
        let mut groups = Vec::<std::ops::Range<usize>>::with_capacity(components.len());
        for (index, component) in components.iter().enumerate() {
            if index > 0
                && refine::same_separated_source(
                    &components[index - 1],
                    component,
                    relation,
                    self.windows.max_mate_gap,
                )
            {
                groups.last_mut().unwrap().end = index + 1;
            } else {
                groups.push(index..index + 1);
            }
        }
        groups
    }
}
fn mate_range(r: &Relation, mate: u8) -> std::ops::Range<usize> {
    match r.boundary {
        Some(b) if mate == 0 => 0..b,
        Some(b) => b..r.length,
        None => 0..r.length,
    }
}
