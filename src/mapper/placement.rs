//! Finite candidate comparison and fragment-wide physical placement.
use crate::fragment::FragmentEvidenceView;
use crate::input::ReadRole;
use crate::mapper::align::ComparisonPolicy;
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
use super::discovery::{CandidateWindows, Search};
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
    pub search: crate::mapper::mapq::SearchDiagnostics,
    pub mapq_evidence: Option<crate::mapper::mapq::MapqEvidence>,
    pub component_confidence: Vec<crate::fragment_record::ComponentConfidence>,
    /// Sources of the best placement that hold only for methylated CpGs.
    pub state_dependent: Vec<bool>,
    pub(crate) _memory: Option<MemoryCredit>,
}
impl MappingResult {
    pub(super) fn unmapped(search: crate::mapper::mapq::SearchDiagnostics) -> Self {
        Self {
            best: None,
            equal_best_distinct_identity: false,
            search,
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
    diagnostics: crate::mapper::mapq::SearchDiagnostics,
    _memory: MemoryAccount,
}

impl Witnesses {
    /// Keep no more than the ranked witnesses.
    fn compact(&mut self) -> Result<(), MapperError> {
        for witness in &mut self.ranked {
            witness.components.shrink_to_fit();
        }
        self.ranked.shrink_to_fit();
        let components: usize = self.ranked.iter().map(|w| w.components.len()).sum();
        self._memory.ensure(
            self.ranked.len() * size_of::<Ranked>() + components * size_of::<Component>(),
        )?;
        Ok(())
    }
}

/// Placements of the separated mates that challenged an overlap, kept for the
/// complete search of the same mates, which may miss them.
pub(crate) struct Challengers {
    windows: CandidateWindows,
    found: Witnesses,
}

/// A raw overlap whose placement was questioned. Its witnesses compete with
/// those of the separated mates.
pub(crate) struct Incumbent {
    relation: RelationKey,
    windows: CandidateWindows,
    found: Witnesses,
}

impl Incumbent {
    /// The search for separated mates that challenge this overlap.
    pub(crate) fn challenge<'b>(&'b self, overlap: FragmentEvidenceView<'b, 'b>) -> Search<'b> {
        Search::Challenge {
            overlap,
            windows: &self.windows,
        }
    }

    /// Whether every other relation stays clearly behind, in a search for a
    /// challenge that was not cut off.
    pub(crate) fn holds_against(&self, found: &Witnesses) -> bool {
        let behind = |best: i64, other: i64| {
            let margin = crate::mapper::mapq::margin_phred(best, other);
            self.found.diagnostics.sufficient(margin)
        };
        !found.diagnostics.anchor_budget_reached
            && self.found.ranked.first().is_some_and(|best| {
                found
                    .ranked
                    .iter()
                    .all(|w| w.relation == self.relation || behind(best.score, w.score))
            })
    }
}

fn clearly_ahead(best: i64, other: i64) -> bool {
    crate::mapper::mapq::margin_phred(best, other)
        >= i128::from(crate::mapper::mapq::MIN_CORRESPONDENCE_QUALITY)
}

/// Clipped bases at each end, and the shortfall in substitutions, up to which
/// a raw overlap needs only a search for a challenge.
const PROBABLE_CLIP: usize = 12;
const PROBABLE_SUBSTITUTIONS: u64 = 3;

pub(crate) struct Mapper<'a> {
    reference: &'a CanonicalReference,
    policy: WholeFragmentScorePolicy,
    floor: i64,
    profiles: Profiles<'a>,
    memory: MemoryAccount,
    windows: CandidateWindows,
    incumbent: Option<Incumbent>,
}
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
        self.conclude(found)
    }

    /// Whether a complete, ungapped and well separated single source leaves
    /// no reason to doubt the physical relation that was searched.
    pub(crate) fn settled(&self, found: &Witnesses) -> bool {
        self.settled_within(found, 0, 1)
    }

    /// The same with a few clipped bases and substitutions. The relation is
    /// then probable, but a separated placement may still explain more.
    pub(crate) fn nearly_settled(&self, found: &Witnesses) -> bool {
        self.settled_within(found, PROBABLE_CLIP, PROBABLE_SUBSTITUTIONS)
    }

    fn settled_within(&self, found: &Witnesses, clip: usize, substitutions: u64) -> bool {
        let Some(best) = found.ranked.first() else {
            return false;
        };
        let [c] = best.components.as_slice() else {
            return false;
        };
        let relation = self.profiles.relation(best.relation);
        [0..c.first, c.end..relation.length].into_iter().all(|end| {
            end.filter(|&q| self.profiles.retained(&relation, q))
                .count()
                <= clip
        }) && (c.end - c.first) as u64 == c.span.end - c.span.start
            && found
                .ranked
                .get(1)
                .is_none_or(|second| clearly_ahead(best.score, second.score))
            && self.shortfall(&relation, c)
                < Cost::from(substitutions * self.policy.substitution_cost)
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
        found.compact()?;
        Ok(Incumbent {
            relation: self.profiles.basic_key(),
            windows: self.windows,
            found,
        })
    }

    /// Keep what the search for a challenge found, and release its working
    /// storage before the same mates are searched completely.
    pub(crate) fn challengers(self, mut found: Witnesses) -> Result<Challengers, MapperError> {
        found.compact()?;
        let mut windows = self.windows;
        windows.release_anchors();
        Ok(Challengers { windows, found })
    }

    /// Add the challengers to the witnesses of the complete search. What that
    /// search left unexamined still follows from its own, larger limits.
    pub(crate) fn admit_challengers(
        &mut self,
        found: &mut Witnesses,
        mut challengers: Challengers,
    ) -> Result<(), MapperError> {
        found._memory.ensure(self.witness_bytes())?;
        found.ranked.append(&mut challengers.found.ranked);
        rank_witnesses(&mut found.ranked);
        self.windows.adopt_seeds(&challengers.windows);
        Ok(())
    }

    /// Compare a questioned overlap with the relations this mapper found for
    /// the same two reads, under one score and with all witnesses retained.
    pub(crate) fn compete(
        &mut self,
        found: &mut Witnesses,
        mut incumbent: Incumbent,
    ) -> Result<(), MapperError> {
        found._memory.ensure(self.witness_bytes())?;
        found.ranked.append(&mut incumbent.found.ranked);
        rank_witnesses(&mut found.ranked);
        found.diagnostics.absorb(incumbent.found.diagnostics);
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

    /// Room for the retained witnesses and as many new ones.
    fn witness_bytes(&self) -> usize {
        2 * SearchPolicy::witnesses()
            * (self.profiles.len() * size_of::<Component>() + size_of::<Ranked>())
    }

    pub(crate) fn search(&mut self) -> Result<Witnesses, MapperError> {
        let mut found = Witnesses {
            ranked: Vec::new(),
            diagnostics: self.windows.diagnostics,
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
        found.diagnostics.genomic_candidates = domains.len() as u64
            + (schedule.len().saturating_sub(1) as u64) * (overlap_domains.len() as u64);
        #[cfg(feature = "diagnostics")]
        let (overlaps, relations) = (overlap_domains.len(), schedule.len());
        let reference_windows = refine::ReferenceWindows::new(self, &domains, &overlap_domains)?;
        let windows = reference_windows.windows(&domains, &overlap_domains);
        found._memory.ensure(
            self.witness_bytes()
                + self.profiles.len() * std::mem::size_of::<std::ops::Range<usize>>(),
        )?;
        let candidates = &mut found.ranked;
        candidates.reserve(2 * SearchPolicy::witnesses());
        for (upper, key) in schedule {
            // An overlap has its own raw-to-physical correspondence. Even a
            // relation that cannot win can supply the closest competitor.
            // The schedule is ordered by decreasing raw emission bound.
            if upper <= Cost::from(self.floor)
                || (candidates.len() == SearchPolicy::witnesses()
                    && upper < Cost::from(candidates.last().unwrap().score))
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
            let paths = refine::solve_witnesses(self, &prepared, active)?;
            // The reporting floor decides whether this physical
            // configuration can win. Keep weaker competing identities
            // in its margin even if they would not be reportable alone.
            if paths.first().is_some_and(|p| p.score > self.floor) {
                candidates.extend(paths.into_iter().map(|mut p| {
                    p.score += prepared.physical_support;
                    p
                }));
            }
            rank_witnesses(candidates);
        }
        drop(windows);
        drop(reference_windows);
        #[cfg(feature = "diagnostics")]
        crate::diagnostics::searched([domains.len(), overlaps, relations]);
        Ok(found)
    }

    pub(crate) fn conclude(&mut self, found: Witnesses) -> Result<MappingResult, MapperError> {
        let Witnesses {
            ranked: candidates,
            diagnostics,
            _memory: mut witness_memory,
        } = found;
        let mut result = MappingResult::unmapped(diagnostics);
        #[cfg(feature = "diagnostics")]
        trace::candidates(&candidates);
        let Some(selected) = candidates.first() else {
            return Ok(result);
        };
        if let Some(overlap) = self.confirmed_overlap(selected.relation) {
            result.search.limit_as(&overlap.found.diagnostics);
        }
        let second = candidates.get(1).map(|c| c.score);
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
        let largest_junction = selected
            .components
            .windows(2)
            .filter(|pair| relation.observed_junction(pair[0].end, pair[1].first))
            .map(|pair| pair[1].first - pair[0].end)
            .max()
            .unwrap_or(0);
        output_scratch.ensure(
            atoms * (std::mem::size_of::<EvidenceAtom>() + std::mem::size_of::<(usize, i64)>())
                + (components
                    + candidates
                        .iter()
                        .map(|candidate| candidate.components.len())
                        .max()
                        .unwrap_or(0))
                    * std::mem::size_of::<std::ops::Range<usize>>()
                + sources * std::mem::size_of::<bool>()
                + JunctionBackground::workspace_bytes(self.floor, largest_junction),
        )?;
        let mut segments = Vec::with_capacity(sources);
        let mut cursor = 0;
        features.genomic_sources = sources as u64;
        for group in &groups {
            let mut pieces = Vec::with_capacity(3 * group.len() + 2);
            for component in &selected.components[group.clone()] {
                self.insertions(
                    &relation,
                    cursor,
                    component.first,
                    component.comparison,
                    &mut pieces,
                );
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
            selected.components.last().unwrap().comparison,
            &mut segments.last_mut().expect("nonempty placement").pieces,
        );
        features.seed_supported_atoms = (0..relation.length)
            .filter(|&q| self.profiles.seed_supported(&self.windows, &relation, q))
            .count() as u64;
        result.component_confidence =
            self.component_confidence(&candidates, &relation, &groups, result.search);
        result.state_dependent =
            self.state_dependent(&candidates, &relation, &groups, result.search)?;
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
        comparison: ComparisonPolicy,
        pieces: &mut Vec<PiecePlacement>,
    ) {
        let cut = relation.boundary.filter(|&b| first < b && b < end);
        let observed_join = relation.observed_junction(first, end);
        let mut start = first;
        for stop in cut.into_iter().chain([end]) {
            if start < stop {
                pieces.push(PiecePlacement {
                    span: None,
                    score: if observed_join {
                        JunctionBackground::new(self, relation, start..stop, comparison)
                            .gain(start, stop)
                    } else {
                        -self.policy.clip_cost(stop - start)
                    },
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
fn rank_witnesses(candidates: &mut Vec<Ranked>) {
    candidates.sort_unstable_by(|a, b| a.cmp_identity(b).then_with(|| b.score.cmp(&a.score)));
    candidates.dedup_by(|a, b| a.cmp_identity(b).is_eq());
    candidates.sort_unstable_by(|a, b| b.score.cmp(&a.score).then_with(|| a.cmp_identity(b)));
    candidates.truncate(SearchPolicy::witnesses());
}

impl Mapper<'_> {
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
