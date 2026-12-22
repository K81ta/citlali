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
#[cfg(feature = "diagnostics")]
mod trace;
#[cfg(test)]
pub(crate) use super::discovery::discover_candidate_windows;
use super::discovery::CandidateWindows;
use periodic::JunctionBackground;
use profiles::{Profiles, Relation, RelationKey};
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

pub(crate) struct Mapper<'a> {
    reference: &'a CanonicalReference,
    policy: WholeFragmentScorePolicy,
    floor: i64,
    profiles: Profiles<'a>,
    memory: MemoryAccount,
    windows: CandidateWindows,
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
        })
    }

    pub(crate) fn map(&mut self) -> Result<MappingResult, MapperError> {
        let mut result = MappingResult::unmapped(self.windows.diagnostics);
        if self.profiles.maximum <= i128::from(self.floor) {
            return Ok(result);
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
        let mut diagnostics = self.windows.diagnostics;
        diagnostics.genomic_candidates = domains.len() as u64
            + (schedule.len().saturating_sub(1) as u64) * (overlap_domains.len() as u64);
        #[cfg(feature = "diagnostics")]
        let (overlaps, relations) = (overlap_domains.len(), schedule.len());
        let reference_windows = refine::ReferenceWindows::new(self, &domains, &overlap_domains)?;
        let windows = reference_windows.windows(&domains, &overlap_domains);
        let mut witness_memory =
            MemoryAccount::new(&self.memory.budget, self.memory.progress_reserve_bytes);
        witness_memory.ensure(
            2 * SearchPolicy::witnesses()
                * (self.profiles.len() * size_of::<Component>() + size_of::<Ranked>())
                + self.profiles.len() * std::mem::size_of::<std::ops::Range<usize>>(),
        )?;
        let mut candidates = Vec::<Ranked>::with_capacity(2 * SearchPolicy::witnesses());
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
            rank_witnesses(&mut candidates);
        }
        drop(windows);
        drop(reference_windows);
        #[cfg(feature = "diagnostics")]
        trace::candidates(&candidates, [domains.len(), overlaps, relations]);
        let Some(selected) = candidates.first() else {
            result.search = diagnostics;
            return Ok(result);
        };
        let second = candidates.get(1).map(|c| c.score);
        let tied = second == Some(selected.score);
        let relation = self.profiles.relation(selected.relation);
        let groups = self.source_groups(&selected.components, &relation);
        witness_memory.ensure(
            2 * SearchPolicy::witnesses()
                * (self.profiles.len() * size_of::<Component>() + size_of::<Ranked>())
                + groups.len() * std::mem::size_of::<std::ops::Range<usize>>(),
        )?;
        result.search = diagnostics;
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
            + 2 * components * std::mem::size_of::<crate::fragment_record::ComponentRawInterval>();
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
        result.component_confidence = self.component_confidence(&candidates, &relation, &groups);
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
