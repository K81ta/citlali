//! Finite candidate comparison and fragment-wide physical placement.
use crate::fragment::FragmentEvidenceView;
use crate::input::ReadRole;
use crate::mapper::align::{ComparisonPolicy, UNREACHABLE};
use crate::mapper::error::MapperError;
use crate::mapper::evidence::EvidenceAtom;
use crate::mapper::finalizer::{FinalizerScratch, SelectedPaths};
#[cfg(test)]
use crate::mapper::model::AnalysisMode;
use crate::mapper::model::GenomicOrientation;
use crate::mapper::policy::SearchPolicy;
use crate::mapper::score::WholeFragmentScorePolicy;
use crate::reference::CanonicalReference;
use crate::runtime::memory::{vec_bytes, MemoryAccount, MemoryBudget, MemoryCredit, MemoryError};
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
use profiles::{Profiles, Relation, RelationKey};
type Cost = i64;

pub(crate) use crate::mapper::model::FragmentRelation;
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
    pub component_confidence: Vec<crate::mapper::mapq::ComponentConfidence>,
    /// Sources whose placement depends on retained cytosines.
    pub state_dependent: Vec<bool>,
    /// Additional coordinate restriction for dependent sources only.
    pub state_shared: Vec<Vec<std::ops::Range<u64>>>,
    pub(super) paths: SelectedPaths,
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
            state_shared: Vec::new(),
            paths: SelectedPaths::default(),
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
            && upper.saturating_sub(self.score) < 2 * policy.gap_open_cost as i64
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

/// Distinct placements that were left out because the list was full, or that
/// were never searched because it would have been.
///
/// A source keeps a shared interval beside them only if none that is close can
/// change its bases. This is known relative to the sources of one placement:
/// the leader of the list from which they were dropped.
#[derive(Clone, Copy, Debug, Default)]
struct Overflow {
    /// Some were dropped before their refinement, and could change any source.
    coarse_all: bool,
    /// The sources of the leader that others dropped before their refinement
    /// could change, by index.
    coarse_changed: u64,
    /// Best score among those that were not compared with the leader.
    unchecked_score: Option<i64>,
    /// Best score among those that were. The best placement that changes a
    /// base of a source of the leader is always kept, so these change a source
    /// only if one that was kept does so with at least the same score.
    checked_score: Option<i64>,
}

impl Overflow {
    /// Whether some were dropped before their refinement, which could have
    /// raised their scores. The last place of their refined list judges them.
    fn coarse_overflow(&self) -> bool {
        self.coarse_all || self.coarse_changed != 0
    }

    fn drop_checked(&mut self, best: Option<i64>) {
        self.checked_score = self.checked_score.max(best);
    }

    fn drop_unchecked(&mut self, score: i64) {
        self.unchecked_score = self.unchecked_score.max(Some(score));
    }

    /// Another placement leads now, perhaps with other sources. Of this list,
    /// only scores still say something about those that were left out.
    fn change_leader(&mut self, ranked: &[Ranked]) {
        if self.coarse_overflow() {
            self.unchecked_score = self.unchecked_score.max(last_place(ranked));
        }
        self.unchecked_score = self.unchecked_score.max(self.checked_score);
        self.checked_score = None;
        self.coarse_all = false;
        self.coarse_changed = 0;
    }

    /// Add that of a list with the same leader.
    fn absorb(&mut self, other: Self) {
        self.coarse_all |= other.coarse_all;
        self.coarse_changed |= other.coarse_changed;
        self.unchecked_score = self.unchecked_score.max(other.unchecked_score);
        self.checked_score = self.checked_score.max(other.checked_score);
    }

    fn add_support(&mut self, support: i64) {
        for score in [&mut self.unchecked_score, &mut self.checked_score] {
            *score = score.map(|score| score + support);
        }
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
    /// Add the witnesses of another search of the same reads, whose scores
    /// lack `support`. Dropped domains never displace a solved competitor,
    /// which can be the only one of an earlier source.
    fn merge(
        &mut self,
        mapper: &Mapper<'_>,
        other: refine::Solution,
        support: i64,
    ) -> Result<(), MapperError> {
        if let Some(credit) = other.credit {
            self._memory.absorb(credit);
        }
        // Include both input buffers and the replacement if reserve_exact moves
        // the ranked list. A source can retain competitors beyond the limit.
        let domains = self
            .unsolved
            .endings
            .capacity()
            .max(other.unsolved.endings.capacity());
        let merged = (self.ranked.len() + other.paths.len()) * size_of::<Ranked>();
        self._memory.ensure(
            mapper.witness_bytes(&self.ranked, domains) + witness_bytes(&other.paths) + merged,
        )?;
        mapper.merge_witnesses(
            (&mut self.ranked, &mut self.overflow),
            (other.paths, other.overflow),
            support,
        );
        self.unsolved.absorb(other.unsolved, support);
        let endings = &mut self.unsolved.endings;
        endings.sort_unstable_by_key(|&score| std::cmp::Reverse(score));
        endings.truncate(SearchPolicy::witnesses());
        self._memory
            .ensure(mapper.witness_bytes(&self.ranked, endings.capacity()))?;
        Ok(())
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
/// match this far without a mismatch in about 1 of 110,000 cases.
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
        self.conclude(found, &mut FinalizerScratch::default())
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

    /// A clear ungapped placement supports the direct overlap even when
    /// some bases disagree with the reference.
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
                .is_none_or(|m| m >= i128::from(crate::fragment_record::MIN_CORRESPONDENCE_QUALITY))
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

    /// Keep what a questioned overlap needs to compete, and release the
    /// working storage before the separated mates are searched.
    pub(crate) fn question(self, mut found: Witnesses) -> Result<Incumbent, MapperError> {
        for witness in &mut found.ranked {
            witness.components.shrink_to_fit();
        }
        found.ranked.shrink_to_fit();
        found.unsolved.endings.shrink_to_fit();
        // Retain room for omitted competitors across the second search.
        let bytes = witness_bytes(&found.ranked)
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
        let solution = refine::Solution {
            credit: Some(
                incumbent
                    .found
                    ._memory
                    .split_off_bytes(incumbent.found._memory.accounted_bytes)
                    .expect("the incumbent owns its witness reservation"),
            ),
            paths: std::mem::take(&mut incumbent.found.ranked),
            overflow: incumbent.found.overflow,
            unsolved: std::mem::take(&mut incumbent.found.unsolved),
        };
        found.merge(self, solution, 0)?;
        found.search_limited |= incumbent.found.search_limited;
        #[cfg(any(test, feature = "diagnostics"))]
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

    /// The incoming solution carries its own credit. Keep room for ranking,
    /// the score list in least(), and both sets of omitted competitors while
    /// their endings are combined. Raw positions include trimmed adapter tails.
    fn witness_bytes(&self, ranked: &Vec<Ranked>, domains: usize) -> usize {
        let limit = SearchPolicy::witnesses();
        witness_bytes(ranked)
            + (ranked.len() + limit) * size_of::<i64>()
            + self.profiles.len()
                * (size_of::<std::ops::Range<usize>>() + 4 * size_of::<usize>() + 1)
            + 4 * Unsolved::room(self.profiles.raw_length(), domains.max(limit))
    }

    fn has_room_for_unsolved(&self, found: &Witnesses, domains: usize) -> bool {
        let endings = domains.max(SearchPolicy::witnesses());
        found._memory.accounted_bytes
            >= witness_bytes(&found.ranked)
                + 4 * Unsolved::room(self.profiles.raw_length(), endings)
    }

    pub(crate) fn search(&mut self) -> Result<Witnesses, MapperError> {
        let mut found = Witnesses {
            ranked: Vec::new(),
            overflow: Overflow::default(),
            search_limited: self.windows.search_limited,
            unsolved: Unsolved::default(),
            _memory: MemoryAccount::new(&self.memory.budget, self.memory.progress_reserve_bytes),
        };
        if self.profiles.maximum <= self.floor {
            return Ok(found);
        }
        let allowance = self.profiles.maximum - self.floor;
        let drift = (allowance / self.policy.gap_extend_cost as i64) as usize;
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
        // Only the merged domains and schedule survive geometry discovery.
        let retained = vec_bytes(&domains) + vec_bytes(&overlap_domains) + vec_bytes(&schedule);
        let _geometry = geometry_memory
            .split_off_bytes(retained)
            .expect("geometry includes the merged domains and relation schedule");
        drop(geometry_memory);
        #[cfg(feature = "diagnostics")]
        let (overlaps, relations) = (overlap_domains.len(), schedule.len());
        let reference_windows = refine::ReferenceWindows::new(self, &domains, &overlap_domains)?;
        let windows = reference_windows.windows(&domains, &overlap_domains);
        for (upper, key) in schedule {
            // An overlap has its own raw-to-physical correspondence. Even a
            // relation that cannot win can supply the closest competitor.
            // The schedule is ordered by decreasing raw emission bound.
            if upper <= self.floor {
                break;
            }
            if found.least().is_some_and(|score| upper < score) {
                found.overflow.drop_unchecked(upper);
                break;
            }
            let prepared = refine::PreparedRelation::new(self, key, &windows)?;
            if prepared.interior_upper <= self.floor {
                continue;
            }
            let active = if key == basic_key {
                &windows.basic
            } else {
                &windows.overlap
            };
            let capacity = active.len().max(found.unsolved.endings.capacity());
            found
                ._memory
                .ensure(self.witness_bytes(&found.ranked, capacity))?;
            debug_assert!(self.has_room_for_unsolved(&found, active.len()));
            let support = prepared.physical_support;
            let solution = refine::solve_witnesses(self, &prepared, active)?;
            // The reporting floor decides whether this physical
            // configuration can win. Keep weaker competing identities
            // in its margin even if they would not be reportable alone.
            if (solution.paths.first()).is_some_and(|p| p.score > self.floor) {
                found.merge(self, solution, support)?;
            }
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
        scratch: &mut FinalizerScratch,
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
        witness_memory
            .ensure(witness_bytes(&candidates) + unsolved.bytes() + vec_bytes(&groups))?;
        result.equal_best_distinct_identity = tied;
        let key = selected.relation;
        let atoms = relation.length;
        let components = selected.components.len();
        let sources = groups.len();
        let pieces = 3 * components + 2 * sources;
        let output_bytes = sources * std::mem::size_of::<SegmentPlacement>()
            + pieces * std::mem::size_of::<PiecePlacement>()
            + atoms * std::mem::size_of::<EvidenceAtom>()
            + sources * std::mem::size_of::<crate::mapper::mapq::ComponentConfidence>()
            + components * std::mem::size_of::<crate::mapper::mapq::ComponentAssignmentPiece>()
            + sources * (size_of::<bool>() + size_of::<Vec<std::ops::Range<u64>>>())
            + components * size_of::<std::ops::Range<u64>>();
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
                    * 2
                    * std::mem::size_of::<std::ops::Range<usize>>()
                + (sources + components + atoms) * std::mem::size_of::<bool>(),
        )?;
        let mut segments = Vec::with_capacity(sources);
        let mut cursor = 0;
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
                source.evidence.bound_competitor(score);
            }
        }
        self.state_dependent(
            &candidates,
            &relation,
            &groups,
            overflow,
            scratch,
            &mut result,
        )?;
        #[cfg(feature = "diagnostics")]
        self.trace_components(
            &result.component_confidence,
            &candidates[0],
            &relation,
            &groups,
        );
        // Confidence in the entire placement cannot exceed the support
        // for its weakest source. Competition still uses the whole objective.
        let mut features = result
            .component_confidence
            .iter()
            .map(|component| component.evidence)
            .min_by_key(|evidence| evidence.support_cap)
            .expect("a placement has a source");
        features.best_competitor_score = second;
        #[cfg(any(test, feature = "diagnostics"))]
        {
            features.observed_competitors = candidates.len().saturating_sub(1) as u64;
            features.physical_atoms = relation.length as u64;
            features.seed_supported_atoms = (0..relation.length)
                .filter(|&q| self.profiles.seed_supported(&self.windows, &relation, q))
                .count() as u64;
        }
        features.unresolved_competitor = result
            .component_confidence
            .iter()
            .any(|component| component.evidence.unresolved_competitor);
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
    /// The better one first.
    fn cmp_rank(&self, other: &Self) -> std::cmp::Ordering {
        (other.score.cmp(&self.score)).then_with(|| self.cmp_identity(other))
    }
}
/// The score that paths dropped before their refinement are assumed not to
/// exceed after it.
fn last_place(ranked: &[Ranked]) -> Option<i64> {
    let last = ranked.get(SearchPolicy::witnesses() - 1);
    last.or_else(|| ranked.last()).map(|p| p.score)
}
fn witness_bytes(ranked: &Vec<Ranked>) -> usize {
    vec_bytes(ranked)
        + ranked
            .iter()
            .map(|w| vec_bytes(&w.components))
            .sum::<usize>()
}

impl Mapper<'_> {
    /// Keep the best distinct candidates. If copies of one source fill the
    /// list, another source of the best placement may have no competitor in
    /// it, so the best candidate that moves such a source is kept as well. So
    /// is the best one that changes any of its bases, which can be at the same
    /// locus: it tells whether those left out agree on each base.
    /// Returns the best score among those left out.
    fn rank_witnesses(&self, candidates: &mut Vec<Ranked>) -> Option<i64> {
        self.rank_witnesses_with(candidates, |_, _, _, _| {})
    }

    /// The same, and show each placement that is left out next to the best
    /// one, with the relation and the sources of the latter.
    fn rank_witnesses_with(
        &self,
        candidates: &mut Vec<Ranked>,
        mut dropped: impl FnMut(&Relation, &Ranked, &[std::ops::Range<usize>], &Ranked),
    ) -> Option<i64> {
        candidates.sort_unstable_by(|a, b| a.cmp_identity(b).then_with(|| b.score.cmp(&a.score)));
        candidates.dedup_by(|a, b| a.cmp_identity(b).is_eq());
        candidates.sort_unstable_by(Ranked::cmp_rank);
        let limit = SearchPolicy::witnesses();
        if candidates.len() <= limit {
            return None;
        }
        let best = &candidates[0];
        let relation = self.profiles.relation(best.relation);
        let groups = self.source_groups(&best.components, &relation);
        let ungapped = self.ungapped_components(&relation, &best.components);
        let changes: Vec<_> = (groups.iter())
            .flat_map(|group| {
                let source = &best.components[group.clone()];
                let ungapped = &ungapped[group.clone()];
                let find = |changes: &dyn Fn(&Ranked) -> bool| candidates.iter().position(changes);
                [
                    find(&|c| !self.keeps_locus(&relation, source, ungapped, c)),
                    find(&|c| !self.keeps_assignment(&relation, source, c)),
                ]
            })
            .flatten()
            .collect();
        let mut omitted = None;
        for (index, c) in candidates.iter().enumerate().skip(limit) {
            if !changes.contains(&index) {
                omitted = omitted.max(Some(c.score));
                dropped(&relation, best, &groups, c);
            }
        }
        let mut index = 0;
        candidates.retain(|_| {
            let kept = index < limit || changes.contains(&index);
            index += 1;
            kept
        });
        omitted
    }

    /// Join two ranked lists. The scores of the other one lack `support`. What
    /// is known about those that were left out holds for the leader of their
    /// own list, and is only kept if it still leads.
    fn merge_witnesses(
        &self,
        (ranked, overflow): (&mut Vec<Ranked>, &mut Overflow),
        (mut others, mut other_overflow): (Vec<Ranked>, Overflow),
        support: i64,
    ) {
        for p in &mut others {
            p.score += support;
        }
        other_overflow.add_support(support);
        let (mine, theirs) = (ranked.first(), others.first());
        // Both lists are ranked, so the better of their leaders leads.
        if let (Some(mine), Some(theirs)) = (mine, theirs) {
            if mine.cmp_identity(theirs).is_ne() {
                match mine.cmp_rank(theirs) {
                    std::cmp::Ordering::Greater => overflow.change_leader(ranked),
                    _ => other_overflow.change_leader(&others),
                }
            }
        }
        overflow.absorb(other_overflow);
        ranked.reserve_exact(others.len());
        ranked.extend(others);
        overflow.drop_checked(self.rank_witnesses(ranked));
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
