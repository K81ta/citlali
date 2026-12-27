//! Evaluate the physical fragment on seed-supported diagonals. Candidate
//! selection is finite. A seed can contribute nearby affine extensions before
//! exact refinement of the selected spans.
use super::*;
use crate::mapper::alignment_semantics::{position_support, prepare_reference_base, EmissionUpper};
use domain::Domain;

mod exact;
mod proposals;
mod sparse;
pub(super) use exact::{affine_score, RefinementScratch};
pub(super) use sparse::{solve, Solution};

pub(super) struct PreparedWindow<'a> {
    domain: Domain,
    classes: &'a [u8],
}
impl PreparedWindow<'_> {
    fn class(&self, r: usize) -> usize {
        let r = match self.domain.orientation {
            GenomicOrientation::Forward => r,
            GenomicOrientation::Reverse => self.classes.len() - 1 - r,
        };
        usize::from(self.classes[r])
    }
}

/// A single buffer for the reference classes borrowed by all active windows.
pub(super) struct ReferenceWindows {
    classes: Vec<u8>,
    ranges: Vec<((u64, u64, u64), std::ops::Range<usize>)>,
    _memory: MemoryAccount,
}

impl ReferenceWindows {
    pub fn new(
        mapper: &Mapper<'_>,
        basic: &[Domain],
        overlap: &[Domain],
    ) -> Result<Self, MapperError> {
        let count = basic.len() + overlap.len();
        let mut memory =
            MemoryAccount::new(&mapper.memory.budget, mapper.memory.progress_reserve_bytes);
        let metadata = count.saturating_mul(
            size_of::<((u64, u64, u64), std::ops::Range<usize>)>()
                + size_of::<PreparedWindow<'_>>()
                + size_of::<(GenomicOrientation, ComparisonPolicy)>(),
        );
        memory.ensure(metadata)?;
        let mut ranges = Vec::with_capacity(count);
        ranges.extend(
            basic
                .iter()
                .chain(overlap)
                .map(|d| ((d.contig, d.start, d.end), 0..0)),
        );
        ranges.sort_unstable_by_key(|(key, _)| *key);
        ranges.dedup_by_key(|(key, _)| *key);
        let mut length = 0_usize;
        for ((_, start, end), range) in &mut ranges {
            let width = (*end - *start) as usize;
            *range = length..length.saturating_add(width);
            length = range.end;
        }
        // Each distinct interval decodes directly into its share of the class buffer.
        memory.ensure(metadata.saturating_add(length))?;
        let mut classes = Vec::with_capacity(length);
        for &((contig, start, end), _) in &ranges {
            mapper
                .reference
                .append_sequence(contig, start, end - start, &mut classes, |b| {
                    prepare_reference_base(b).score_class()
                })?;
        }
        Ok(Self {
            classes,
            ranges,
            _memory: memory,
        })
    }

    fn prepare(&self, domains: &[Domain]) -> Vec<PreparedWindow<'_>> {
        domains
            .iter()
            .map(|domain| {
                let key = (domain.contig, domain.start, domain.end);
                let index = self
                    .ranges
                    .binary_search_by_key(&key, |(k, _)| *k)
                    .expect("prepared interval");
                PreparedWindow {
                    domain: domain.clone(),
                    classes: &self.classes[self.ranges[index].1.clone()],
                }
            })
            .collect()
    }

    pub fn windows(&self, basic: &[Domain], overlap: &[Domain]) -> PreparedWindows<'_> {
        let basic = self.prepare(basic);
        let overlap = self.prepare(overlap);
        let mut routes = Vec::with_capacity(basic.len() + overlap.len());
        routes.extend(
            basic
                .iter()
                .chain(&overlap)
                .map(|w| (w.domain.orientation, w.domain.comparison)),
        );
        routes.sort_unstable();
        routes.dedup();
        PreparedWindows {
            basic,
            overlap,
            routes,
        }
    }
}

pub(super) struct PreparedWindows<'a> {
    pub basic: Vec<PreparedWindow<'a>>,
    pub overlap: Vec<PreparedWindow<'a>>,
    routes: Vec<(GenomicOrientation, ComparisonPolicy)>,
}
struct RouteEmissions {
    key: (GenomicOrientation, ComparisonPolicy),
    rows: Vec<[i64; 5]>,
    prefix: Vec<EmissionUpper>,
}

impl RouteEmissions {
    fn upper(&self, c: &Component) -> EmissionUpper {
        self.prefix[c.end].after(self.prefix[c.first])
    }
}

pub(super) struct PreparedRelation {
    pub relation: Relation,
    pub physical_support: i64,
    pub interior_upper: Cost,
    interior: std::ops::Range<usize>,
    emissions: Vec<RouteEmissions>,
    _memory: MemoryAccount,
}
impl PreparedRelation {
    pub fn new(
        mapper: &Mapper<'_>,
        key: RelationKey,
        windows: &PreparedWindows<'_>,
    ) -> Result<Self, MapperError> {
        let mut memory =
            MemoryAccount::new(&mapper.memory.budget, mapper.memory.progress_reserve_bytes);
        let length = mapper.profiles.len();
        let route_bytes = size_of::<RouteEmissions>()
            + length * size_of::<[i64; 5]>()
            + (length + 1) * size_of::<EmissionUpper>();
        memory.ensure(windows.routes.len().saturating_mul(route_bytes))?;
        let relation = mapper.profiles.relation(key);
        let mut shared = 0;
        let mut interior_upper = 0;
        let mut first_interior = relation.length;
        let mut end_interior = 0;
        for q in 0..relation.length {
            let scores = mapper
                .profiles
                .likelihood(&relation, q, GenomicOrientation::Forward);
            let (genomic, agreement) = position_support(scores, mapper.windows.mode);
            shared += agreement;
            // Terminal continuations must start from the retained template.
            if mapper.profiles.retained(&relation, q) {
                first_interior = first_interior.min(q);
                end_interior = q + 1;
                interior_upper += genomic;
            }
        }
        let bases = b"ACGTN".map(prepare_reference_base);
        let mut emissions = Vec::with_capacity(windows.routes.len());
        for &(orientation, comparison) in &windows.routes {
            let mut rows = Vec::with_capacity(relation.length);
            // A contiguous alignment keeps its orientation and chemistry.
            // Mixing per-base maxima across routes needlessly widens the band.
            let mut prefix = Vec::with_capacity(relation.length + 1);
            let mut upper = EmissionUpper::default();
            prefix.push(upper);
            for q in 0..relation.length {
                let likelihood =
                    mapper
                        .profiles
                        .genomic_likelihoods(&relation, q, orientation, comparison);
                let row =
                    bases.map(|b| b.score(likelihood, comparison, mapper.policy.substitution_cost));
                upper.include(row.into_iter().max().unwrap());
                prefix.push(upper);
                rows.push(row);
            }
            emissions.push(RouteEmissions {
                key: (orientation, comparison),
                rows,
                prefix,
            });
        }
        Ok(Self {
            relation,
            physical_support: shared,
            interior_upper,
            interior: first_interior..end_interior,
            emissions,
            _memory: memory,
        })
    }
    fn emissions(&self, domain: &Domain) -> &RouteEmissions {
        self.emissions
            .iter()
            .find(|e| e.key == (domain.orientation, domain.comparison))
            .expect("prepared route")
    }
}

pub(super) fn solve_witnesses(
    mapper: &Mapper<'_>,
    prepared: &PreparedRelation,
    windows: &[PreparedWindow<'_>],
) -> Result<Solution, MapperError> {
    let anchor_count = mapper.windows.anchors.len();
    let radius = SearchPolicy::CORRIDOR_SLACK.min(mapper.policy.competitive_gap());
    // Each seed belongs to one merged window and can contribute tied
    // extensions in both directions. Allow for vector growth and scan storage.
    let mut memory =
        MemoryAccount::new(&mapper.memory.budget, mapper.memory.progress_reserve_bytes);
    let continuations = mapper
        .windows
        .clip_shifts
        .iter()
        .flatten()
        .map(|(_, shifts)| shifts.len())
        .sum::<usize>();
    memory.ensure(
        windows.len() * (size_of::<Vec<isize>>() + 4 * size_of::<isize>())
            + (prepared.relation.length + 1) * size_of::<i64>()
            + 2 * (anchor_count * (1 + 4 * radius) + continuations) * size_of::<isize>(),
    )?;
    let mut prefix = Vec::with_capacity(prepared.relation.length + 1);
    let diagonals = windows
        .iter()
        .map(|w| proposals::terminal_shifts(mapper, prepared, w, &mut prefix))
        .collect::<Vec<_>>();
    solve(mapper, prepared, windows, &diagonals)
}

pub(super) fn same_separated_source(
    a: &Component,
    b: &Component,
    r: &Relation,
    max_mate_gap: u64,
) -> bool {
    r.boundary.is_some_and(|cut| a.end <= cut && b.first >= cut)
        && a.span.contig == b.span.contig
        && a.span.orientation == b.span.orientation
        && a.comparison == b.comparison
        && match a.span.orientation {
            GenomicOrientation::Forward => b
                .span
                .start
                .checked_sub(a.span.end)
                .is_some_and(|gap| gap <= max_mate_gap),
            GenomicOrientation::Reverse => a
                .span
                .start
                .checked_sub(b.span.end)
                .is_some_and(|gap| gap <= max_mate_gap),
        }
}
