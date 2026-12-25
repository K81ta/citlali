//! Evaluate the physical fragment on seed-supported diagonals. Candidate
//! selection is finite. A seed can contribute nearby affine extensions before
//! exact refinement of the selected spans.
use super::*;
use crate::mapper::align::MethConversion;
use crate::mapper::alignment_semantics::{
    genomic_likelihoods, position_support, prepare_reference_base, EmissionUpper,
};
use domain::Domain;

mod exact;
mod proposals;
mod sparse;
pub(super) use exact::{affine_score, RefinementScratch};
#[cfg(test)]
pub(super) use sparse::prunes;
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

/// The conversion of the fragment strand that aligns on this route.
fn fragment_conversion(
    (orientation, comparison): (GenomicOrientation, ComparisonPolicy),
) -> Option<MethConversion> {
    let ComparisonPolicy::Meth(conversion) = comparison else {
        return None;
    };
    let forward = orientation == GenomicOrientation::Forward;
    Some(if forward == (conversion == MethConversion::C2T) {
        MethConversion::C2T
    } else {
        MethConversion::G2A
    })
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
    /// Bound on the refined score of any path.
    pub upper: i64,
    /// What the paths can gain where the mates disagree on the state of a
    /// cytosine. Another relation can pair these bases differently, and the
    /// state check of its sources then changes only one of them.
    pub state_gain: i64,
    /// Whether the mates disagree on the state of any cytosine.
    pub has_disagreement: bool,
    /// Conversions of the fragment strand on the routes of all domains.
    conversions: Vec<MethConversion>,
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
        let mut conversions: Vec<_> = (windows.routes.iter().copied())
            .filter_map(fragment_conversion)
            .collect();
        conversions.sort_unstable_by_key(|&c| c == MethConversion::G2A);
        conversions.dedup();
        let mut has_disagreement = false;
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
            has_disagreement |= (conversions.iter())
                .any(|&conversion| mapper.profiles.mates_disagree(&relation, q, conversion));
            // Terminal continuations must start from the retained template.
            if mapper.profiles.retained(&relation, q) {
                first_interior = first_interior.min(q);
                end_interior = q + 1;
                interior_upper += Cost::from(genomic);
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
        let state_gain = (0..relation.length)
            .map(|q| state_gain(mapper, &relation, q, &conversions, &emissions))
            .sum();
        Ok(Self {
            upper: route_upper(&emissions, mapper.policy),
            state_gain,
            has_disagreement,
            conversions,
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

/// Bound on the score of all paths. A path that changes its route has to open
/// another source.
fn route_upper(emissions: &[RouteEmissions], policy: WholeFragmentScorePolicy) -> i64 {
    let total = |route: &RouteEmissions| route.prefix.last().map_or(0, |upper| upper.score);
    let single = emissions.iter().map(total).max().unwrap_or(0);
    let length = emissions.first().map_or(0, |route| route.rows.len());
    let mixed: Cost = (0..length)
        .map(|q| {
            let rows = emissions.iter().flat_map(|route| route.rows[q]);
            Cost::from(rows.max().unwrap_or(0).max(0))
        })
        .sum();
    single.max(mixed - Cost::from(policy.segment_open_cost)) as i64
}

/// The most that an atom can gain on any route if one of two mates that
/// disagree had read the other state of a convertible base.
fn state_gain(
    mapper: &Mapper<'_>,
    relation: &Relation,
    q: usize,
    conversions: &[MethConversion],
    emissions: &[RouteEmissions],
) -> i64 {
    let profiles = &mapper.profiles;
    let mut gain = 0;
    for &conversion in conversions {
        if !profiles.mates_disagree(relation, q, conversion) {
            continue;
        }
        for changed in profiles.atom(relation, q).observations() {
            for route in emissions {
                let (orientation, comparison) = route.key;
                let likelihoods = genomic_likelihoods(
                    profiles.likelihood_swapping(relation, q, orientation, conversion, &[changed]),
                    comparison,
                );
                for (base, before) in b"ACGTN".iter().zip(route.rows[q]) {
                    let after = prepare_reference_base(*base).score(
                        likelihoods,
                        comparison,
                        mapper.policy.substitution_cost,
                    );
                    gain = gain.max(after - before);
                }
            }
        }
    }
    gain
}

/// `rival` is the best score of the earlier relations before refinement.
pub(super) fn solve_witnesses(
    mapper: &Mapper<'_>,
    prepared: &PreparedRelation,
    windows: &[PreparedWindow<'_>],
    rival: Option<i64>,
) -> Result<Solution, MapperError> {
    let anchor_count = mapper.windows.anchors.len();
    let radius = SearchPolicy::CORRIDOR_SLACK.min(mapper.policy.competitive_gap());
    // Each seed belongs to one merged window and can contribute tied
    // extensions in both directions. Allow for vector growth and scan storage.
    let mut memory =
        MemoryAccount::new(&mapper.memory.budget, mapper.memory.progress_reserve_bytes);
    memory.ensure(
        windows.len() * (size_of::<Vec<isize>>() + 4 * size_of::<isize>())
            + (prepared.relation.length + 1) * size_of::<i64>()
            + 2 * anchor_count * (1 + 4 * radius) * size_of::<isize>(),
    )?;
    let mut prefix = Vec::with_capacity(prepared.relation.length + 1);
    let diagonals = windows
        .iter()
        .map(|w| proposals::terminal_shifts(mapper, prepared, w, &mut prefix))
        .collect::<Vec<_>>();
    solve(mapper, prepared, windows, &diagonals, rival)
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
