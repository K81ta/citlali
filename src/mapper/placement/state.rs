//! Confidence that depends on the methylation state of the read.
use super::*;
use crate::mapper::align::MethConversion;
use crate::mapper::alignment_semantics::prepare_reference_base;
use crate::mapper::mapq::{margin_phred, SearchDiagnostics};

/// The coordinates a base may have in a component. With a gap, either
/// flanking diagonal may hold it.
fn coordinates(c: &Component, q: usize) -> impl Iterator<Item = u64> {
    let atoms = c.end - c.first;
    let bases = (c.span.end - c.span.start) as usize;
    let offset = q - c.first;
    let left = (offset < bases).then_some(offset);
    let right = (atoms != bases)
        .then(|| (offset + bases).checked_sub(atoms))
        .flatten();
    let span = c.span;
    left.into_iter()
        .chain(right)
        .map(move |i| match span.orientation {
            GenomicOrientation::Forward => span.start + i as u64,
            GenomicOrientation::Reverse => span.end - 1 - i as u64,
        })
}

/// Let the latent base of a retained cytosine and its converted form trade
/// places, on the reference strand of one placement.
fn swap_states(likelihoods: &mut [i64; 4], conversion: MethConversion) {
    match conversion {
        MethConversion::C2T => likelihoods.swap(1, 3),
        MethConversion::G2A => likelihoods.swap(0, 2),
    }
}

impl Mapper<'_> {
    /// Tell for each source whether it would lose its confidence if its CpGs
    /// had been read as unmethylated. Where another copy has TpG, a retained
    /// C excludes that copy but T matches both. Only methylated molecules
    /// would then be counted, so the source cannot inform a methylation level.
    pub(super) fn state_dependent(
        &self,
        candidates: &[Ranked],
        relation: &Relation,
        groups: &[std::ops::Range<usize>],
        search: SearchDiagnostics,
    ) -> Result<Vec<bool>, MapperError> {
        let selected = &candidates[0];
        let mut dependent = vec![false; groups.len()];
        for (group, dependent) in groups.iter().zip(&mut dependent) {
            let source = &selected.components[group.clone()];
            let ComparisonPolicy::Meth(conversion) = source[0].comparison else {
                continue;
            };
            let strand = source[0].span.orientation;
            let methylated = self.methylated_cpgs(relation, source, conversion)?;
            if methylated.is_empty() {
                continue;
            }
            for competitor in &candidates[1..] {
                let other = self.profiles.relation(competitor.relation);
                let mut gain = 0;
                for c in &competitor.components {
                    // A shifted alignment at the same place is not another copy.
                    if source.iter().any(|s| {
                        s.span.contig == c.span.contig
                            && s.span.orientation == c.span.orientation
                            && s.span.start < c.span.end
                            && c.span.start < s.span.end
                    }) {
                        continue;
                    }
                    let conversion = match (conversion, c.span.orientation == strand) {
                        (same, true) => same,
                        (MethConversion::C2T, false) => MethConversion::G2A,
                        (MethConversion::G2A, false) => MethConversion::C2T,
                    };
                    for q in c.first..c.end {
                        if !self
                            .profiles
                            .atom(&other, q)
                            .observations()
                            .any(|raw| methylated.binary_search(&raw).is_ok())
                        {
                            continue;
                        }
                        let read = self.profiles.likelihood(&other, q, c.span.orientation);
                        let mut unmethylated = read;
                        swap_states(&mut unmethylated, conversion);
                        gain +=
                            self.best_score(c, q, unmethylated)? - self.best_score(c, q, read)?;
                    }
                }
                if gain > 0
                    && !search.sufficient(margin_phred(selected.score, competitor.score + gain))
                {
                    *dependent = true;
                    break;
                }
            }
        }
        Ok(dependent)
    }

    /// Observations of the CpGs of a source that were read as methylated,
    /// in order.
    fn methylated_cpgs(
        &self,
        relation: &Relation,
        source: &[Component],
        conversion: MethConversion,
    ) -> Result<Vec<RawObservationId>, MapperError> {
        let mut observations = Vec::new();
        for c in source {
            for q in c.first..c.end {
                let [a, cytosine, g, t] = self.profiles.likelihood(relation, q, c.span.orientation);
                let retained = match conversion {
                    MethConversion::C2T => cytosine > t,
                    MethConversion::G2A => g > a,
                };
                if !retained {
                    continue;
                }
                for coordinate in coordinates(c, q) {
                    if is_cpg(self.reference, c.span.contig, coordinate, conversion)? {
                        observations.extend(self.profiles.atom(relation, q).observations());
                        break;
                    }
                }
            }
        }
        observations.sort_unstable();
        Ok(observations)
    }

    fn best_score(
        &self,
        c: &Component,
        q: usize,
        likelihoods: [i64; 4],
    ) -> Result<i64, MapperError> {
        let likelihoods =
            crate::mapper::alignment_semantics::genomic_likelihoods(likelihoods, c.comparison);
        let mut best = None;
        for coordinate in coordinates(c, q) {
            let base = self
                .reference
                .base_by_internal_id(c.span.contig, coordinate)?;
            best = best.max(Some(prepare_reference_base(base).score(
                likelihoods,
                c.comparison,
                self.policy.substitution_cost,
            )));
        }
        Ok(best.unwrap_or(0))
    }
}

/// Whether a coordinate holds the convertible base of a CpG.
pub(crate) fn is_cpg(
    reference: &CanonicalReference,
    contig: u64,
    coordinate: u64,
    conversion: MethConversion,
) -> crate::reference::Result<bool> {
    let base = |p| reference.base_by_internal_id(contig, p);
    Ok(match conversion {
        MethConversion::C2T => {
            base(coordinate)? == b'C'
                && coordinate + 1 < reference.contigs()[contig as usize].base_length
                && base(coordinate + 1)? == b'G'
        }
        MethConversion::G2A => {
            base(coordinate)? == b'G' && coordinate > 0 && base(coordinate - 1)? == b'C'
        }
    })
}
