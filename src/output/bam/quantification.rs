//! Per-fragment overlap ownership and base qualities for the quantification BAM.
use super::projection::{complement_base, unassigned_column};
use crate::fragment_record::{FragmentRecord, RawAtom, RepresentativeAlignment};
use crate::{fragment_record::RawObservationKey, input::ReadRole};

pub(super) struct Quantification {
    // A shared atom below this raw R1 offset belongs to R1; R2 owns the suffix.
    shared_r1_end: u64,
    quality: [Vec<u8>; 2],
}

impl Quantification {
    pub(super) fn new(record: &FragmentRecord, alignment: &RepresentativeAlignment) -> Self {
        let quality = [
            record.r1.quality.clone(),
            record
                .r2
                .as_ref()
                .map_or_else(Vec::new, |r| r.quality.clone()),
        ];
        let mut projected = Self {
            shared_r1_end: record
                .r2
                .as_ref()
                .map_or(0, |_| overlap_cut(record, alignment)),
            quality,
        };
        for atom in alignment
            .segments
            .iter()
            .flat_map(|s| &s.columns)
            .filter_map(|column| column.0)
        {
            let first = record
                .raw_observation(atom.first)
                .expect("validated raw atom");
            let second = atom
                .second
                .map(|raw| record.raw_observation(raw).expect("validated raw atom"));
            let adjusted = if let Some(second) = second {
                if first.primer
                    || second.primer
                    || first.technical
                    || second.technical
                    || !first
                        .base
                        .eq_ignore_ascii_case(&complement_base(second.base))
                {
                    b'!'
                } else {
                    first.quality.max(second.quality)
                }
            } else if first.primer || first.technical {
                b'!'
            } else {
                continue;
            };
            let owner = projected.owner(atom);
            projected.quality[owner.role as usize][owner.raw_offset as usize] = adjusted;
        }
        projected
    }

    fn owner(&self, atom: RawAtom) -> RawObservationKey {
        atom.second
            .filter(|_| atom.first.raw_offset >= self.shared_r1_end)
            .unwrap_or(atom.first)
    }

    pub(super) fn retains(&self, atom: RawAtom, role: ReadRole) -> bool {
        self.owner(atom).role == role
    }

    pub(super) fn quality(&self, role: ReadRole) -> &[u8] {
        &self.quality[role.index()]
    }
}

fn overlap_cut(record: &FragmentRecord, alignment: &RepresentativeAlignment) -> u64 {
    let r1_len = record.r1.sequence.len();
    let mut first_aligned = [None; 2];
    let mut first_shared = usize::MAX;
    let mut last_shared = 0;
    let mut indels = Vec::new();
    for (segment, component) in alignment.segments.iter().zip(&record.component_confidence) {
        for columns in segment
            .columns
            .split(|column| unassigned_column(column, &component.assignment))
        {
            let mut after_match: usize = 0;
            for (index, &(atom, coordinate)) in columns.iter().enumerate() {
                let (Some(atom), Some(_)) = (atom, coordinate) else {
                    continue;
                };
                let shared = atom.second.map(|_| atom.first.raw_offset as usize);
                for raw in atom.observations() {
                    let first = &mut first_aligned[raw.role as usize];
                    if first.is_none_or(|(offset, _)| raw.raw_offset < offset) {
                        *first = Some((raw.raw_offset, shared));
                    }
                }
                if let Some(offset) = shared {
                    first_shared = first_shared.min(offset);
                    last_shared = last_shared.max(offset);
                }
                if after_match < index {
                    indels.push(&columns[after_match.saturating_sub(1)..=index]);
                }
                after_match = index + 1;
            }
            if 0 < after_match && after_match < columns.len() {
                indels.push(&columns[after_match - 1..]);
            }
        }
    }
    // Bound the cut by the original aligned 5′ endpoints of both mates.
    let lo = first_aligned[0]
        .and_then(|(_, shared)| shared)
        .map_or(0, |offset| offset + 1);
    let hi = first_aligned[1]
        .and_then(|(_, shared)| shared)
        .unwrap_or(r1_len);
    if lo > hi {
        // The only aligned base is shared.
        return r1_len as u64;
    }
    let preferred = match first_aligned {
        [_, Some((_, None))] => hi,
        [Some((_, None)), _] => lo,
        _ if first_shared < last_shared => first_shared + (last_shared - first_shared).div_ceil(2),
        _ => hi,
    };
    if indels.is_empty() {
        return preferred as u64;
    }

    // For each original indel, include its adjacent aligned flanks. An R1-owned allele
    // requires the cut after its last shared atom; R2 needs it before the first.
    // Count the interrupted alleles for all cuts with a single prefix sum.
    let mut changes = vec![0_isize; r1_len + 2];
    for columns in indels {
        let mut r1_spans = true;
        let mut r2_spans = true;
        let mut first = usize::MAX;
        let mut last = 0;
        for atom in columns.iter().filter_map(|c| c.0) {
            if atom.second.is_some() {
                let offset = atom.first.raw_offset as usize;
                first = first.min(offset);
                last = last.max(offset);
            } else {
                r1_spans &= atom.first.role == ReadRole::R1;
                r2_spans &= atom.first.role == ReadRole::R2;
            }
        }
        if first <= last && (r1_spans || r2_spans) {
            let start = if r2_spans { first + 1 } else { 0 };
            let end = if r1_spans { last + 1 } else { r1_len + 1 };
            changes[start] += 1;
            changes[end] -= 1;
        }
    }
    let mut interrupted = 0;
    let mut best = (isize::MAX, usize::MAX, preferred);
    for (cut, change) in changes.into_iter().enumerate().take(hi + 1) {
        interrupted += change;
        if cut >= lo {
            best = best.min((interrupted, cut.abs_diff(preferred), cut));
        }
    }
    best.2 as u64
}
