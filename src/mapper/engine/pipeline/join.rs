use crate::reference::CanonicalReference;
use crate::search::meth::{MethIndex, TagRun};
use crate::search::{ContigCursor, Result, SearchError};
use std::ops::{Range, RangeInclusive};

struct Cursor {
    rows: Range<usize>,
    start: i64,
    offset: usize,
}

impl Cursor {
    fn position(&self) -> u64 {
        (self.start + self.offset as i64) as u64
    }

    // Keep the upper probe so landing on it never requires another load.
    // The current row is known to precede the target.
    fn seek(
        &mut self,
        target: i128,
        mut probe: impl FnMut(usize, usize) -> Result<Option<i64>>,
    ) -> Result<bool> {
        let mut lo = self.rows.start + 1;
        let mut hi = self.rows.end;
        let mut step = 1;
        while step < self.rows.len() {
            let i = self.rows.start + step;
            let Some(value) = probe(i, self.offset)? else {
                return Ok(false);
            };
            if i128::from(value) >= target {
                hi = i;
                self.start = value;
                break;
            }
            lo = i + 1;
            step = step.saturating_mul(2);
        }
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            let Some(value) = probe(mid, self.offset)? else {
                return Ok(false);
            };
            if i128::from(value) < target {
                lo = mid + 1;
            } else {
                hi = mid;
                self.start = value;
            }
        }
        self.rows.start = lo;
        Ok(true)
    }
}

/// Enumerate in (left, right) order. Only the lower edge of the right
/// window persists across left rows, since successive windows can overlap.
pub(super) fn join(
    index: &MethIndex,
    reference: &CanonicalReference,
    runs: [&TagRun; 2],
    delta: RangeInclusive<i64>,
    budget: &mut usize,
    mut emit: impl FnMut(i64, i64) -> bool,
) -> Result<bool> {
    if delta.is_empty() || runs.iter().any(|run| run.range.is_empty()) {
        return Ok(true);
    }
    let mut probe = |i, offset| {
        if *budget == 0 {
            return Ok(None);
        }
        *budget -= 1;
        index.projected_at(i, offset).map(Some)
    };
    let mut first = |run: &TagRun| -> Result<Option<Cursor>> {
        Ok(
            probe(run.range.start, run.read_offset)?.map(|start| Cursor {
                rows: run.range.clone(),
                start,
                offset: run.read_offset,
            }),
        )
    };
    let Some(mut a) = first(runs[0])? else {
        return Ok(false);
    };
    let Some(mut b) = first(runs[1])? else {
        return Ok(false);
    };
    let mut contigs = ContigCursor::new(reference);
    let mut locate = |position| {
        let (id, _) = contigs
            .locate(position, 1)
            .ok_or_else(|| SearchError::Invalid("posting outside the reference".into()))?;
        Ok::<_, SearchError>(&reference.contigs()[id as usize])
    };
    let (low, high) = (i128::from(*delta.start()), i128::from(*delta.end()));
    while !a.rows.is_empty() && !b.rows.is_empty() {
        let contig = locate(a.position())?;
        let end = contig.base_offset + contig.base_length;
        let x = i128::from(a.start);
        let y = i128::from(b.start);
        if b.position() < contig.base_offset || (b.position() < end && y < x + low) {
            let floor = i128::from(contig.base_offset) - b.offset as i128;
            if !b.seek(floor.max(x + low), &mut probe)? {
                return Ok(false);
            }
        } else if b.position() >= end || y > x + high {
            let floor = i128::from(locate(b.position())?.base_offset) - a.offset as i128;
            if !a.seek(floor.max(y - high), &mut probe)? {
                return Ok(false);
            }
        } else {
            if !emit(a.start, b.start) {
                return Ok(false);
            }
            let ceiling = (x + high).min(i128::from(end) - 1 - b.offset as i128);
            for i in b.rows.start + 1..b.rows.end {
                let Some(start) = probe(i, b.offset)? else {
                    return Ok(false);
                };
                if i128::from(start) > ceiling {
                    break;
                }
                if !emit(a.start, start) {
                    return Ok(false);
                }
            }
            a.rows.start += 1;
            if !a.rows.is_empty() {
                let Some(start) = probe(a.rows.start, a.offset)? else {
                    return Ok(false);
                };
                a.start = start;
            }
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::search::meth::{for_each_syncmer_key, huff_sym_from_ascii};
    use crate::search::SearchSpace;

    fn fixture(n: usize) -> (CanonicalReference, MethIndex, Range<usize>) {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("input.fa");
        let root = dir.path().join("ref");
        let word = "GAGGAGGGGGGAAGAGG";
        let sequence = format!("{word}N").repeat(n);
        std::fs::write(&fasta, format!(">a\n{sequence}\n>b\n{sequence}\n")).unwrap();
        crate::reference::prepare_reference(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let space = SearchSpace::C2t;
        let index = MethIndex::open(&root, space, &reference).unwrap();
        let symbols: Vec<_> = word
            .bytes()
            .map(|b| huff_sym_from_ascii(space, b))
            .collect();
        let mut range = 0..0;
        for_each_syncmer_key(&symbols, symbols.len(), |key| {
            range =
                index.isolate_tag_range(index.bucket_range(key.permuted), index.tag(key.permuted));
        });
        assert_eq!(range.len(), 2 * n);
        (reference, index, range)
    }

    #[test]
    fn overlapping_windows_match_cartesian_oracle_on_original_contigs() {
        let (reference, index, rows) = fixture(8);
        for offsets in [[0, 23], [23, 0], [40, 19]] {
            let [a, b] = offsets.map(|read_offset| TagRun {
                range: rows.clone(),
                read_offset,
            });
            for delta in [
                i64::MIN..=i64::MAX,
                -59..=-5,
                5..=59,
                -23..=-23,
                -18..=18,
                0..=0,
            ] {
                let mut expected = Vec::new();
                for i in 0..16i64 {
                    for j in 0..16i64 {
                        let x = i * 18 - a.read_offset as i64;
                        let y = j * 18 - b.read_offset as i64;
                        if i / 8 == j / 8 && delta.contains(&(y - x)) {
                            expected.push((x, y));
                        }
                    }
                }
                let mut actual = Vec::new();
                let mut budget = 1024;
                assert!(
                    join(&index, &reference, [&a, &b], delta, &mut budget, |x, y| {
                        actual.push((x, y));
                        true
                    })
                    .unwrap()
                );
                assert_eq!(actual, expected);
            }
        }
    }

    #[test]
    fn gallops_in_either_direction_and_charges_every_probe() {
        let (reference, index, rows) = fixture(4096);
        let last = TagRun {
            range: rows.end - 1..rows.end,
            read_offset: 0,
        };
        let all = TagRun {
            range: rows,
            read_offset: 0,
        };
        for runs in [[&last, &all], [&all, &last]] {
            let mut budget = 40;
            let mut hits = Vec::new();
            assert!(join(&index, &reference, runs, 0..=0, &mut budget, |x, y| {
                hits.push((x, y));
                true
            })
            .unwrap());
            assert_eq!(hits, [(8191 * 18, 8191 * 18)]);
            let cost = 40 - budget;
            for mut limit in 0..cost {
                assert!(
                    !join(&index, &reference, runs, 0..=0, &mut limit, |_, _| panic!()).unwrap()
                );
                assert_eq!(limit, 0);
            }
        }
        let mut budget = 10;
        assert!(!join(
            &index,
            &reference,
            [&all, &all],
            0..=100,
            &mut budget,
            |_, _| false
        )
        .unwrap());
        assert_eq!(budget, 8);
        let mut hits = Vec::new();
        let mut remaining = 3;
        assert!(!join(
            &index,
            &reference,
            [&all, &all],
            0..=100,
            &mut remaining,
            |x, y| {
                hits.push((x, y));
                true
            }
        )
        .unwrap());
        assert_eq!(hits, [(0, 0), (0, 18)]);
        assert_eq!(remaining, 0);
        let empty = TagRun {
            range: 0..0,
            read_offset: 0,
        };
        assert!(join(
            &index,
            &reference,
            [&all, &empty],
            0..=100,
            &mut 0,
            |_, _| panic!()
        )
        .unwrap());
    }

    #[test]
    fn invalid_postings_are_distinct_from_probe_exhaustion() {
        // Pair an index with a shorter reference to put the final posting
        // beyond the end of the last contig.
        let (short, _, _) = fixture(1);
        let (_, index, range) = fixture(8);
        let last = TagRun {
            range: range.end - 1..range.end,
            read_offset: 0,
        };
        let attempt = |mut probes| {
            join(
                &index,
                &short,
                [&last, &last],
                0..=0,
                &mut probes,
                |_, _| unreachable!(),
            )
        };
        assert!(!attempt(1).unwrap());
        assert!(matches!(attempt(2), Err(SearchError::Invalid(_))));
    }
}
