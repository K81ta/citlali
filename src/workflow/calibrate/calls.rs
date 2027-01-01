//! Pairwise comparisons of measured calls. No match is attempted for a group
//! whose members or representative have changed.
use crate::methylation::aggregation::call_records::{Cursor, GroupCalls, Item};
use crate::runtime::memory::Capacity;
use std::cmp::Ordering;
use std::path::Path;

#[derive(Debug, Clone, Default, PartialEq, Eq, serde::Serialize)]
pub(super) struct CallDifference {
    pub matched_groups: u64,
    pub left_unmatched_groups: u64,
    pub right_unmatched_groups: u64,
    /// Same molecule and strand-specific locus, row = before, column = after (M/U/NoCall).
    pub transitions: [[u64; 3]; 3],
    pub lost_sites: [u64; 3],
    pub gained_sites: [u64; 3],
    pub left_unmatched_sites: [u64; 3],
    pub right_unmatched_sites: [u64; 3],
}

pub(super) fn compare(
    before: &Path,
    after: &Path,
    memory: Capacity,
) -> Result<CallDifference, String> {
    let each = memory.share(2)?;
    let mut l = Cursor::open(before, each)?;
    let mut r = Cursor::open(after, each)?;
    let mut diff = CallDifference::default();
    loop {
        crate::runtime::cancel::check()?;
        let order = match (&l.row, &r.row) {
            (Some(a), Some(b)) => (a.key.len(), &a.key).cmp(&(b.key.len(), &b.key)),
            (Some(_), None) => Ordering::Less,
            (None, Some(_)) => Ordering::Greater,
            (None, None) => break,
        };
        match order {
            Ordering::Less => {
                let group = end_group(&mut l)?;
                diff.left_unmatched_groups += 1;
                sum(&mut diff.left_unmatched_sites, &group);
            }
            Ordering::Greater => {
                let group = end_group(&mut r)?;
                diff.right_unmatched_groups += 1;
                sum(&mut diff.right_unmatched_sites, &group);
            }
            Ordering::Equal => {
                // Duplicate identities are input ordinals in increasing order, not the
                // run-local group number or a digest. Compare even very large families in a stream.
                let mut same = true;
                while let (Some(a), Some(b)) = (duplicate(&l), duplicate(&r)) {
                    same &= a == b;
                    l.take()?;
                    r.take()?;
                }
                same &= duplicate(&l).is_none() && duplicate(&r).is_none();
                let left = end_group(&mut l)?;
                let right = end_group(&mut r)?;
                if same && left.representative == right.representative {
                    diff.matched_groups += 1;
                    compare_sites(&left, &right, &mut diff);
                } else {
                    diff.left_unmatched_groups += 1;
                    diff.right_unmatched_groups += 1;
                    sum(&mut diff.left_unmatched_sites, &left);
                    sum(&mut diff.right_unmatched_sites, &right);
                }
            }
        }
    }
    Ok(diff)
}

fn duplicate(cursor: &Cursor) -> Option<u64> {
    match cursor.row.as_ref()?.item {
        Item::Duplicate(n) => Some(n),
        Item::Calls(_) => None,
    }
}
fn end_group(cursor: &mut Cursor) -> Result<GroupCalls, String> {
    loop {
        if let Item::Calls(group) = cursor.take()?.item {
            return Ok(group);
        }
    }
}
fn sum(counts: &mut [u64; 3], group: &GroupCalls) {
    for &(_, state) in &group.sites {
        counts[usize::from(state)] += 1;
    }
}
fn compare_sites(l: &GroupCalls, r: &GroupCalls, diff: &mut CallDifference) {
    let (mut a, mut b) = (l.sites.iter().peekable(), r.sites.iter().peekable());
    loop {
        match (a.peek(), b.peek()) {
            (Some((ka, va)), Some((kb, vb))) if ka == kb => {
                diff.transitions[usize::from(*va)][usize::from(*vb)] += 1;
                a.next();
                b.next();
            }
            (Some((ka, va)), Some((kb, _))) if ka < kb => {
                diff.lost_sites[usize::from(*va)] += 1;
                a.next();
            }
            (Some((_, va)), None) => {
                diff.lost_sites[usize::from(*va)] += 1;
                a.next();
            }
            (_, Some((_, vb))) => {
                diff.gained_sites[usize::from(*vb)] += 1;
                b.next();
            }
            (None, None) => break,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragment_record::GenomicOrientation;
    use crate::methylation::aggregation::call_records::{Locus, Row};
    use std::fs;
    fn write(path: &Path, family: &[u64], selected: u64, sites: &[(u64, u8)]) {
        let mut data = Vec::new();
        for item in family
            .iter()
            .copied()
            .map(Item::Duplicate)
            .chain([Item::Calls(GroupCalls {
                representative: selected,
                sites: sites
                    .iter()
                    .map(|(pos, state)| (Locus(0, *pos, GenomicOrientation::Forward), *state))
                    .collect(),
            })])
        {
            let b = postcard::to_allocvec(&Row {
                key: vec![1, 2],
                item,
            })
            .unwrap();
            data.extend_from_slice(&(b.len() as u64).to_le_bytes());
            data.extend_from_slice(&b);
        }
        let bytes = data.len() as u64;
        let crc = crc32fast::hash(&data);
        data.extend_from_slice(&0u64.to_le_bytes());
        data.extend_from_slice(&bytes.to_le_bytes());
        data.extend_from_slice(&crc.to_le_bytes());
        fs::write(path, data).unwrap();
    }

    #[test]
    fn comparisons_reject_missing_whole_groups_partial_rows_and_changed_values() {
        let tmp = tempfile::tempdir().unwrap();
        let a = tmp.path().join("a");
        let b = tmp.path().join("b");
        let memory = Capacity::new(64 << 10).unwrap();
        write(&a, &[1, 2], 0, &[(3, 0)]);
        let original = fs::read(&a).unwrap();
        let end = original.len() - 20;
        let first = 8 + u64::from_le_bytes(original[..8].try_into().unwrap()) as usize;
        for cut in [0, first, end - 1, end, original.len() - 1] {
            fs::write(&b, &original[..cut]).unwrap();
            assert!(compare(&a, &b, memory).is_err(), "cut at {cut}");
        }
        // Keep the complete trailer but remove a group, or change one
        // valid call into another. Neither can be detected by decoding alone.
        fs::write(&b, &original[end..]).unwrap();
        assert!(compare(&a, &b, memory).unwrap_err().contains("integrity"));
        for i in [end - 1, end + 8, original.len() - 1] {
            let mut corrupt = original.clone();
            corrupt[i] ^= 1;
            fs::write(&b, corrupt).unwrap();
            assert!(compare(&b, &a, memory).unwrap_err().contains("integrity"));
        }
    }
    #[test]
    fn exact_family_and_site_match_separates_call_changes_from_lost_and_gained_evidence() {
        let tmp = tempfile::tempdir().unwrap();
        let a = tmp.path().join("a");
        let b = tmp.path().join("b");
        write(&a, &[2, 7], 1, &[(6, 0), (8, 1), (9, 2), (10, 0)]);
        write(&b, &[2, 7], 1, &[(6, 1), (8, 2), (10, 0), (12, 0)]);
        let d = compare(&a, &b, Capacity::new(64 << 10).unwrap()).unwrap();
        assert_eq!(
            (
                d.matched_groups,
                d.left_unmatched_groups,
                d.right_unmatched_groups
            ),
            (1, 0, 0)
        );
        assert_eq!(d.transitions, [[1, 1, 0], [0, 0, 1], [0, 0, 0]]);
        assert_eq!(d.lost_sites, [0, 0, 1]);
        assert_eq!(d.gained_sites, [1, 0, 0]);
        for (family, winner) in [(&[2, 8][..], 1), (&[2][..], 1), (&[2, 7][..], 3)] {
            write(&b, family, winner, &[(6, 1)]);
            let d = compare(&a, &b, Capacity::new(64 << 10).unwrap()).unwrap();
            assert_eq!(
                (
                    d.matched_groups,
                    d.left_unmatched_groups,
                    d.right_unmatched_groups
                ),
                (0, 1, 1)
            );
            assert_eq!(d.transitions, [[0; 3]; 3]);
            assert_eq!(d.left_unmatched_sites, [2, 1, 1]);
            assert_eq!(d.right_unmatched_sites, [0, 1, 0]);
        }
    }
}
