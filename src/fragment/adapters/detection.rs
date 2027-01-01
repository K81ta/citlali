//! Decide once, before any fragment is interpreted. A vote is evidence
//! for the library preparation only. Each boundary still needs verification.
use super::{matches, AdapterKit};
use crate::fragment::physical::overlap_score;
use crate::input::{FragmentRecords, ReadRole};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::collections::HashSet;

pub(crate) const DETECT_MAX_FRAGMENTS: u64 = 20_000;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SelectionMode {
    Auto,
    Preset,
    Custom,
    None,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SelectionStatus {
    Locked,
    NoHits,
    Insufficient,
    Ambiguous,
    Bypassed,
}

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Votes {
    pub truseq: u32,
    pub nextera: u32,
    pub mgi: u32,
    pub elevate: u32,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AdapterSelection {
    pub mode: SelectionMode,
    pub status: SelectionStatus,
    pub kit: Option<AdapterKit>,
    pub sampled_fragments: u64,
    pub votes: Votes,
}

#[derive(Default)]
struct Support {
    count: u32,
    first: Option<usize>,
    varied: bool,
    full_span: u32,
}

#[derive(Default)]
struct Test([Support; 4]);

impl Test {
    fn vote(&mut self, kit: AdapterKit, start: usize, full: bool) {
        let support = &mut self.0[kit as usize];
        support.count += 1;
        support.varied |= *support.first.get_or_insert(start) != start;
        support.full_span += u32::from(full);
    }

    fn decide(&self, floor: u32, paired: bool, sampled_fragments: u64) -> AdapterSelection {
        let mut rank = AdapterKit::ALL;
        rank.sort_unstable_by_key(|&kit| std::cmp::Reverse(self.0[kit as usize].count));
        let top = &self.0[rank[0] as usize];
        let runner = self.0[rank[1] as usize].count;
        let status = if top.count == 0 {
            SelectionStatus::NoHits
        } else if top.count < floor {
            SelectionStatus::Insufficient
        } else if runner >= floor || top.count - runner < floor {
            SelectionStatus::Ambiguous
        } else if !paired && !top.varied && top.full_span < floor {
            SelectionStatus::Insufficient
        } else {
            SelectionStatus::Locked
        };
        let [truseq, nextera, mgi, elevate] = self.0.each_ref().map(|s| s.count);
        AdapterSelection {
            mode: SelectionMode::Auto,
            status,
            kit: (status == SelectionStatus::Locked).then_some(rank[0]),
            sampled_fragments,
            votes: Votes {
                truseq,
                nextera,
                mgi,
                elevate,
            },
        }
    }
}

pub(crate) struct Detector {
    single: Option<ReadRole>,
    meth: bool,
    sampled: u64,
    seen: HashSet<u128>,
    primary: Test,
    core: Test,
}

impl Detector {
    pub(crate) fn new(single: Option<ReadRole>, meth: bool) -> Self {
        Self {
            single,
            meth,
            sampled: 0,
            seen: HashSet::new(),
            primary: Test::default(),
            core: Test::default(),
        }
    }

    pub(crate) fn observe(&mut self, fragment: &FragmentRecords<'_>) {
        if self.sampled == DETECT_MAX_FRAGMENTS {
            return;
        }
        self.sampled += 1;
        if let Some(role) = self.single {
            let read = match role {
                ReadRole::R1 => fragment.r1,
                ReadRole::R2 => fragment.r2.expect("paired input"),
            };
            // A longer hit needs a core hit, but can resolve a multi-kit tie.
            let core = single_hit(read.sequence, role, 13);
            if matches!(core, ProbeResult::NoHit) {
                return;
            }
            let primary = single_hit(read.sequence, role, 16);
            if self.seen.insert(identity(fragment)) {
                for (hit, test) in [(primary, &mut self.primary), (core, &mut self.core)] {
                    if let ProbeResult::Single(kit, start, full) = hit {
                        test.vote(kit, start, full);
                    }
                }
            }
        } else if let Some(kit) = paired_hit(fragment, self.meth)
            && self.seen.insert(identity(fragment))
        {
            self.primary.vote(kit, 0, false);
        }
    }

    pub(crate) fn finish(self) -> AdapterSelection {
        if self.single.is_none() {
            return self.primary.decide(2, true, self.sampled);
        }
        let mut primary = self.primary.decide(3, false, self.sampled);
        let core = self.core.decide(8, false, self.sampled);
        // A second kit reaching either floor vetoes a lock, even when
        // its own fixed-position evidence would not suffice by itself.
        let contenders = (0..4)
            .filter(|&i| self.primary.0[i].count >= 3 || self.core.0[i].count >= 8)
            .count();
        if contenders > 1 {
            if primary.status == SelectionStatus::NoHits {
                return core;
            }
            primary.status = SelectionStatus::Ambiguous;
            primary.kit = None;
        }
        if primary.status == SelectionStatus::NoHits
            || (primary.status == SelectionStatus::Insufficient
                && matches!(
                    core.status,
                    SelectionStatus::Locked | SelectionStatus::Ambiguous
                ))
        {
            core
        } else {
            primary
        }
    }
}

fn identity(fragment: &FragmentRecords<'_>) -> u128 {
    let mut hash = Sha256::new();
    let mut buffer = [0; 256];
    for (role, read) in fragment.iter() {
        if role == ReadRole::R2 {
            hash.update([0xff]);
        }
        for chunk in read.sequence.chunks(buffer.len()) {
            let bytes = &mut buffer[..chunk.len()];
            bytes.copy_from_slice(chunk);
            bytes.make_ascii_uppercase();
            hash.update(bytes);
        }
    }
    u128::from_le_bytes(hash.finalize()[..16].try_into().unwrap())
}

enum ProbeResult {
    NoHit,
    Single(AdapterKit, usize, bool),
    MultiKit,
}

// All probes start with at least eight uppercase DNA bases. Clear the ASCII
// case bit in each lane, then compare the remaining bases only on a match.
fn probe_positions<'a>(read: &'a [u8], probe: &'a [u8]) -> impl Iterator<Item = usize> + 'a {
    let word = |s: &[u8]| u64::from_ne_bytes(s[..8].try_into().unwrap());
    let expected = word(probe);
    read.windows(probe.len())
        .enumerate()
        .filter_map(move |(pos, window)| {
            (word(window) & 0xdfdf_dfdf_dfdf_dfdf == expected
                && window[8..].eq_ignore_ascii_case(&probe[8..]))
            .then_some(pos)
        })
}

fn single_hit(read: &[u8], role: ReadRole, length: usize) -> ProbeResult {
    let mut hit = ProbeResult::NoHit;
    for kit in AdapterKit::ALL {
        for candidate in kit.candidates(role) {
            let probe = &candidate.sequence[..length];
            if let Some(start) = probe_positions(read, probe).next() {
                if matches!(hit, ProbeResult::Single(..)) {
                    return ProbeResult::MultiKit;
                }
                hit = ProbeResult::Single(kit, start, matches(&read[start..], candidate.sequence));
                break;
            }
        }
    }
    hit
}

fn paired_hit(fragment: &FragmentRecords<'_>, meth: bool) -> Option<AdapterKit> {
    let a = fragment.r1;
    let b = fragment.r2.expect("paired input");
    let left = &a.sequence[..a.sequence.len().min(b.sequence.len())];
    let score = if meth {
        overlap_score::<true>
    } else {
        overlap_score::<false>
    };
    let mut hit = None;
    for kit in AdapterKit::ALL {
        let found = kit.candidates(ReadRole::R1).iter().any(|candidate| {
            probe_positions(left, &candidate.sequence[..10]).any(|pos| {
                let right = &b.sequence[pos..pos + 10];
                kit.candidates(ReadRole::R2)
                    .iter()
                    .any(|r| right.eq_ignore_ascii_case(&r.sequence[..10]))
                    && (pos == 0
                        || score([a.sequence, b.sequence], [a.quality, b.quality], pos) > 0)
            })
        });
        if found && hit.replace(kit).is_some() {
            return None;
        }
    }
    hit
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::input::RawRecord;
    use AdapterKit::*;
    use SelectionStatus::*;

    fn observe(detector: &mut Detector, a: &[u8], b: Option<&[u8]>) {
        fn raw(sequence: &[u8]) -> RawRecord<'_> {
            RawRecord {
                header: b"@read",
                sequence,
                quality: &[b'I'; 256][..sequence.len()],
            }
        }
        detector.observe(&FragmentRecords {
            r1: raw(a),
            r2: b.map(raw),
        });
    }

    fn adapter(kit: AdapterKit, role: ReadRole) -> &'static [u8] {
        kit.candidates(role)[0].sequence
    }

    fn barcode(i: usize) -> [u8; 4] {
        std::array::from_fn(|j| b"ACGT"[(i >> (2 * j)) & 3])
    }

    #[test]
    fn dimers_and_short_inserts_support_each_kit_and_all_nextera_pairings() {
        for kit in AdapterKit::ALL {
            for left in kit.candidates(ReadRole::R1) {
                for right in kit.candidates(ReadRole::R2) {
                    for meth in [false, true] {
                        for (a, b) in [(b"".as_slice(), b"".as_slice()), (b"TAGACGCT", b"AGCGTCTA")]
                        {
                            let mut detector = Detector::new(None, meth);
                            for i in 0..2 {
                                let first = [a, left.sequence, &barcode(i)].concat();
                                let second = [b, right.sequence].concat();
                                observe(&mut detector, &first, Some(&second));
                            }
                            let result = detector.finish();
                            assert_eq!(result.kit, Some(kit), "{result:?}");
                            assert_eq!(result.status, Locked);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn internal_motifs_on_both_mates_do_not_establish_an_insert() {
        for meth in [false, true] {
            for overlap in [false, true] {
                let mut detector = Detector::new(None, meth);
                for i in 0..20 {
                    let mut state = (i + 1) as u64;
                    let mut sequence = || {
                        (0..100)
                            .map(|_| {
                                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                                b"ACGT"[(state >> 62) as usize]
                            })
                            .collect::<Vec<_>>()
                    };
                    let mut first = sequence();
                    let mut second = sequence();
                    for read in [&mut first, &mut second] {
                        read[60..70].copy_from_slice(b"AGATCGGAAG");
                    }
                    if overlap {
                        // The actual 120-base insert overlaps for 80 bases.
                        first[50..60].copy_from_slice(b"CTTCCGATCT");
                        for (target, &base) in second[20..].iter_mut().zip(first.iter().rev()) {
                            *target = match base {
                                b'A' => b'T',
                                b'T' => b'A',
                                b'C' => b'G',
                                _ => b'C',
                            };
                        }
                        assert_eq!(&second[60..70], b"AGATCGGAAG");
                    }
                    observe(&mut detector, &first, Some(&second));
                }
                let result = detector.finish();
                assert_eq!(result.status, NoHits);
                assert_eq!(result.votes, Votes::default());
                assert_eq!(result.kit, None);
            }
        }
    }

    #[test]
    fn sequence_identity_and_dominance_control_paired_votes() {
        for (wins, runner, expected) in [
            (1, 0, Insufficient),
            (2, 0, Locked),
            (2, 1, Ambiguous),
            (3, 1, Locked),
            (97, 3, Ambiguous),
        ] {
            let mut detector = Detector::new(None, false);
            for (kit, n) in [(Truseq, wins), (Mgi, runner)] {
                for i in 0..n {
                    let r1 = adapter(kit, ReadRole::R1);
                    let r2 = [adapter(kit, ReadRole::R2), &barcode(i)].concat();
                    observe(&mut detector, r1, Some(&r2));
                    if wins == 1 {
                        for _ in 1..100 {
                            observe(&mut detector, &r1.to_ascii_lowercase(), Some(&r2));
                        }
                    }
                }
            }
            let result = detector.finish();
            assert_eq!(result.votes.truseq, wins as u32);
            assert_eq!(result.votes.mgi, runner as u32);
            assert_eq!(result.status, expected);
            assert_eq!(result.kit, (expected == Locked).then_some(Truseq));
        }
    }

    #[test]
    fn single_mate_requires_varied_starts_or_full_matches_and_vetoes_conflicts() {
        let detect = |length, variable, conflict| {
            let mut detector = Detector::new(Some(ReadRole::R1), false);
            for i in 0..if length == 33 { 3 } else { 8 } {
                let start = if variable { i } else { 10 };
                let read = [
                    &barcode(i)[..],
                    &vec![b'C'; start],
                    &adapter(Truseq, ReadRole::R1)[..length],
                    b"TTGCTGGTGTTTGGCACGGG",
                ]
                .concat();
                observe(&mut detector, &read, None);
            }
            if conflict {
                for i in 0..8 {
                    let read = [&vec![b'G'; i][..], &adapter(Elevate, ReadRole::R1)[..13]].concat();
                    observe(&mut detector, &read, None);
                }
            }
            detector.finish()
        };
        assert_eq!(detect(16, false, false).status, Insufficient);
        assert_eq!(detect(33, false, false).kit, Some(Truseq));
        assert_eq!(detect(13, true, false).kit, Some(Truseq));
        assert_eq!(detect(33, false, true).status, Ambiguous);
    }

    #[test]
    fn probe_filter_matches_scalar_search_across_case_and_ambiguous_bases() {
        for length in [10, 13, 16] {
            let probe = &adapter(Truseq, ReadRole::R1)[..length];
            let mut read = [b"N".as_slice(), probe, &probe.to_ascii_lowercase()].concat();
            for i in 1..=length {
                for base in 0..=u8::MAX {
                    read[i] = base;
                    let expected = read
                        .windows(length)
                        .enumerate()
                        .filter_map(|(pos, window)| {
                            window.eq_ignore_ascii_case(probe).then_some(pos)
                        });
                    assert!(probe_positions(&read, probe).eq(expected));
                }
                read[i] = probe[i - 1];
            }
        }
    }

    #[test]
    fn longer_probe_can_resolve_a_multi_kit_core() {
        let role = ReadRole::R1;
        let mut detector = Detector::new(Some(role), false);
        for i in 0..3 {
            let read = [
                &barcode(i)[..],
                adapter(Truseq, role),
                &adapter(Mgi, role)[..13],
            ]
            .concat();
            observe(&mut detector, &read.to_ascii_lowercase(), None);
        }
        let selection = detector.finish();
        assert_eq!(selection.kit, Some(Truseq));
        assert_eq!(selection.votes.truseq, 3);
    }

    #[test]
    fn long_probe_can_start_after_the_first_core_or_in_another_candidate() {
        let role = ReadRole::R1;
        let core = &adapter(Nextera, role)[..13];
        for candidate in Nextera.candidates(role) {
            let mut detector = Detector::new(Some(role), false);
            for i in 0..3 {
                let read = [core, b"NNN", candidate.sequence, &barcode(i)].concat();
                observe(&mut detector, &read, None);
            }
            let result = detector.finish();
            assert_eq!(result.kit, Some(Nextera));
            assert_eq!(result.votes.nextera, 3);
        }
    }

    #[test]
    fn no_vote_when_two_kits_match_the_same_test() {
        let a = [adapter(Truseq, ReadRole::R1), adapter(Mgi, ReadRole::R1)].concat();
        assert!(matches!(
            [13, 16].map(|len| single_hit(&a, ReadRole::R1, len)),
            [ProbeResult::MultiKit, ProbeResult::MultiKit]
        ));
        let mut single = Detector::new(Some(ReadRole::R1), false);
        observe(&mut single, &a, None);
        assert_eq!(single.finish().status, NoHits);
        // Palindromic prefix at the second candidate gives positive geometry.
        let a = b"AGATCGGAAGCTTCCGATCTAAGTCGGAGG";
        let b = b"AGATCGGAAGCTTCCGATCTAAGTCGGATC";
        let mut detector = Detector::new(None, false);
        observe(&mut detector, a, Some(b));
        assert_eq!(detector.finish().status, NoHits);
    }
}
