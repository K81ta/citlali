//! Complete cheap posting runs, then query the unresolved mate at a
//! fixed batch of physical anchor positions. Window lookups never advance
//! the cursors that certify exhaustive coverage.
use super::*;
use crate::search::meth::TagRun;

// Inverse of the worst-case midpoint recurrence. Entry p is the shortest
// posting list on which the tree can reserve at least p comparisons.
// Split p between children by min-plus convolution, then merge the jumps
// of the parent's bit length. Only costs through the first excess matter.
struct Reservation {
    last: (usize, Vec<usize>),
    budget: usize,
    longest: usize,
}

// Bound the shared prefix independently of input size or diagnostic
// settings. A larger batch or budget uses the per-query table below.
const SHARED_ROWS: usize = 256;
const SHARED_BUDGET: usize = 1536;

impl Reservation {
    fn new(budget: usize, longest: usize) -> Self {
        Self {
            last: (0, vec![0]),
            budget,
            longest,
        }
    }
    fn reserve(&mut self, a: usize, m: usize) -> usize {
        // Each threshold depends only on the tree size. Neither truncating
        // larger thresholds nor omitting costs above the first excess can
        // change a usable entry. Share that prefix across ordinary batches.
        fn shared(a: usize) -> &'static [usize] {
            use std::sync::OnceLock;
            // Store the prefix inline so the first worker to build a
            // row retains no heap allocation after its batch is dropped.
            type Row = [usize; SHARED_BUDGET + 2];
            static TABLE: [OnceLock<Row>; SHARED_ROWS] = [const { OnceLock::new() }; SHARED_ROWS];
            if a == 0 {
                return &[0];
            }
            let row = TABLE[a].get_or_init(|| {
                let values = thresholds(
                    shared(a / 2),
                    shared((a - 1) / 2),
                    SHARED_BUDGET,
                    usize::MAX - 1,
                );
                let mut row = [usize::MAX; SHARED_BUDGET + 2];
                row[..values.len()].copy_from_slice(&values);
                row
            });
            &row[..row.partition_point(|&x| x != usize::MAX)]
        }
        if self.budget <= SHARED_BUDGET && a < SHARED_ROWS && m < usize::MAX {
            return shared(a).partition_point(|&x| x <= m) - 1;
        }
        self.local(a).partition_point(|&x| x <= m) - 1
    }

    fn local(&mut self, a: usize) -> &[usize] {
        // A balanced tree has at most two consecutive subtree sizes
        // on each level. Build both parents, then retire both children.
        // Only the last root is reused across the two posting lists.
        fn adjacent(a: usize, budget: usize, longest: usize) -> (Vec<usize>, Vec<usize>) {
            if a == 1 {
                return (vec![0], thresholds(&[0], &[0], budget, longest));
            }
            let (small, large) = adjacent(a / 2, budget, longest);
            let row = |l: &[usize], r: &[usize]| thresholds(l, r, budget, longest);
            let mixed = row(&small, &large);
            if a.is_multiple_of(2) {
                (row(&small, &small), mixed)
            } else {
                (mixed, row(&large, &large))
            }
        }
        if self.last.0 != a {
            self.last = (0, vec![0]);
            if a != 0 {
                self.last = (a, adjacent(a, self.budget, self.longest).1);
            }
        }
        &self.last.1
    }
}

fn thresholds(l: &[usize], r: &[usize], budget: usize, longest: usize) -> Vec<usize> {
    let n = (l.len() + r.len() - 1).min(budget + 2);
    let mut children = Vec::with_capacity(n + usize::BITS as usize);
    children.resize(n, usize::MAX);
    for (i, &x) in l.iter().take(children.len()).enumerate() {
        for (v, &y) in children[i..].iter_mut().zip(r) {
            *v = (*v).min(x.saturating_add(y));
        }
    }
    children.retain(|&n| n <= longest);
    children.extend(
        (0..usize::BITS)
            .map(|shift| 1usize << shift)
            .take_while(|&n| n <= longest),
    );
    children.sort_unstable();
    children.truncate(budget + 2);
    children
}

#[derive(Clone, Copy)]
struct Anchor {
    id: usize,
    start: i64,
    len: i64,
    score: i32,
    arm: Arm,
}

impl Anchor {
    fn window(self, right: bool, n: i64, gap: u64, displacement: i64) -> Range<i128> {
        let begin = i128::from(self.start);
        let end = begin + i128::from(self.len);
        let mut lo = begin - i128::from(n) + 1;
        let mut hi = end;
        if right {
            hi += i128::from(gap) + 1;
        } else {
            lo -= i128::from(gap) + 1;
        }
        lo - i128::from(displacement)..hi + i128::from(displacement)
    }

    fn postings(
        self,
        ctx: MapperRunContext<'_>,
        right: bool,
        n: i64,
        gap: u64,
        k: usize,
    ) -> Range<u64> {
        let c = &ctx.reference.contigs()[self.id];
        let shift = (2 * banded_sw::W + 4) as i64 + n + self.len;
        let w = self.window(right, n, gap, shift);
        let raw =
            |x: i128| c.base_offset + (x + k as i128).clamp(0, i128::from(c.base_length)) as u64;
        raw(w.start)..raw(w.end)
    }
}

fn anchors(q: &Query, ctx: MapperRunContext<'_>) -> Vec<Anchor> {
    let contigs = ctx.reference.contigs();
    let mut out = Vec::with_capacity(q.candidate_count());
    for a in &q.arms {
        let mut profile =
            (ctx.mode == AnalysisMode::Meth).then(|| NeutralProfile::new(&a.read, ctx.reference));
        for c in &a.candidates {
            let x = c.projected_start;
            let Some(id) = contigs
                .partition_point(|c| c.base_offset as i64 <= x)
                .checked_sub(1)
            else {
                continue;
            };
            let score = if let Some([score, _]) = profile.as_mut().and_then(|p| p.score(x, 24)) {
                score
            } else if ctx.mode == AnalysisMode::Meth {
                let Outcome::Complete(ev) = a.read.verify(ctx.reference, x, u32::MAX) else {
                    continue;
                };
                residual::neutral_score(&a.read, x, &ev, ctx.reference)
            } else if c.state == State::Scored {
                q.perfect() + c.score
            } else {
                continue;
            };
            if score >= 24 {
                out.push(Anchor {
                    id,
                    start: x - contigs[id].base_offset as i64,
                    len: q.raw.len() as i64,
                    score,
                    arm: a.read.arm,
                });
            }
        }
    }
    out.sort_unstable_by_key(|h| {
        let c = &contigs[h.id];
        (
            Reverse(h.score),
            c.m5,
            h.start,
            h.arm.orientation as u8,
            h.arm.chemistry as u8,
            &c.name,
            c.base_length,
        )
    });
    out
}

fn selected(s: &Search) -> Vec<Run> {
    let disjoint = |i: usize, j: usize| {
        let (a, b) = (s.keys[i], s.keys[j]);
        a.start() > b.dependency_end() || b.start() > a.dependency_end()
    };
    for (i, first) in s.runs.iter().enumerate() {
        if let Some(next) = s.runs[i + 1..].iter().find(|k| disjoint(first.0, k.0)) {
            return vec![first.clone(), next.clone()];
        }
    }
    s.runs.iter().take(2).cloned().collect()
}

fn batch_size(runs: &[Run], budget: usize, count: usize) -> (usize, usize) {
    if count == 0 {
        return (0, 0);
    }
    let mut table = Reservation::new(budget, runs.iter().map(|(_, r)| r.len()).max().unwrap());
    let mut cost = |a: usize| {
        // Assign floor(m/a) postings to each of the a nodes. Every
        // subtree then has at least that many, so even this one legal
        // split can rule out a batch before constructing a large row.
        if a >= SHARED_ROWS
            && runs
                .iter()
                .map(|(_, r)| a * (1 + (usize::BITS - (r.len() / a).leading_zeros()) as usize))
                .sum::<usize>()
                > budget
        {
            return budget + 1;
        }
        runs.iter()
            .map(|(_, r)| table.reserve(a, r.len()) + a)
            .sum::<usize>()
    };
    let mut lo = 0;
    let mut hi = count.min(budget / runs.len()) + 1;
    while lo + 1 < hi {
        let mid = (lo + hi) / 2;
        if cost(mid) <= budget {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo, cost(lo))
}

fn collect(s: &mut Search, ctx: MapperRunContext<'_>, mut starts: Vec<i64>) {
    starts.sort_unstable();
    starts.dedup();
    let mut known = Vec::with_capacity(s.candidates.len());
    known.extend(
        s.candidates
            .iter()
            .filter(|c| c.state != State::Pruned)
            .map(|c| c.projected_start),
    );
    known.sort_unstable();
    s.candidates
        .retain(|c| c.state != State::Pruned || starts.binary_search(&c.projected_start).is_err());
    // Replace pruned rows before reserving. Only genuinely new starts
    // need capacity, even if the window repeats the entire initial table.
    starts.retain(|start| known.binary_search(start).is_err());
    s.candidates.reserve_exact(starts.len());
    let mut best = s.loss();
    let mut cursor = crate::search::ContigCursor::new(ctx.reference);
    let len = s.read.bases().len() as u64;
    for start in starts {
        // Neutral ranking consumes both alphabets together. Only the
        // contig boundary is needed to distinguish a partial diagonal.
        let (score, state) = if ctx.mode == AnalysisMode::Meth {
            let inside = start >= 0 && cursor.locate(start as u64, len).is_some();
            (
                0,
                if inside {
                    State::Pending
                } else {
                    State::OutsideContig
                },
            )
        } else {
            match s.read.verify(ctx.reference, start, u32::MAX) {
                Outcome::Complete(ev) => {
                    let loss = ev.cost as i32;
                    if best.is_none_or(|b| b > loss) {
                        s.decision.residual = loss != 0;
                        s.decision.winner = Some((start, ev));
                        best = Some(loss);
                    }
                    (-loss, State::Scored)
                }
                Outcome::OutsideContig => (0, State::OutsideContig),
                Outcome::OverLimit => unreachable!(),
            }
        };
        s.candidates.push(Candidate {
            projected_start: start,
            arm: s.read.arm,
            score,
            trim: 0,
            state,
        });
    }
}

fn full(s: &mut Search, ctx: MapperRunContext<'_>, share: usize) -> SearchResult<()> {
    s.price(ctx, true);
    // Use the same cursor and split accounting as proof refinement.
    // A nonempty list is not a pruning event. At the discovery floor
    // neutral verification keeps every in-contig start for flank ranking.
    let plan = RepeatPlan::affordable(&s.runs, share.saturating_sub(s.continued));
    let mut quota = plan.cost;
    s.consume(ctx, &plan, 24, &mut quota)?;
    s.decision.certificate.certified = false;
    s.decision.rescue.uncertain = s.decision.capped;
    s.decision.rescue.exhausted = s.decision.capped;
    s.update_representative_loss(ctx);
    Ok(())
}

fn query_mate(
    s: &mut Search,
    ctx: MapperRunContext<'_>,
    gap: u64,
    first: bool,
    anchors: &[Anchor],
    share: usize,
) -> SearchResult<()> {
    let index = search_index(ctx, s.read.arm);
    let arm = s.read.arm;
    let right = first == (arm.orientation == GenomicOrientation::Reverse);
    let runs = selected(s);
    let probes = config().probe_budget;
    let budget = probes + share.saturating_sub(s.continued);
    let mut starts = Vec::with_capacity(budget);
    let n = s.read.bases().len() as i64;
    // Preserve the first occurrence and original rank of each window.
    let mut own = Vec::with_capacity(anchors.len());
    own.extend(anchors.iter().enumerate().filter_map(|(rank, a)| {
        (a.arm.orientation == arm.orientation && (ctx.mode == AnalysisMode::Meth || arm == a.arm))
            .then_some(rank)
    }));
    own.sort_unstable_by_key(|&i| (anchors[i].id, anchors[i].start, i));
    own.dedup_by_key(|&mut i| (anchors[i].id, anchors[i].start));
    own.sort_unstable();
    let (count, reserved) = batch_size(&runs, budget, own.len());
    let mut remaining = budget - reserved;
    if count != 0 {
        let mut windows = Vec::with_capacity(count * runs.len());
        for (j, (i, r)) in runs.iter().enumerate() {
            let k = s.keys[*i].start();
            let mut lower = Vec::with_capacity(count);
            for (rank, &i) in own[..count].iter().enumerate() {
                let w = anchors[i].postings(ctx, right, n, gap, k);
                lower.push((w.start, rank, 0));
                windows.push((rank, j, w.end, k, r.end));
            }
            lower.sort_unstable();
            index.batch_lower_bounds(r.clone(), &mut lower);
            for (_, rank, at) in lower {
                windows[j * count + rank].4 = at;
            }
        }
        windows.sort_unstable();
        for (_, j, end, k, mut pos) in windows {
            // The initial read is already reserved, including at the sentinel.
            loop {
                if pos == runs[j].1.end {
                    break;
                }
                let x = index.coord_at(pos);
                if x >= end {
                    break;
                }
                starts.push(x as i64 - k as i64);
                if remaining == 0 {
                    break;
                }
                remaining -= 1;
                pos += 1;
            }
        }
    } else if s.candidates.is_empty() && remaining != 0 {
        // Both ends can lack an anchor. Bound the old intersection and
        // reserve a single representative even if it comes back empty.
        let run = |i: usize| TagRun {
            range: runs[i].1.clone(),
            read_offset: s.keys[runs[i].0].start(),
        };
        remaining -= 1;
        if runs.len() > 1 {
            index.intersect_tag_runs(
                run(0),
                run(1),
                &mut remaining,
                config().candidate_cap,
                |x| starts.push(x),
            )?;
            s.decision.intersected = true;
        }
        if starts.is_empty() {
            starts.push(index.projected_at(runs[0].1.start, s.keys[runs[0].0].start())?);
        } else {
            remaining += 1;
        }
    }
    let charged = budget - remaining;
    s.continued += charged.saturating_sub(probes);
    debug_assert!(s.continued <= share);
    #[cfg(feature = "diagnostics")]
    {
        s.decision.words[2] += charged;
    }
    debug_assert!(starts.len() <= budget);
    collect(s, ctx, starts);
    Ok(())
}

pub(in super::super) fn window_bytes(
    anchors: usize,
    one: usize,
    arm: usize,
    budget: usize,
) -> usize {
    let indices = size_of::<usize>();
    let table = 4 * (budget.max(SHARED_BUDGET) + 2 + usize::BITS as usize) * indices + indices;
    let windows = budget
        * (size_of::<(usize, usize, u64, usize, usize)>() + size_of::<(u64, usize, usize)>());
    let collect = arm * (size_of::<i64>() + size_of::<Candidate>());
    anchors * size_of::<Anchor>()
        + one * indices
        + 2 * size_of::<Run>()
        + budget * size_of::<i64>()
        + table.max(windows).max(collect)
}

// Return the fragment credit still available to continuation and proof
// refinement. Non-directional discovery has private per-arm allowances.
pub(in super::super) fn coordinate(
    [a, b]: [&mut Query; 2],
    ctx: MapperRunContext<'_>,
    gap: u64,
) -> SearchResult<usize> {
    discover_pair([a, b], ctx, gap)?;
    let mut budget = continuation_budget();
    if ctx.mode != AnalysisMode::Meth {
        for s in a.arms.iter().chain(&b.arms) {
            budget -= s.continued;
        }
    }
    Ok(budget)
}

fn discover_pair([a, b]: [&mut Query; 2], ctx: MapperRunContext<'_>, gap: u64) -> SearchResult<()> {
    let active = |s: &Search| s.decision.capped && !s.decision.overflow && !s.runs.is_empty();
    let arms = a.arms.iter().chain(&b.arms).filter(|s| active(s)).count();
    if arms == 0 {
        return Ok(());
    }
    let share = if ctx.mode == AnalysisMode::Meth {
        arm_budget()
    } else {
        continuation_budget() / arms
    };
    for s in a.arms.iter_mut().chain(&mut b.arms) {
        if active(s) {
            full(s, ctx, share)?;
        }
    }
    // Freeze both sets before spending either direction's private credit.
    let for_mate = |q: &Query, mate: &Query| {
        if mate.arms.iter().any(active) {
            anchors(q, ctx)
        } else {
            Vec::new()
        }
    };
    let [left, right] = [for_mate(a, b), for_mate(b, a)];
    for (side, first, other) in [(a, true, right), (b, false, left)] {
        for s in &mut side.arms {
            if active(s) {
                query_mate(s, ctx, gap, first, &other, share)?;
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn reservation_matches_full_split_recurrence() {
        let mut table = Reservation::new(4096, 2135);
        let mut rows = vec![vec![0; 61]; 20];
        for a in 1..20 {
            for m in 1..=60usize {
                rows[a][m] = m.ilog2() as usize
                    + 1
                    + (0..=m)
                        .map(|i| rows[a / 2][i] + rows[(a - 1) / 2][m - i])
                        .max()
                        .unwrap();
                assert_eq!(table.reserve(a, m), rows[a][m]);
            }
        }
        assert_eq!([2103, 2135].map(|m| table.reserve(56, m)), [456, 457]);
        assert_eq!([2103, 2135].map(|m| table.reserve(285, m)), [1678, 1682]);
    }

    #[test]
    fn shared_reservations_and_large_batch_rejection_match_local_rows() {
        let mut local = Reservation::new(SHARED_BUDGET, 32768);
        for a in [0, 1, 2, 17, 56, 97, SHARED_ROWS - 1, SHARED_ROWS] {
            for m in [0, 1, 2, 31, 32, 33, 2103, 2135, 32768] {
                let expected = local.local(a).partition_point(|&x| x <= m) - 1;
                assert_eq!(local.reserve(a, m), expected);
            }
        }
        for m in [1, 512, 32768] {
            let runs = [(0, 0..m)];
            let mut lo = 0;
            let mut hi = 601;
            let mut cost = |a| local.local(a).partition_point(|&x| x <= m) - 1 + a;
            while lo + 1 < hi {
                let mid = (lo + hi) / 2;
                if cost(mid) <= SHARED_BUDGET {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            assert_eq!(batch_size(&runs, SHARED_BUDGET, 600), (lo, cost(lo)));
        }
    }

    #[test]
    fn both_directions_include_overlap_and_allow_signed_starts() {
        let a = Anchor {
            id: 1,
            start: 4,
            len: 100,
            score: 200,
            arm: Arm {
                orientation: GenomicOrientation::Forward,
                chemistry: ChemistryComparison::C2T,
            },
        };
        assert_eq!(a.window(true, 90, 500, 0), -85..605);
        assert_eq!(a.window(false, 90, 500, 0), -586..104);
        for x in -700..700i64 {
            let b = Anchor {
                start: x,
                len: 90,
                ..a
            };
            assert_eq!(
                a.window(true, 90, 500, 0).contains(&i128::from(x)),
                b.window(false, 100, 500, 0).contains(&4)
            );
        }
    }

    #[test]
    fn mate_windows_recover_late_copies_without_certifying_unread_runs() {
        use super::super::super::tests::{pair, TEMPLATE};
        use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
        use crate::search::{SearchIndex, SearchSpace};
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("index");
        let fasta = dir.path().join("ref.fa");
        let mut genome = b">repeat\n".to_vec();
        genome.extend(TEMPLATE[..75].repeat(1600));
        genome.extend(b"\n>origin\n");
        genome.extend(TEMPLATE);
        genome.push(b'\n');
        std::fs::write(&fasta, genome).unwrap();
        crate::reference::prepare_reference(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let indexes = SearchSpace::ALL.map(|s| SearchIndex::open(&root, s, &reference).unwrap());
        let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
        let ctx = MapperRunContext {
            reference: &reference,
            index: &indexes,
            mode: AnalysisMode::Meth,
            interpreter,
        };
        let mut expected = None;
        let offset = reference.contigs()[1].base_offset;
        for converted in [false, true] {
            let mut read = TEMPLATE.to_vec();
            if converted {
                for b in &mut read {
                    if *b == b'C' {
                        *b = b'T';
                    }
                }
            }
            let batch = pair(&read, 75, &[]);
            let raw = batch.fragment(0).unwrap();
            let mut job = Job::new(raw, interpreter.interpret_meth(raw));
            let mut pipeline = Pipeline::default();
            pipeline
                .search(std::slice::from_mut(&mut job), ctx)
                .unwrap();
            let [left, right] = job.parts.as_mut_slice() else {
                panic!()
            };
            let arm = Arm {
                orientation: GenomicOrientation::Forward,
                chemistry: ChemistryComparison::C2T,
            };
            let search = left.arms.iter().find(|s| s.read.arm == arm).unwrap();
            assert!(search.candidates.is_empty());
            let a = Anchor {
                id: 1,
                start: 85,
                len: 75,
                score: 150,
                arm,
            };
            assert!(a.postings(ctx, false, 75, 500, 17).contains(&(offset + 14)));
            assert_eq!(
                coordinate([left, right], ctx, 500).unwrap(),
                continuation_budget()
            );
            let s = left.arms.iter().find(|s| s.read.arm == arm).unwrap();
            assert!(
                s.decision.capped && s.decision.rescue.uncertain && s.decision.rescue.exhausted
            );
            assert_eq!(selected(s).len(), 2);
            assert!(s
                .candidates
                .iter()
                .any(|c| c.projected_start == offset as i64));
            assert!(s.continued <= arm_budget());
            let actual = (s.continued, s.candidates.clone());
            assert_eq!(expected.get_or_insert_with(|| actual.clone()), &actual);
            assert!(pipeline
                .place(left, ctx, &mut Events::default())
                .unwrap()
                .unseen
                .is_some());
        }
    }

    #[test]
    fn discovery_and_refinement_share_the_cursor_but_not_the_proof_budget() {
        use super::super::super::tests::{pair, TEMPLATE};
        use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
        use crate::search::{SearchIndex, SearchSpace};
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("index");
        let fasta = dir.path().join("ref.fa");
        std::fs::write(
            &fasta,
            [b">repeat\n".as_slice(), &TEMPLATE.repeat(100), b"\n"].concat(),
        )
        .unwrap();
        crate::reference::prepare_reference(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let indexes = SearchSpace::ALL.map(|s| SearchIndex::open(&root, s, &reference).unwrap());
        let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
        let ctx = MapperRunContext {
            reference: &reference,
            index: &indexes,
            mode: AnalysisMode::Meth,
            interpreter,
        };
        let batch = pair(TEMPLATE, 75, &[]);
        let raw = batch.fragment(0).unwrap();
        let mut job = Job::new(raw, interpreter.interpret_meth(raw));
        Pipeline::default()
            .search(std::slice::from_mut(&mut job), ctx)
            .unwrap();
        let q = &mut job.parts[0];
        q.arms.retain(|s| {
            s.read.arm.orientation == GenomicOrientation::Forward
                && s.read.arm.chemistry == ChemistryComparison::C2T
        });
        let s = &mut q.arms[0];
        s.price(ctx, true);
        let first = s.runs[0].1.len();
        assert!(first > 0 && s.runs.len() > 1);
        full(s, ctx, first).unwrap();
        assert_eq!(s.continued, first);
        assert_eq!(s.split_pruned, 0);
        assert!(s.decision.capped);
        assert_eq!(s.candidates.len(), first);
        assert!(s.candidates.iter().all(|c| c.state == State::Pending));
        let rest = s.runs.iter().map(|(_, r)| r.len()).sum::<usize>();
        // An intersection sampled a prefix. Even if a single remaining
        // run cannot certify the whole margin, spend its exact cost to
        // check for a stronger independent copy beyond that prefix.
        let next = s.runs[0].1.len();
        assert!(next < rest);
        s.decision.intersected = true;
        assert!(q.separated);
        let mut quota = rest;
        let mut budget = next;
        q.refine(
            ctx,
            [q.perfect(); 2],
            q.perfect(),
            false,
            &mut budget,
            &mut quota,
        )
        .unwrap();
        assert_eq!(budget, 0);
        assert_eq!(q.arms[0].continued, first + next);
        assert!(q.arms[0].decision.capped);
        budget = rest - next;
        q.refine(
            ctx,
            [q.perfect(); 2],
            q.perfect(),
            true,
            &mut budget,
            &mut quota,
        )
        .unwrap();
        assert_eq!(budget, 0);
        let s = &q.arms[0];
        assert_eq!(s.continued, first + rest);
        assert!(s.runs.is_empty() && !s.decision.capped);
        assert_eq!(s.split_pruned, 0);
        assert_eq!(s.candidates.len(), first);
    }

    #[test]
    fn coordinated_refinement_spends_only_the_unused_fragment_credit() {
        use super::super::super::tests::{pair, TEMPLATE};
        use crate::fragment::{adapters::MateAdapter, FragmentInterpreter};
        use crate::search::{SearchIndex, SearchSpace};
        use GenomicOrientation::{Forward, Reverse};
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("index");
        let fasta = dir.path().join("ref.fa");
        let mut genome = b">repeat\n".to_vec();
        genome.extend([&TEMPLATE[..50], &[b'N'; 25]].concat().repeat(1500));
        genome.extend(TEMPLATE[..75].repeat(1000));
        genome.extend(b"\n>opposite\n");
        let opposite = TEMPLATE[85..]
            .iter()
            .rev()
            .copied()
            .map(crate::output::complement_base)
            .collect::<Vec<_>>();
        genome.extend(opposite.repeat(500));
        genome.push(b'\n');
        std::fs::write(&fasta, genome).unwrap();
        crate::reference::prepare_reference(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let indexes = SearchSpace::ALL.map(|s| SearchIndex::open(&root, s, &reference).unwrap());
        let interpreter = FragmentInterpreter::new([MateAdapter::None; 2]);
        let batch = pair(TEMPLATE, 75, &[]);
        let raw = batch.fragment(0).unwrap();
        for mode in [
            AnalysisMode::Dna,
            AnalysisMode::MethDirectional,
            AnalysisMode::MethPbat,
        ] {
            let ctx = MapperRunContext {
                reference: &reference,
                index: &indexes,
                mode,
                interpreter,
            };
            for flanks in [false, true] {
                let mut job = Job::new(raw, interpreter.interpret_meth(raw));
                Pipeline::default()
                    .search(std::slice::from_mut(&mut job), ctx)
                    .unwrap();
                let [left, right] = job.parts.as_mut_slice() else {
                    panic!()
                };
                // Isolate two arms without a compatible anchor. A single
                // run uses a representative, two use a capped intersection.
                for (q, orientation, length, count) in [
                    (&mut *left, Forward, 2500, if flanks { 1 } else { 2 }),
                    (&mut *right, Reverse, 500, 1),
                ] {
                    q.arms.retain(|a| a.read.arm.orientation == orientation);
                    let s = &mut q.arms[0];
                    s.price(ctx, true);
                    s.runs.retain(|(_, r)| r.len() == length);
                    s.runs.sort_by_key(|r| r.0);
                    s.runs.truncate(count);
                    assert_eq!(s.runs.len(), count, "{mode:?} {orientation:?}");
                    s.keys = s.runs.iter().map(|(i, _)| s.keys[*i]).collect();
                    for (i, r) in s.runs.iter_mut().enumerate() {
                        r.0 = i;
                    }
                    s.candidates.clear();
                    s.decision.intersected = false;
                }
                #[cfg(feature = "diagnostics")]
                let probes = left.arms[0].decision.words[2];
                let mut budget = coordinate([left, right], ctx, 500).unwrap();
                #[cfg(feature = "diagnostics")]
                assert_eq!(
                    left.arms[0].decision.words[2] - probes,
                    if flanks {
                        1
                    } else {
                        2 * config().candidate_cap
                    }
                );
                assert_eq!(budget, continuation_budget() - 500);
                assert_eq!(right.arms[0].continued, 500);
                assert_eq!(left.arms[0].continued, 0);
                assert_eq!(left.arms[0].decision.intersected, !flanks);
                assert_eq!(
                    left.arms[0].candidates.len(),
                    if flanks { 1 } else { config().candidate_cap }
                );
                let mut quota = 2 * arm_budget();
                left.refine(ctx, [18; 2], 18, flanks, &mut budget, &mut quota)
                    .unwrap();
                assert_eq!(left.arms[0].continued, 2500);
                assert_eq!(budget, continuation_budget() - 3000);
                assert_eq!(left.arms[0].decision.capped, !flanks);
                assert!(left.arms[0]
                    .candidates
                    .iter()
                    .any(|c| c.score == 0 && c.state == State::Scored));
            }
        }
    }

    #[test]
    fn a_batch_reserves_the_first_probe_on_both_strands() {
        let runs = [(0, 0..2103), (1, 0..2135)];
        assert_eq!(batch_size(&runs, 1025, 56), (56, 1025));
        assert!(batch_size(&runs, 1024, 56).0 < 56);
        for (first, orientation) in [
            (true, GenomicOrientation::Forward),
            (false, GenomicOrientation::Reverse),
        ] {
            let a = Anchor {
                id: 1,
                start: 85,
                len: 75,
                score: 150,
                arm: Arm {
                    orientation,
                    chemistry: ChemistryComparison::C2T,
                },
            };
            assert_eq!(
                a.window(
                    first == (orientation == GenomicOrientation::Reverse),
                    75,
                    500,
                    0
                ),
                -490..160
            );
        }
    }
}
