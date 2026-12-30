//! Observe the complete worker, including old capacity during reallocation.
//! Fixture data and the shared reference belong to separate accounts.
use super::super::{InputReader, MappingWorkers, MemoryBudget, WorkerScratch};
use super::*;
use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;
use std::sync::atomic::AtomicBool;

#[derive(Default, Clone, Copy, Debug)]
struct Heap {
    live: usize,
    peak: usize,
    underflow: bool,
    initial_credit: usize,
    credit: usize,
    excess: usize,
}

thread_local! {
    static MEASURE: Cell<Option<Heap>> = const { Cell::new(None) };
}

pub(in crate::mapper::runtime) fn credit(bytes: usize) {
    if let Some(mut h) = MEASURE.get() {
        if h.initial_credit == 0 {
            h.initial_credit = bytes;
        }
        h.credit = bytes;
        MEASURE.set(Some(h));
    }
}

fn account(add: usize, remove: usize) {
    let _ = MEASURE.try_with(|cell| {
        if let Some(mut h) = cell.get() {
            h.live = h.live.saturating_add(add);
            h.peak = h.peak.max(h.live);
            h.excess = h.excess.max(h.live.saturating_sub(h.credit));
            h.underflow |= h.live < remove;
            h.live = h.live.saturating_sub(remove);
            cell.set(Some(h));
        }
    });
}

#[global_allocator]
static ALLOCATOR: Counting = Counting;
struct Counting;

// SAFETY: Every operation delegates unchanged to System. Accounting touches
// only constant-initialized thread-local integers, without allocating.
unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        let p = unsafe { System.alloc(layout) };
        if !p.is_null() {
            account(layout.size(), 0);
        }
        p
    }

    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        let p = unsafe { System.alloc_zeroed(layout) };
        if !p.is_null() {
            account(layout.size(), 0);
        }
        p
    }

    unsafe fn realloc(&self, p: *mut u8, layout: Layout, size: usize) -> *mut u8 {
        let p = unsafe { System.realloc(p, layout, size) };
        if !p.is_null() {
            account(size, layout.size());
        }
        p
    }

    unsafe fn dealloc(&self, p: *mut u8, layout: Layout) {
        unsafe { System.dealloc(p, layout) }
        account(0, layout.size());
    }
}

#[test]
fn worker_credit_covers_live_and_peak_capacity() {
    let mut generate = random_bases(7653);
    let repeat = generate(420);
    let unique = generate(1300);
    let fixture = Pairs::new(&[repeat.repeat(1070), unique.clone()].concat());
    let indexes = crate::search::SearchSpace::ALL.map(|space| {
        SearchIndex::open(
            &fixture.dir.path().join("reference.ref"),
            space,
            &fixture.reference,
        )
        .unwrap()
    });
    let input = |n: usize, copies: usize| {
        let paths = ["a.fq", "b.fq"].map(|x| fixture.dir.path().join(x));
        for (m, path) in paths.iter().enumerate() {
            let mut reads = Vec::new();
            for i in 0..copies {
                let mut bases = match (i % 4, m) {
                    (0, _) | (1, 0) => repeat[..n].to_vec(),
                    (2, 0) => unique[..n].to_vec(),
                    (2, _) => unique[n / 2..n / 2 + n].to_vec(),
                    (_, 0) => unique[100..100 + n].to_vec(),
                    _ => unique[800..800 + n].to_vec(),
                };
                if m == 1 {
                    bases = reverse_complement(&bases);
                    if i % 4 == 2 {
                        bases[n / 2] = crate::output::complement_base(bases[n / 2]);
                    }
                }
                reads.extend(format!("@p{i}\n").bytes());
                reads.extend(bases);
                reads.extend(b"\n+\n");
                reads.extend(std::iter::repeat_n(b'I', n));
                reads.push(b'\n');
            }
            fs::write(path, reads).unwrap();
        }
        InputReader::new(vec![FastqInput::paired(&paths[0], &paths[1])], 1 << 20)
            .unwrap()
            .next_batch()
            .unwrap()
            .unwrap()
    };
    let batches = [
        input(85, 65),
        input(383, 4),
        input(384, 4),
        input(385, 4),
        input(32, 1),
    ];
    for (mode, gap, workers, limit) in [
        (AnalysisMode::Dna, 4096, 1, 4),
        (AnalysisMode::MethDirectional, 4097, 4, 16),
        (AnalysisMode::Meth, 4096, 4, 8),
        (AnalysisMode::Meth, 4097, 1, 16),
        #[cfg(feature = "diagnostics")]
        (AnalysisMode::Meth, 4097, 4, 256),
    ] {
        #[cfg(feature = "diagnostics")]
        crate::diagnostics::TEST_ENLARGE.set(limit == 256);
        let memory = MemoryBudget::new(limit << 20).unwrap();
        let stop = AtomicBool::new(false);
        let worker = MappingWorkers {
            bam_enabled: true,
            context: MapperRunContext {
                reference: &fixture.reference,
                index: &indexes,
                mode,
                interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
            },
            config: RuntimeConfig {
                max_mate_gap: gap,
                worker_count: workers,
                ..config(limit << 20)
            },
            progress_reserve_bytes: 0,
            memory: &memory,
            mapper_stats: None,
            cancelled: &stop,
        };
        let mut scratch = WorkerScratch::default();
        if limit == 4 {
            let tiny = MemoryBudget::new(256 << 10).unwrap();
            let denied = MappingWorkers {
                bam_enabled: true,
                config: config(256 << 10),
                memory: &tiny,
                context: worker.context,
                progress_reserve_bytes: 0,
                mapper_stats: None,
                cancelled: &stop,
            };
            MEASURE.set(Some(Heap::default()));
            let err = denied.map_batch(&batches[0], &mut scratch, |_, _| unreachable!());
            let h = MEASURE.take().unwrap();
            assert!(
                matches!(err, Err(RuntimeError::MemoryRequestTooLarge { .. })),
                "{err:?}"
            );
            assert_eq!((h.peak, tiny.snapshot().current_bytes), (0, 0));
            scratch = WorkerScratch::default();
        }
        MEASURE.set(Some(Heap::default()));
        for batch in &batches {
            let mut count = 0;
            let result = worker.map_batch(batch, &mut scratch, |record, work| {
                crate::output::bam::project_and_encode_with_scratch(
                    record.as_record(),
                    &fixture.reference,
                    "worker",
                    work.bam(),
                )
                .unwrap();
                count += 1;
                Ok(())
            });
            let h = MEASURE.take().unwrap();
            result.unwrap();
            let credit = memory.snapshot().current_bytes;
            eprintln!(
                "{mode:?} gap={gap} n={} worker {workers} {h:?} credit={credit}",
                batch.len()
            );
            assert_eq!(count, batch.len());
            assert_eq!(h.excess, 0, "{h:?}");
            assert!(!h.underflow && h.live <= h.peak && h.peak < credit && credit <= limit << 20);
            MEASURE.set(Some(h));
        }
        stop.store(true, std::sync::atomic::Ordering::Release);
        let error = worker.map_batch(&batches[0], &mut scratch, |_, _| unreachable!());
        let credit = memory.snapshot().current_bytes;
        drop(scratch);
        let h = MEASURE.take().unwrap();
        assert!(matches!(error, Err(RuntimeError::Cancelled)));
        assert!(
            !h.underflow && h.peak < credit && h.live == 0 && h.excess == 0,
            "{h:?}"
        );
        assert_eq!(memory.snapshot().current_bytes, 0);
        #[cfg(feature = "diagnostics")]
        crate::diagnostics::TEST_ENLARGE.set(false);
    }
}

#[test]
fn split_sa_credit_survives_projection_and_emission_errors() {
    let mut bases = random_bases(84512);
    let (a, b) = (bases(200), bases(200));
    let name = vec![b'X'; 24 * 1024];
    let fixture = Pairs::new(
        &[
            b"ACGT\n>".as_slice(),
            &name,
            b"a\n",
            &a,
            b"\n>",
            &name,
            b"b\n",
            &b,
        ]
        .concat(),
    );
    let path = fixture.dir.path().join("split.fq");
    fs::write(
        &path,
        [
            b"@split\n".as_slice(),
            &a[40..120],
            &b[50..130],
            b"\n+\n",
            &[b'I'; 160],
            b"\n",
        ]
        .concat(),
    )
    .unwrap();
    let batch = InputReader::new(vec![FastqInput::single(path)], 4096)
        .unwrap()
        .next_batch()
        .unwrap()
        .unwrap();
    let memory = MemoryBudget::new(32 << 20).unwrap();
    let worker = MappingWorkers {
        bam_enabled: true,
        context: MapperRunContext {
            reference: &fixture.reference,
            index: std::slice::from_ref(&fixture.index),
            mode: AnalysisMode::Dna,
            interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
        },
        config: config(32 << 20),
        progress_reserve_bytes: 0,
        memory: &memory,
        mapper_stats: None,
        cancelled: &AtomicBool::new(false),
    };
    let without_bam = MappingWorkers {
        bam_enabled: false,
        mapper_stats: None,
        ..worker
    };
    let mut plain = WorkerScratch::default();
    without_bam
        .map_batch(&batch, &mut plain, |record, work| {
            assert_eq!(record.as_record().sources.len(), 2);
            assert_eq!(work.capacity(), 0);
            Ok(())
        })
        .unwrap();
    let base = memory.snapshot().current_bytes;
    assert_eq!(memory.snapshot().peak_bytes, base);
    drop(plain);
    for fail in [false, true] {
        let mut scratch = WorkerScratch::default();
        let mut during = 0;
        MEASURE.set(Some(Heap::default()));
        let result = worker.map_batch(&batch, &mut scratch, |record, work| {
            assert_eq!(record.as_record().sources.len(), 2);
            during = memory.snapshot().current_bytes;
            crate::output::bam::project_and_encode_with_scratch(
                record.as_record(),
                &fixture.reference,
                "worker",
                work.bam(),
            )
            .unwrap();
            assert!(work.capacity() > 32 * 1024);
            if fail {
                Err(RuntimeError::Sink(String::new()))
            } else {
                Ok(())
            }
        });
        if fail {
            assert!(matches!(result, Err(RuntimeError::Sink(_))));
        } else {
            result.unwrap();
        }
        let retained = memory.snapshot().current_bytes;
        let sa = 2 * 2 * 2 * (name.len() + 1 + 32);
        assert_eq!(MEASURE.get().unwrap().initial_credit, base + 32 * 1024);
        assert_eq!(during, base + sa);
        assert!(retained < during && retained == MEASURE.get().unwrap().credit);
        drop(scratch);
        let h = MEASURE.take().unwrap();
        assert!(!h.underflow && h.excess == 0 && h.live == 0, "{h:?}");
        assert_eq!(memory.snapshot().current_bytes, 0);
    }
}
