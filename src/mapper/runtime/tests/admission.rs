//! Observe the complete worker, including old capacity during reallocation.
//! Fixture data and the shared reference belong to separate workspaces.
use super::super::{Capacity, InputReader, MappingWorkers, WorkerScratch};
use super::*;
use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;
use std::sync::atomic::AtomicBool;

#[derive(Default, Clone, Copy, Debug)]
struct Heap {
    live: usize,
    peak: usize,
    underflow: bool,
    initial_workspace: usize,
    workspace: usize,
    excess: usize,
}

thread_local! {
    static MEASURE: Cell<Option<Heap>> = const { Cell::new(None) };
}

pub(in crate::mapper::runtime) fn workspace(bytes: usize) {
    if let Some(mut h) = MEASURE.get() {
        if h.initial_workspace == 0 {
            h.initial_workspace = bytes;
        }
        h.workspace = bytes;
        MEASURE.set(Some(h));
    }
}

fn account(add: usize, remove: usize) {
    let _ = MEASURE.try_with(|cell| {
        if let Some(mut h) = cell.get() {
            h.live = h.live.saturating_add(add);
            h.peak = h.peak.max(h.live);
            h.excess = h.excess.max(h.live.saturating_sub(h.workspace));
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
fn worker_workspace_covers_live_and_peak_capacity() {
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
    let input = |n: usize, copies: usize, crossed: bool| {
        let paths = ["a.fq", "b.fq"].map(|x| fixture.dir.path().join(x));
        for (m, path) in paths.iter().enumerate() {
            let mut reads = Vec::new();
            for i in 0..copies {
                let mut bases = match (i % 4, m) {
                    // The signed union and both separate reads stay live.
                    (_, 0) if crossed => unique[n / 2..n / 2 + n].to_vec(),
                    _ if crossed => unique[..n].to_vec(),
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
        input(85, 65, false),
        input(383, 4, false),
        input(384, 4, false),
        input(385, 4, false),
        input(32, 1, false),
        input(385, 4, true),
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
        let memory = Capacity::new(limit << 20).unwrap();
        let stop = AtomicBool::new(false);
        let worker = MappingWorkers {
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
            capacity: memory,
            mapper_stats: None,
            cancelled: &stop,
        };
        let mut scratch = WorkerScratch::default();
        if limit == 4 {
            let tiny = Capacity::new(256 << 10).unwrap();
            let denied = MappingWorkers {
                config: config(256 << 10),
                capacity: tiny,
                context: worker.context,
                mapper_stats: None,
                cancelled: &stop,
            };
            MEASURE.set(Some(Heap::default()));
            let err = denied.map_batch(&batches[0], &mut scratch, |_| unreachable!());
            let h = MEASURE.take().unwrap();
            assert!(
                matches!(err, Err(RuntimeError::MemoryRequestTooLarge { .. })),
                "{err:?}"
            );
            assert_eq!((h.peak, scratch.peak), (0, 0));
            scratch = WorkerScratch::default();
        }
        let mut work = crate::output::bam::BamProjectionScratch::default();
        MEASURE.set(Some(Heap::default()));
        for batch in &batches {
            let mut count = 0;
            let result = worker.map_batch(batch, &mut scratch, |record| {
                crate::output::bam::project_and_encode_with_scratch(
                    record.as_record(),
                    &fixture.reference,
                    "worker",
                    &mut work,
                )
                .unwrap();
                count += 1;
                Ok(())
            });
            let h = MEASURE.take().unwrap();
            result.unwrap();
            let workspace = scratch.peak;
            eprintln!(
                "{mode:?} gap={gap} n={} worker {workers} {h:?} workspace={workspace}",
                batch.len()
            );
            assert_eq!(count, batch.len());
            assert_eq!(h.excess, 0, "{h:?}");
            assert!(
                !h.underflow && h.live <= h.peak && h.peak < workspace && workspace <= limit << 20
            );
            MEASURE.set(Some(h));
        }
        stop.store(true, std::sync::atomic::Ordering::Release);
        let error = worker.map_batch(&batches[0], &mut scratch, |_| unreachable!());
        let workspace = scratch.peak;
        drop((work, scratch));
        let h = MEASURE.take().unwrap();
        assert!(matches!(error, Err(RuntimeError::Cancelled)));
        assert!(
            !h.underflow && h.peak < workspace && h.live == 0 && h.excess == 0,
            "{h:?}"
        );
        #[cfg(feature = "diagnostics")]
        crate::diagnostics::TEST_ENLARGE.set(false);
    }
}

#[test]
fn split_sa_workspace_survives_projection_and_emission_errors() {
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
    let memory = Capacity::new(32 << 20).unwrap();
    let worker = MappingWorkers {
        context: MapperRunContext {
            reference: &fixture.reference,
            index: std::slice::from_ref(&fixture.index),
            mode: AnalysisMode::Dna,
            interpreter: FragmentInterpreter::new([MateAdapter::None; 2]),
        },
        config: config(32 << 20),
        capacity: memory,
        mapper_stats: None,
        cancelled: &AtomicBool::new(false),
    };
    // A returned slot owns the record, including its dynamic evidence.
    // Measure its exact heap independently of the capacity calculation.
    let peak = super::super::AtomicUsize::new(0);
    let capture = |capacity| {
        super::super::preparation::capture(
            &worker,
            &batch,
            &mut WorkerScratch::default(),
            worker.workspace(&batch, &WorkerScratch::default()),
            capacity,
            &peak,
        )
    };
    MEASURE.set(Some(Heap::default()));
    let records = capture(memory).unwrap();
    let retained = MEASURE.take().unwrap();
    let bytes = peak.load(std::sync::atomic::Ordering::Relaxed);
    assert_eq!(retained.live, bytes);
    assert!(!retained.underflow);
    drop(records);
    assert!(capture(Capacity::new(bytes).unwrap()).is_ok());
    assert!(matches!(
        capture(Capacity::new(bytes - 1).unwrap()),
        Err(RuntimeError::Capacity(_))
    ));
    let mut plain = WorkerScratch::default();
    let mut work = crate::output::bam::BamProjectionScratch::default();
    worker
        .map_batch(&batch, &mut plain, |record| {
            assert_eq!(record.as_record().sources.len(), 2);
            assert_eq!(work.heap_bytes(), 0);
            Ok(())
        })
        .unwrap();
    let base = plain.peak;
    drop(plain);
    for fail in [false, true] {
        let mut scratch = WorkerScratch::default();
        work = crate::output::bam::BamProjectionScratch::default();
        let sa = 2 * 2 * 2 * (name.len() + 1 + 32);
        let mut during = 0;
        MEASURE.set(Some(Heap::default()));
        let result = worker.map_batch(&batch, &mut scratch, |record| {
            assert_eq!(record.as_record().sources.len(), 2);
            // The ordered consumer has an independent projection workspace.
            workspace(base + sa);
            during = MEASURE.get().unwrap().workspace;
            crate::output::bam::project_and_encode_with_scratch(
                record.as_record(),
                &fixture.reference,
                "worker",
                &mut work,
            )
            .unwrap();
            assert!(work.heap_bytes() > 32 * 1024);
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
        assert_eq!(MEASURE.get().unwrap().initial_workspace, base);
        assert_eq!(scratch.peak, base);
        assert_eq!(during, base + sa);
        assert!(work.heap_bytes() < sa);
        drop((work, scratch));
        let h = MEASURE.take().unwrap();
        assert!(!h.underflow && h.excess == 0 && h.live == 0, "{h:?}");
    }
}
