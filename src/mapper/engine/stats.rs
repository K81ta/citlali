//! Optional per-run telemetry. Only a single update per chunk takes the lock.
use std::sync::Mutex;

#[derive(Default, Clone, Copy)]
pub(crate) struct Events {
    // Only telemetry needs a partner search when every anchor survives.
    pub joined: Option<bool>,
    pub dp: bool,
    pub corridor: bool,
    pub split: bool,
    pub alternative_geometry: bool,
    pub long_postings: bool,
    pub search_limited: bool,
}

impl Events {
    pub(crate) fn new(collect_stats: bool) -> Self {
        Self {
            joined: collect_stats.then_some(false),
            ..Self::default()
        }
    }
}

const NAMES: [&str; 7] = [
    "fragment_seed_join",
    "dp_invocation",
    "corridor_rescue",
    "split",
    "alternative_geometry",
    "long_postings",
    "search_limited",
];

#[derive(Default)]
pub(crate) struct Counts {
    total: u64,
    counts: [u64; NAMES.len()],
}
impl Counts {
    pub(crate) fn add(&mut self, events: Events) {
        self.total += 1;
        for (count, flag) in self.counts.iter_mut().zip([
            events.joined == Some(true),
            events.dp,
            events.corridor,
            events.split,
            events.alternative_geometry,
            events.long_postings,
            events.search_limited,
        ]) {
            *count += u64::from(flag);
        }
    }
}

pub(crate) struct Stats(Mutex<Counts>);
impl Stats {
    pub(crate) fn enabled() -> Option<Self> {
        (std::env::var_os("CITLALI_PROTO_STATS").as_deref() == Some("1".as_ref()))
            .then(|| Self(Mutex::default()))
    }
    pub(crate) fn record(&self, batch: Counts) {
        let mut total = self.0.lock().expect("telemetry lock");
        total.total += batch.total;
        for (a, b) in total.counts.iter_mut().zip(batch.counts) {
            *a += b;
        }
    }
    pub(crate) fn report(&self) {
        let total = self.0.lock().expect("telemetry lock");
        let mut json = serde_json::json!({"fragments": total.total});
        for (name, count) in NAMES.into_iter().zip(total.counts) {
            json[name] = count.into();
            json[format!("{name}_rate")] = (count as f64 / total.total.max(1) as f64).into();
        }
        eprintln!("CITLALI_PROTO_STATS {json}");
    }
}
