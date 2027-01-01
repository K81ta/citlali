//! Count each accepted raw read once, before trimming or placement filters.
use crate::fragment_record::{FragmentRecord, RawTemplateRead};
use crate::report::{
    qc::{add, Counters},
    MappingReport, ReadQc,
};
use crate::runtime::{
    external_sort::{ExternalSortConfig, SpillDiskTracker},
    memory::Capacity,
};
use std::ops::Deref;

pub(super) fn nucleotide(base: u8) -> usize {
    match base.to_ascii_uppercase() {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 4,
    }
}

pub(super) struct Counts<'a> {
    reads: ReadQc,
    cycles: Counters<'a, 7, 2>,
}
impl<'a> Counts<'a> {
    pub(super) fn new(
        paired: bool,
        config: &ExternalSortConfig,
        memory: &Capacity,
        tracker: &'a SpillDiskTracker,
    ) -> Result<Self, String> {
        Ok(Self {
            reads: ReadQc {
                r1: Default::default(),
                r2: paired.then(Default::default),
            },
            cycles: Counters::new(config, memory, tracker)?,
        })
    }
    fn read(
        &mut self,
        mate: usize,
        read: &RawTemplateRead<impl Deref<Target = [u8]>>,
    ) -> Result<(), String> {
        let qc = if mate == 0 {
            &mut self.reads.r1
        } else {
            self.reads.r2.get_or_insert_default()
        };
        qc.length = qc.length.max(read.sequence.len());
        let mut canonical = 0usize;
        let mut gc = 0usize;
        for (i, (&base, &quality)) in read.sequence.iter().zip(read.quality.iter()).enumerate() {
            let b = nucleotide(base);
            self.cycles
                .base(mate, i + 1, b, u64::from(quality.saturating_sub(33)))?;
            canonical += usize::from(b < 4);
            gc += usize::from(matches!(b, 1 | 2));
        }
        let canonical = canonical as u128;
        match (100 * gc as u128 + canonical / 2).checked_div(canonical) {
            Some(percent) => add(&mut qc.gc_percent[percent as usize], 1),
            None => add(&mut qc.no_canonical_bases, 1),
        }
    }
    pub(super) fn observe(
        &mut self,
        record: &FragmentRecord<impl Deref<Target = [u8]>>,
    ) -> Result<(), String> {
        self.read(0, &record.r1)?;
        if let Some(r2) = &record.r2 {
            self.read(1, r2)?;
        }
        Ok(())
    }
    fn into_reads(mut self) -> Result<ReadQc, String> {
        let [r1, r2] = self.cycles.finish()?;
        self.reads.r1.cycles = r1;
        if let Some(mate) = &mut self.reads.r2 {
            mate.cycles = r2;
        }
        Ok(self.reads)
    }
    pub(super) fn finish(self, report: &mut MappingReport) -> Result<(), String> {
        report.read_qc = self.into_reads()?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn raw_cycles_include_technical_bases_and_combine_variable_lengths() {
        let (_dir, config, memory, tracker) = crate::report::qc::test_config();
        let mut counts = Counts::new(false, &config, &memory, &tracker).unwrap();
        for (sequence, quality) in [
            (&b"aCgTN"[..], &b" !#I!"[..]),
            (b"NN", b"II"),
            (b"GCAaaaN", b"IIIIIII"),
            (b"", b""),
        ] {
            counts
                .read(
                    0,
                    &RawTemplateRead {
                        sequence,
                        quality,
                        template_end: 0,
                    },
                )
                .unwrap();
        }
        let a = counts.into_reads().unwrap().r1;
        let json = serde_json::to_value(&a).unwrap();
        assert_eq!(json["raw_bases"], serde_json::json!([3, 3, 2, 2, 2, 1, 1]));
        assert_eq!(
            json["phred_sum"],
            serde_json::json!([80, 80, 42, 80, 40, 40, 40])
        );
        assert_eq!(json["bases"][1], serde_json::json!([0, 2, 0, 0, 1]));
        assert_eq!(json["bases"][4], serde_json::json!([1, 0, 0, 0, 1]));
        assert_eq!(a.gc_percent[50], 1);
        assert_eq!(a.gc_percent[33], 1);
        assert_eq!(a.no_canonical_bases, 2);
    }

    #[test]
    fn both_mates_keep_their_full_lengths_across_spills_and_rereads() {
        let (dir, config, memory, tracker) = crate::report::qc::test_config();
        let mut counts = Counts::new(true, &config, &memory, &tracker).unwrap();
        for (mate, len) in [(0, 30000), (1, 513), (0, 514), (1, 1)] {
            counts
                .read(
                    mate,
                    &RawTemplateRead {
                        sequence: vec![b'C'; len],
                        quality: vec![b'I'; len],
                        template_end: 0,
                    },
                )
                .unwrap();
        }
        let reads = counts.into_reads().unwrap();
        assert!(tracker.high_water_bytes() > 0);
        let data = serde_json::to_value(&reads).unwrap();
        let replay = reads.clone();
        drop(reads);
        assert_eq!(data, serde_json::to_value(replay).unwrap());
        assert_eq!(dir.path().read_dir().unwrap().count(), 0);
        dir.close().unwrap();
        assert_eq!(data["r1"]["raw_bases"].as_array().unwrap().len(), 30000);
        assert_eq!(data["r1"]["phred_sum"][513], 80);
        assert_eq!(data["r1"]["phred_sum"][514], 40);
        assert_eq!(
            data["r1"]["bases"][29999],
            serde_json::json!([0, 1, 0, 0, 0])
        );
        assert_eq!(data["r2"]["raw_bases"].as_array().unwrap().len(), 513);
        assert_eq!(data["r2"]["phred_sum"][512], 40);
    }
}
