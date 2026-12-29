//! Raw FASTQ statistics. Workers own their counts until their chunk is accepted.
use crate::fragment_record::{FragmentRecord, RawTemplateRead};
use crate::report::{MateQc, ReadQc};
use crate::runtime::memory::{vec_bytes, MemoryAccount, MemoryError};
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

impl MateQc {
    fn extend_to(&mut self, n: usize) {
        if self.raw_bases.len() < n {
            // Match the admitted length instead of doubling all three capacities.
            let additional = n - self.raw_bases.len();
            self.raw_bases.reserve_exact(additional);
            self.phred_sum.reserve_exact(additional);
            self.bases.reserve_exact(additional);
            self.raw_bases.resize(n, 0);
            self.phred_sum.resize(n, 0);
            self.bases.resize(n, [0; 5]);
        }
    }

    fn observe(&mut self, read: &RawTemplateRead<impl Deref<Target = [u8]>>) {
        self.extend_to(read.sequence.len());
        let mut canonical = 0;
        let mut gc = 0;
        for (i, (&base, &q)) in read.sequence.iter().zip(read.quality.iter()).enumerate() {
            let b = nucleotide(base);
            self.raw_bases[i] += 1;
            self.phred_sum[i] += u64::from(q.saturating_sub(33));
            self.bases[i][b] += 1;
            canonical += usize::from(b < 4);
            gc += usize::from(matches!(b, 1 | 2));
        }
        match (100 * gc + canonical / 2).checked_div(canonical) {
            Some(percent) => self.gc_percent[percent] += 1,
            None => self.no_canonical_bases += 1,
        }
    }

    fn merge(&mut self, other: Self) {
        self.extend_to(other.raw_bases.len());
        for (i, counts) in other.bases.into_iter().enumerate() {
            self.raw_bases[i] += other.raw_bases[i];
            self.phred_sum[i] += other.phred_sum[i];
            for (dest, n) in self.bases[i].iter_mut().zip(counts) {
                *dest += n;
            }
        }
        for (dest, n) in self.gc_percent.iter_mut().zip(other.gc_percent) {
            *dest += n;
        }
        self.no_canonical_bases += other.no_canonical_bases;
    }

    fn heap_bytes(&self) -> usize {
        vec_bytes(&self.raw_bases) + vec_bytes(&self.phred_sum) + vec_bytes(&self.bases)
    }
}

impl ReadQc {
    // Queued chunks and the ordered consumer own separate copies. Reserve the
    // larger of old and incoming lengths independently for each mate.
    fn admit(
        &self,
        lengths: [usize; 2],
        credit: &mut MemoryAccount,
        base: usize,
    ) -> Result<(), MemoryError> {
        let cycles = self.r1.raw_bases.len().max(lengths[0]).saturating_add(
            self.r2
                .as_ref()
                .map_or(0, |r| r.raw_bases.len())
                .max(lengths[1]),
        );
        credit.ensure_at_least(base.saturating_add(cycles.saturating_mul(size_of::<[u64; 7]>())))
    }

    pub(super) fn observe(
        &mut self,
        record: &FragmentRecord<impl Deref<Target = [u8]>>,
        credit: &mut MemoryAccount,
        base: usize,
    ) -> Result<(), MemoryError> {
        self.admit(
            [
                record.r1.sequence.len(),
                record.r2.as_ref().map_or(0, |r| r.sequence.len()),
            ],
            credit,
            base,
        )?;
        self.r1.observe(&record.r1);
        if let Some(read) = &record.r2 {
            self.r2.get_or_insert_default().observe(read);
        }
        Ok(())
    }

    pub(super) fn merge(
        &mut self,
        other: Self,
        credit: &mut MemoryAccount,
    ) -> Result<(), MemoryError> {
        self.admit(
            [
                other.r1.raw_bases.len(),
                other.r2.as_ref().map_or(0, |r| r.raw_bases.len()),
            ],
            credit,
            0,
        )?;
        self.r1.merge(other.r1);
        if let Some(r2) = other.r2 {
            self.r2.get_or_insert_default().merge(r2);
        }
        Ok(())
    }

    pub(super) fn heap_bytes(&self) -> usize {
        self.r1.heap_bytes() + self.r2.as_ref().map_or(0, MateQc::heap_bytes)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cycle_growth_is_admitted_before_merging_and_released_on_drop() {
        use crate::runtime::memory::MemoryBudget;
        let make = |a, b| {
            let mut qc = ReadQc::default();
            qc.r1.extend_to(a);
            qc.r2.get_or_insert_default().extend_to(b);
            qc
        };
        let budget = MemoryBudget::new(30 * size_of::<[u64; 7]>()).unwrap();
        let mut credit = MemoryAccount::new(&budget, 0);
        let mut qc = ReadQc::default();
        for incoming in [make(5, 10), make(20, 1), make(1, 1)] {
            qc.merge(incoming, &mut credit).unwrap();
            assert_eq!(budget.snapshot().current_bytes, qc.heap_bytes());
        }
        assert!(qc.merge(make(20, 11), &mut credit).is_err());
        assert_eq!(qc.heap_bytes(), budget.limit_bytes());
        drop((qc, credit));
        assert_eq!(budget.snapshot().current_bytes, 0);
    }

    #[test]
    fn raw_cycles_include_technical_bases_and_merge_variable_lengths() {
        let mut a = MateQc::default();
        let mut b = MateQc::default();
        let read = |sequence, quality| RawTemplateRead {
            sequence,
            quality,
            template_end: 0,
        };
        a.observe(&read(&b"aCgTN"[..], &b" !#I!"[..]));
        b.observe(&read(&b"NN"[..], &b"II"[..]));
        b.observe(&read(&b"GCAaaaN"[..], &b"IIIIIII"[..]));
        b.observe(&read(&b""[..], &b""[..]));
        a.merge(b);
        assert_eq!(a.raw_bases, [3, 3, 2, 2, 2, 1, 1]);
        assert_eq!(a.phred_sum, [80, 80, 42, 80, 40, 40, 40]);
        assert_eq!(a.bases[1], [0, 2, 0, 0, 1]);
        assert_eq!(a.bases[4], [1, 0, 0, 0, 1]);
        assert_eq!(a.gc_percent[50], 1);
        assert_eq!(a.gc_percent[33], 1);
        assert_eq!(a.no_canonical_bases, 2);
    }
}
