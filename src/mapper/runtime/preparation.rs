//! A result slot holds the complete captured records until ordered delivery.
use super::*;
use crate::runtime::memory::vec_bytes;

pub(super) enum Delivery {
    Records(Vec<CapturedFragmentRecord>),
    // Earlier slots and worker caches are empty. The receiver streams the
    // batch directly to the sink before the reader may issue another slot.
    Exclusive(InputBatch),
}

pub(super) fn capture(
    workers: &MappingWorkers<'_>,
    batch: &InputBatch,
    scratch: &mut WorkerScratch,
    space: worker::Workspace,
    capacity: Capacity,
    peak: &AtomicUsize,
) -> Result<Delivery, RuntimeError> {
    let mut records = Vec::new();
    capacity.check(
        batch
            .len()
            .checked_mul(size_of::<CapturedFragmentRecord>())
            .ok_or(RuntimeError::CounterOverflow("mapping results"))?,
    )?;
    records
        .try_reserve_exact(batch.len())
        .map_err(|e| RuntimeError::Mapper(format!("cannot allocate result slot: {e}")))?;
    let mut bytes = vec_bytes(&records);
    workers.map_planned(batch, scratch, space, |mapped| {
        let record = mapped.as_record();
        let raw =
            |r: &crate::fragment_record::RawTemplateRead<&[u8]>| r.sequence.len() + r.quality.len();
        let heap = record.alignment_bytes()
            + record.qname.len()
            + raw(&record.r1)
            + record.r2.as_ref().map_or(0, raw);
        #[cfg(any(test, feature = "diagnostics"))]
        let heap = heap
            + vec_bytes(&mapped.evidence().sources)
            + vec_bytes(&mapped.evidence().transitions);
        bytes = bytes
            .checked_add(heap)
            .ok_or(RuntimeError::CounterOverflow("captured record"))?;
        capacity.check(bytes)?;
        records.push(mapped.into_owned());
        Ok(())
    })?;
    peak.fetch_max(bytes, Ordering::Relaxed);
    Ok(Delivery::Records(records))
}
