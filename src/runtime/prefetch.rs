/// Ask the processor to load the cache line of a byte that will be read soon.
/// This is a hint only: it never changes a result, and an index beyond the
/// slice is ignored.
#[inline(always)]
pub(crate) fn prefetch(bytes: &[u8], index: usize) {
    #[cfg(target_arch = "x86_64")]
    if let Some(byte) = bytes.get(index) {
        use std::arch::x86_64::{_mm_prefetch, _MM_HINT_T0};
        // SSE belongs to every x86-64 processor, and the byte is in bounds.
        unsafe { _mm_prefetch::<_MM_HINT_T0>(std::ptr::from_ref(byte).cast()) };
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = (bytes, index);
}
