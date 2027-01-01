//! Postcard rows stored by the molecule and calibration sorts. Read vector
//! lengths explicitly so nested allocations share one per-row byte limit.
use serde::Deserialize;

pub(super) struct RowDecoder<'a> {
    input: &'a [u8],
    remaining: usize,
}

impl<'a> RowDecoder<'a> {
    pub(super) fn new(input: &'a [u8], remaining: usize) -> Self {
        Self { input, remaining }
    }

    pub(super) fn take<T: Deserialize<'a>>(&mut self) -> Result<T, String> {
        let (item, rest) = postcard::take_from_bytes(self.input).map_err(|e| e.to_string())?;
        self.input = rest;
        Ok(item)
    }

    pub(super) fn list<T>(
        &mut self,
        mut item: impl FnMut(&mut Self) -> Result<T, String>,
    ) -> Result<Vec<T>, String> {
        let count: usize = self.take()?;
        // All elements in these rows encode to at least one byte.
        if count > self.input.len() {
            return Err("truncated molecular row".into());
        }
        self.remaining = self
            .remaining
            .checked_sub(count.saturating_mul(size_of::<T>()))
            .ok_or("decoded molecular row exceeds its memory budget")?;
        let mut items = Vec::new();
        items.try_reserve_exact(count).map_err(|e| e.to_string())?;
        for _ in 0..count {
            items.push(item(self)?);
        }
        Ok(items)
    }

    pub(super) fn finish(self) -> Result<(), String> {
        if self.input.is_empty() {
            Ok(())
        } else {
            Err("trailing molecular row data".into())
        }
    }
}
