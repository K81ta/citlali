//! A sequential, checksummed list per generation. Only the current merge
//! group is materialized. Singleton runs can pass through without copying.
use super::*;

const ENTRY: usize = 128;
const BODY: usize = ENTRY - 4;

#[derive(Default)]
pub(super) struct Catalog {
    generation: u32,
    count: usize,
    records: u64,
    cost: MergeCost,
    file: Option<File>,
}

impl Catalog {
    fn path(&self, ws: &Workspace) -> PathBuf {
        ws.path.join(format!("list-{}", self.generation))
    }

    pub(super) fn len(&self) -> usize {
        self.count
    }
    /// All records in the listed runs.
    pub(super) fn records(&self) -> u64 {
        self.records
    }
    pub(super) fn is_empty(&self) -> bool {
        self.count == 0
    }

    pub(super) fn fits_sink(&self, width: usize, limit: usize) -> bool {
        self.count <= width && self.cost.sink() <= limit
    }

    pub(super) fn push(&mut self, ws: &Workspace, run: RunMeta) -> Result<(), ExternalSortError> {
        let next = self
            .count
            .checked_add(1)
            .filter(|&n| n <= usize::MAX / ENTRY)
            .ok_or(ExternalSortError::CounterOverflow("run list length"))?;
        let mut bytes = [0u8; ENTRY];
        let name = run
            .path
            .file_name()
            .and_then(|s| s.to_str())
            .ok_or_else(|| corrupt(&run.path, "invalid run name"))?;
        postcard::to_slice(
            &(
                name,
                run.record_count,
                run.byte_len,
                run.max_head_bytes,
                run.max_payload_bytes,
                run.max_body_bytes,
                run.max_block,
                run.max_compressed,
            ),
            &mut bytes[..BODY],
        )
        .map_err(|e| ExternalSortError::Codec(e.to_string()))?;
        let crc = crc32fast::hash(&bytes[..BODY]);
        bytes[BODY..].copy_from_slice(&crc.to_le_bytes());
        if self.file.is_none() {
            let path = self.path(ws);
            self.file =
                Some(File::create_new(&path).map_err(|e| io_error("create run list", &path, e))?);
        }
        let file = self.file.as_mut().unwrap();
        check_scratch_space(file, ENTRY)
            .map_err(|e| io_error("check run list space", &ws.path, e))?;
        let mut unwritten = &bytes[..];
        while !unwritten.is_empty() {
            match file.write(unwritten) {
                Ok(0) => {
                    return Err(io_error(
                        "append run list",
                        &ws.path,
                        io::ErrorKind::WriteZero.into(),
                    ))
                }
                Ok(n) => {
                    ws.register(n as u64);
                    unwritten = &unwritten[n..];
                }
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(io_error("append run list", &ws.path, e)),
            }
        }
        if (next * ENTRY) as u64 % SEGMENT_BYTES == 0 {
            file.flush()
                .and_then(|_| file.sync_data())
                .map_err(|e| io_error("sync run list", &ws.path, e))?;
            discard(file);
        }
        self.cost = self.cost.add(&run);
        self.count = next;
        self.records += run.record_count;
        Ok(())
    }

    fn reader(&mut self, ws: &Workspace) -> Result<File, ExternalSortError> {
        let path = self.path(ws);
        if let Some(mut file) = self.file.take() {
            file.flush()
                .and_then(|_| file.sync_data())
                .map_err(|e| io_error("sync run list", &path, e))?;
        }
        let file = File::open(&path).map_err(|e| io_error("open run list", &path, e))?;
        if file
            .metadata()
            .map_err(|e| io_error("stat run list", &path, e))?
            .len()
            != (self.count * ENTRY) as u64
        {
            return Err(corrupt(&path, "run list size mismatch"));
        }
        Ok(file)
    }

    fn read(file: &mut File, ws: &Workspace) -> Result<RunMeta, ExternalSortError> {
        let mut bytes = [0u8; ENTRY];
        file.read_exact(&mut bytes)
            .map_err(|e| io_error("read run list", &ws.path, e))?;
        if bytes[BODY..] != crc32fast::hash(&bytes[..BODY]).to_le_bytes() {
            return Err(corrupt(&ws.path, "run list checksum mismatch"));
        }
        let (
            name,
            record_count,
            byte_len,
            max_head_bytes,
            max_payload_bytes,
            max_body_bytes,
            max_block,
            max_compressed,
        ): (&str, u64, u64, usize, usize, usize, usize, usize) =
            postcard::from_bytes(&bytes[..BODY])
                .map_err(|_| corrupt(&ws.path, "invalid run list entry"))?;
        if !name.starts_with('g')
            || !name.ends_with(".run")
            || !name
                .bytes()
                .all(|c| c.is_ascii_alphanumeric() || matches!(c, b'-' | b'.'))
        {
            return Err(corrupt(&ws.path, "invalid run name"));
        }
        Ok(RunMeta {
            path: ws.path.join(name),
            record_count,
            byte_len,
            max_head_bytes,
            max_payload_bytes,
            max_body_bytes,
            max_block,
            max_compressed,
        })
    }

    fn remove(self, file: File, ws: &Workspace) -> Result<(), ExternalSortError> {
        discard(&file);
        drop(file);
        ws.remove(&self.path(ws), (self.count * ENTRY) as u64)
    }

    pub(super) fn single(mut self, ws: &Workspace) -> Result<RunMeta, ExternalSortError> {
        let mut file = self.reader(ws)?;
        let run = Self::read(&mut file, ws)?;
        self.remove(file, ws)?;
        Ok(run)
    }

    pub(super) fn collect_group(
        mut self,
        ws: &Workspace,
    ) -> Result<Vec<RunMeta>, ExternalSortError> {
        let mut file = self.reader(ws)?;
        let mut runs = reserved_vec(self.count)?;
        for _ in 0..self.count {
            runs.push(Self::read(&mut file, ws)?);
        }
        self.remove(file, ws)?;
        Ok(runs)
    }

    #[cfg(test)]
    pub(super) fn inspect(&self, ws: &Workspace) -> Vec<RunMeta> {
        let mut file = File::open(self.path(ws)).unwrap();
        (0..self.count)
            .map(|_| Self::read(&mut file, ws).unwrap())
            .collect()
    }

    pub(super) fn merge_pass(
        mut self,
        ws: &Workspace,
        width: usize,
        capacity: &Capacity,
        index: &mut u64,
    ) -> Result<Self, ExternalSortError> {
        if width < 2 {
            return Err(ExternalSortError::Configuration(
                "insufficient file descriptors for two spill readers".into(),
            ));
        }
        let mut next = Self {
            generation: self
                .generation
                .checked_add(1)
                .ok_or(ExternalSortError::CounterOverflow("spill generation"))?,
            ..Self::default()
        };
        let mut file = self.reader(ws)?;
        let mut remaining = self.count;
        let mut pending = None;
        let mut required = 0;
        while remaining > 0 {
            crate::runtime::cancel::check().map_err(|_| ExternalSortError::Cancelled)?;
            let mut group = Vec::new();
            let mut cost = MergeCost::default();
            while remaining > 0 && group.len() < width {
                let run = match pending.take() {
                    Some(run) => run,
                    None => Self::read(&mut file, ws)?,
                };
                let candidate = cost.add(&run);
                if !group.is_empty() && candidate.intermediate() > capacity.limit_bytes() {
                    required = candidate.intermediate();
                    pending = Some(run);
                    break;
                }
                group
                    .try_reserve_exact(1)
                    .map_err(ExternalSortError::Allocation)?;
                group.push(run);
                remaining -= 1;
                cost = candidate;
            }
            let run = if group.len() == 1 {
                group.pop().unwrap()
            } else {
                merge_to_run(&group, capacity, ws, index, next.generation)?
            };
            next.push(ws, run)?;
        }
        if next.count >= self.count {
            return Err(ExternalSortError::Configuration(format!(
                "two spill readers require {required} bytes, sort capacity is {}",
                capacity.limit_bytes()
            )));
        }
        self.remove(file, ws)?;
        Ok(next)
    }
}
