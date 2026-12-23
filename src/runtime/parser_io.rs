use flate2::read::MultiGzDecoder;
use std::error::Error;
use std::fmt;
use std::io::{self, BufRead, BufReader, Cursor, Read};

pub(crate) const MAX_PARSER_UNIT_BYTES: usize = 64 * 1024 * 1024;

/// Detect gzip without seeking, returning the signature bytes to the stream.
pub(crate) fn buffer_sequence(
    mut source: impl Read + 'static,
    capacity: Option<usize>,
) -> io::Result<Box<dyn BufRead>> {
    fn buffered(reader: impl Read + 'static, capacity: Option<usize>) -> Box<dyn BufRead> {
        match capacity {
            Some(bytes) => Box::new(BufReader::with_capacity(bytes, reader)),
            None => Box::new(BufReader::new(reader)),
        }
    }

    let mut prefix = [0_u8; 2];
    let mut len = 0;
    while len < prefix.len() {
        match source.read(&mut prefix[len..]) {
            Ok(0) => break,
            Ok(count) => len += count,
            Err(error) if error.kind() == io::ErrorKind::Interrupted => continue,
            Err(error) => return Err(error),
        }
    }
    let gzip = len == 2 && prefix == [0x1f, 0x8b];
    let stream = Cursor::new(prefix).take(len as u64).chain(source);
    Ok(if gzip {
        buffered(GzipStream(MultiGzDecoder::new(stream)), capacity)
    } else {
        buffered(stream, capacity)
    })
}

struct GzipStream<R>(MultiGzDecoder<R>);

impl<R: Read> Read for GzipStream<R> {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        self.0.read(output).map_err(|error| {
            // noodles-fastq treats UnexpectedEof at the start of a record as
            // normal end of input. A missing gzip trailer is invalid data.
            if error.kind() == io::ErrorKind::UnexpectedEof {
                io::Error::new(io::ErrorKind::InvalidData, "truncated gzip stream")
            } else {
                error
            }
        })
    }
}

#[derive(Debug)]
struct ParserUnitLimitExceeded {
    limit: usize,
}

impl fmt::Display for ParserUnitLimitExceeded {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "parser workspace exceeded {} bytes", self.limit)
    }
}

impl Error for ParserUnitLimitExceeded {}

pub(crate) fn parser_unit_limit(error: &io::Error) -> Option<usize> {
    error
        .get_ref()
        .and_then(|source| source.downcast_ref::<ParserUnitLimitExceeded>())
        .map(|source| source.limit)
}

pub(crate) struct BoundedBufRead<R> {
    inner: R,
    limit: usize,
    unit_active: bool,
    unit_bytes: usize,
    capture_first_line: bool,
    first_line_complete: bool,
    first_line: Vec<u8>,
}

impl<R> BoundedBufRead<R> {
    pub(crate) fn new(inner: R) -> Self {
        Self {
            inner,
            limit: 0,
            unit_active: false,
            unit_bytes: 0,
            capture_first_line: false,
            first_line_complete: false,
            first_line: Vec::new(),
        }
    }

    pub(crate) fn begin_unit(&mut self, capture_first_line: bool, limit: usize) {
        self.limit = limit;
        self.unit_active = true;
        self.unit_bytes = 0;
        self.capture_first_line = capture_first_line;
        self.first_line_complete = false;
        self.first_line.clear();
    }

    pub(crate) fn finish_unit(&mut self) {
        self.unit_active = false;
        self.capture_first_line = false;
    }

    pub(crate) fn swap_first_line(&mut self, buffer: &mut Vec<u8>) {
        std::mem::swap(&mut self.first_line, buffer);
    }
}

impl<R> Read for BoundedBufRead<R>
where
    R: BufRead,
{
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let src = self.fill_buf()?;
        let amount = src.len().min(buf.len());
        buf[..amount].copy_from_slice(&src[..amount]);
        self.consume(amount);
        Ok(amount)
    }
}

impl<R> BufRead for BoundedBufRead<R>
where
    R: BufRead,
{
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        let src = self.inner.fill_buf()?;
        if !self.unit_active {
            return Ok(src);
        }

        let remaining = self.limit.saturating_sub(self.unit_bytes);
        if remaining == 0 && !src.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::OutOfMemory,
                ParserUnitLimitExceeded { limit: self.limit },
            ));
        }

        Ok(&src[..src.len().min(remaining)])
    }

    fn consume(&mut self, amount: usize) {
        if self.unit_active {
            if self.capture_first_line && !self.first_line_complete {
                let mut completed_first_line = false;
                {
                    let (inner, first_line) = (&mut self.inner, &mut self.first_line);
                    if let Ok(src) = inner.fill_buf() {
                        let consumed = &src[..amount.min(src.len())];
                        if let Some(index) = consumed.iter().position(|&byte| byte == b'\n') {
                            first_line.extend_from_slice(&consumed[..index]);
                            if first_line.last() == Some(&b'\r') {
                                first_line.pop();
                            }
                            completed_first_line = true;
                        } else {
                            first_line.extend_from_slice(consumed);
                        }
                    }
                }

                if completed_first_line {
                    self.first_line_complete = true;
                    self.capture_first_line = false;
                }
            }
            self.unit_bytes = self.unit_bytes.saturating_add(amount);
        }

        self.inner.consume(amount);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn compression_sniff_replays_a_signature_split_across_reads() {
        use flate2::{write::GzEncoder, Compression};
        use std::io::Write;

        struct OneByte(Cursor<Vec<u8>>);
        impl Read for OneByte {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                let len = buf.len().min(1);
                self.0.read(&mut buf[..len])
            }
        }

        let data = b"@read\nACGT\n+\nIIII\n";
        let mut encoder = GzEncoder::new(Vec::new(), Compression::fast());
        encoder.write_all(data).unwrap();
        let gzip = encoder.finish().unwrap();

        for (contents, expected) in [
            (gzip, data.as_slice()),
            (data.to_vec(), data.as_slice()),
            (vec![0x1f], [0x1f].as_slice()),
            (Vec::new(), [].as_slice()),
        ] {
            let mut reader = buffer_sequence(OneByte(Cursor::new(contents)), None).unwrap();
            let mut observed = Vec::new();
            reader.read_to_end(&mut observed).unwrap();
            assert_eq!(observed, expected);
        }
    }

    #[test]
    fn captures_exact_first_line_and_tracks_unit_bytes() {
        let data = b"@r0\t1:N:0:1\r\nACGT\n+\nIIII\n";
        let inner = std::io::BufReader::new(Cursor::new(data));
        let mut reader = BoundedBufRead::new(inner);
        reader.begin_unit(true, MAX_PARSER_UNIT_BYTES);

        let mut observed = Vec::new();
        reader.read_to_end(&mut observed).unwrap();

        assert_eq!(observed, data);
        let mut first_line = Vec::new();
        reader.swap_first_line(&mut first_line);
        assert_eq!(first_line.as_slice(), b"@r0\t1:N:0:1");
        assert_eq!(reader.unit_bytes, data.len());
    }

    #[test]
    fn returns_explicit_error_before_unit_growth_exceeds_limit() {
        let data = b"@long-header\n";
        let inner = std::io::BufReader::new(Cursor::new(data));
        let mut reader = BoundedBufRead::new(inner);
        reader.begin_unit(true, 4);

        let mut observed = Vec::new();
        let error = reader.read_to_end(&mut observed).unwrap_err();

        assert_eq!(observed, b"@lon");
        assert_eq!(parser_unit_limit(&error), Some(4));
        assert_eq!(reader.unit_bytes, 4);
    }

    #[test]
    fn inactive_mode_streams_without_unit_limit() {
        let data = b"ACGTACGT";
        let inner = std::io::BufReader::new(Cursor::new(data));
        let mut reader = BoundedBufRead::new(inner);
        let mut observed = Vec::new();
        reader.read_to_end(&mut observed).unwrap();
        assert_eq!(observed, data);
        assert_eq!(reader.unit_bytes, 0);
    }
}
