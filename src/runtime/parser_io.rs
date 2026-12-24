use flate2::read::MultiGzDecoder;
use std::io::{self, BufRead, BufReader, Cursor, Read};

/// Detect gzip without seeking, returning the signature bytes to the stream.
pub(crate) fn buffer_sequence(
    mut source: impl Read + Send + 'static,
    capacity: Option<usize>,
) -> io::Result<Box<dyn BufRead + Send>> {
    fn buffered(
        reader: impl Read + Send + 'static,
        capacity: Option<usize>,
    ) -> Box<dyn BufRead + Send> {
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
            // Distinguish an unfinished gzip member from a missing FASTQ line.
            if error.kind() == io::ErrorKind::UnexpectedEof {
                io::Error::new(io::ErrorKind::InvalidData, "truncated gzip stream")
            } else {
                error
            }
        })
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
}
