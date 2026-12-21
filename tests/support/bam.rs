use std::io::Read;
use std::path::Path;

/// Uncompressed BAM content with the invocation (`@PG CL`) taken out of the header.
///
/// Everything else must be byte-identical between equivalent runs.
pub fn content(path: &Path) -> (String, Vec<u8>) {
    let mut bytes = Vec::new();
    flate2::read::MultiGzDecoder::new(std::fs::File::open(path).unwrap())
        .read_to_end(&mut bytes)
        .unwrap();
    assert_eq!(&bytes[..4], b"BAM\x01");
    let length = u32::from_le_bytes(bytes[4..8].try_into().unwrap()) as usize;
    let records = bytes.split_off(8 + length);
    let header = std::str::from_utf8(&bytes[8..])
        .unwrap()
        .lines()
        .map(|line| line.split("\tCL:").next().unwrap())
        .collect::<Vec<_>>()
        .join("\n");
    (header, records)
}
