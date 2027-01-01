use std::io::Read;
use std::path::Path;

/// Uncompressed BAM content with the invocation (`@PG CL`) taken out of the header.
///
/// Everything else must be byte-identical between equivalent runs.
pub fn content(path: &Path) -> (String, Vec<u8>) {
    let mut reader = flate2::read::MultiGzDecoder::new(std::fs::File::open(path).unwrap());
    let mut prefix = [0; 8];
    reader.read_exact(&mut prefix).unwrap();
    assert_eq!(&prefix[..4], b"BAM\x01");
    let length = u32::from_le_bytes(prefix[4..].try_into().unwrap());
    let mut header = String::new();
    reader
        .by_ref()
        .take(u64::from(length))
        .read_to_string(&mut header)
        .unwrap();
    assert_eq!(header.len(), length as usize);
    let mut normalized = String::with_capacity(header.len());
    for line in header.split_inclusive('\n') {
        if line.starts_with("@PG\t")
            && let Some((before, command)) = line.split_once("\tCL:")
        {
            normalized.push_str(before);
            if let Some(end) = command.find(['\t', '\n']) {
                normalized.push_str(&command[end..]);
            }
        } else {
            normalized.push_str(line);
        }
    }
    let mut records = Vec::new();
    reader.read_to_end(&mut records).unwrap();
    (normalized, records)
}

/// Decode the entire small fixture, including trailing records and errors.
pub fn records(path: &Path) -> Vec<noodles_bam::Record> {
    let mut reader = noodles_bam::io::Reader::new(std::fs::File::open(path).unwrap());
    reader.read_header().unwrap();
    reader.records().collect::<Result<_, _>>().unwrap()
}

/// One unsplit pair in file order. Check reciprocal SAM fields even when an
/// unplaced read borrows its mate's coordinates for sorting.
pub fn pair(path: &Path) -> [noodles_bam::Record; 2] {
    let [a, b]: [_; 2] = records(path).try_into().unwrap();
    assert_eq!(a.name().unwrap(), b.name().unwrap());
    assert_ne!(a.flags().is_first_segment(), b.flags().is_first_segment());
    for (read, mate) in [(&a, &b), (&b, &a)] {
        let flags = read.flags();
        assert!(flags.is_segmented() && !flags.is_secondary() && !flags.is_supplementary());
        assert_ne!(flags.is_first_segment(), flags.is_last_segment());
        assert_eq!(flags.is_mate_unmapped(), mate.flags().is_unmapped());
        assert_eq!(
            flags.is_mate_reverse_complemented(),
            mate.flags().is_reverse_complemented()
        );
        assert_eq!(flags.is_duplicate(), mate.flags().is_duplicate());
        assert_eq!(
            read.mate_reference_sequence_id().transpose().unwrap(),
            mate.reference_sequence_id().transpose().unwrap()
        );
        assert_eq!(
            read.mate_alignment_start().transpose().unwrap(),
            mate.alignment_start().transpose().unwrap()
        );
        assert_eq!(
            i64::from(read.template_length()),
            -i64::from(mate.template_length())
        );
    }
    [a, b]
}
