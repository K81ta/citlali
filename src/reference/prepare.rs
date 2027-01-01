use super::contigs::{base_count, valid_sam_reference_name, ContigRecord};
use super::contract::{write_manifest, Manifest, ARTIFACT_FORMAT_VERSION, BASES_PATH};
use super::cpg_rank::RankWriter;
use super::error::{invalid, resource, Result};
use super::packing::{base_code, GlobalBaseWriter, SEQUENCE_BLOCK};
use super::resource::{PrepareResourceRequest, MIN_RESERVE_BYTES};
use crate::runtime::parser_io::buffer_sequence;
use crate::runtime::publish::StagedDir;
use std::collections::HashSet;
use std::fs::{self, File};
use std::io::{self, BufRead, Read};
use std::path::{Path, PathBuf};

#[derive(Debug, Clone)]
pub struct PrepareOutcome {
    pub output: PathBuf,
    pub reference_id: String,
    pub contig_count: u64,
    pub base_count: u64,
}

const PREPARE_TEMP_PREFIX: &str = ".citlali-ref-prepare-tmp-";

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum PrepareComponents {
    #[default]
    All,
    Dna,
    Meth,
}

impl PrepareComponents {
    pub(crate) const fn search_spaces(self) -> &'static [crate::search::SearchSpace] {
        use crate::search::SearchSpace;
        match self {
            Self::All => &SearchSpace::ALL,
            Self::Dna => &[SearchSpace::Dna],
            Self::Meth => &[SearchSpace::C2t, SearchSpace::G2a],
        }
    }
}

pub fn prepare_reference(input: &Path, output: &Path) -> Result<PrepareOutcome> {
    prepare_reference_with_resources(input, output, &PrepareResourceRequest::default())
}

pub fn prepare_reference_with_resources(
    input: &Path,
    output: &Path,
    resources: &PrepareResourceRequest,
) -> Result<PrepareOutcome> {
    prepare_reference_with_components(input, output, resources, PrepareComponents::All)
}

pub fn prepare_reference_with_components(
    input: &Path,
    output: &Path,
    resources: &PrepareResourceRequest,
    components: PrepareComponents,
) -> Result<PrepareOutcome> {
    if resources.threads == Some(0) {
        return Err(resource("--threads must be greater than zero"));
    }
    if output.as_os_str().is_empty() {
        return Err(invalid(
            "reference artifact target must end in a directory name",
        ));
    }
    // The reserve alone cannot consume the entire budget: the reference
    // and at least one search index still need memory.
    if let Some(bytes) = resources
        .memory_bytes
        .filter(|&bytes| bytes <= MIN_RESERVE_BYTES)
    {
        return Err(resource(format!(
            "prepare requires more than {} MiB of memory; the memory budget is {bytes} bytes",
            MIN_RESERVE_BYTES / (1024 * 1024)
        )));
    }
    let workspace = StagedDir::create(output, PREPARE_TEMP_PREFIX)?;
    let manifest = write_canonical_artifact(
        input,
        workspace.path(),
        components != PrepareComponents::Dna,
    )?;
    write_manifest(workspace.path(), &manifest)?;
    let reference = super::CanonicalReference::from_manifest(workspace.path(), manifest)?;
    super::build::build_with_resources(
        workspace.path(),
        resources,
        &reference,
        components.search_spaces(),
    )?;
    #[cfg(unix)]
    sync_artifact_directories(workspace.path(), components.search_spaces())?;
    let reference_id = reference.reference_id().to_owned();
    let contig_count = reference.contigs().len() as u64;
    let base_count = reference.base_count();
    drop(reference);
    workspace.publish()?;
    Ok(PrepareOutcome {
        output: output.to_path_buf(),
        reference_id,
        contig_count,
        base_count,
    })
}

fn write_canonical_artifact(input: &Path, root: &Path, include_cpg_rank: bool) -> Result<Manifest> {
    let reference_dir = root.join("reference");
    let search_dir = root.join("search");
    fs::create_dir(&reference_dir)?;
    fs::create_dir(&search_dir)?;

    let mut bases = GlobalBaseWriter::new(&root.join(BASES_PATH))?;
    let mut rank = include_cpg_rank
        .then(|| RankWriter::create(root))
        .transpose()?;
    let contigs = parse_fasta_streaming(open_fasta(input)?, &mut bases, rank.as_mut())?;
    bases.finish()?;
    if let Some(writer) = rank {
        writer.finish()?;
    }
    Ok(Manifest {
        format: ARTIFACT_FORMAT_VERSION,
        contigs,
    })
}

#[cfg(unix)]
fn sync_artifact_directories(root: &Path, spaces: &[crate::search::SearchSpace]) -> Result<()> {
    use crate::runtime::publish::sync_directory;

    sync_directory(&root.join("reference"))?;
    let search = root.join("search");
    for space in spaces {
        sync_directory(&search.join(space.directory_name()))?;
    }
    sync_directory(&search)?;
    sync_directory(root)?;
    Ok(())
}

// Normalize and validate in one lookup. Zero is reserved in bases.bin.
const FASTA_BASE: [(u8, u8); 256] = {
    let mut table = [(0, 0); 256];
    let mut i = 0;
    while i < table.len() {
        let upper = (i as u8).to_ascii_uppercase();
        if let Some(code) = base_code(upper) {
            table[i] = (upper, code);
        }
        i += 1;
    }
    table
};

fn parse_fasta_streaming(
    mut reader: impl BufRead,
    bases: &mut GlobalBaseWriter,
    mut rank: Option<&mut RankWriter>,
) -> Result<Vec<ContigRecord>> {
    let mut seen = HashSet::new();
    let mut contigs = Vec::new();
    const _: () = assert!(SEQUENCE_BLOCK.is_multiple_of(super::cpg_rank::RANK_BLOCK as usize));
    let mut block = [0; SEQUENCE_BLOCK];
    let mut normalized = [0; SEQUENCE_BLOCK];
    let mut until_check = 0;

    while let Some(name) = read_contig_name(&mut reader)? {
        if !seen.insert(name.clone()) {
            return Err(invalid(format!("duplicate contig ID: {name}")));
        }

        let mut m5 = md5::Context::new();
        let mut length = 0u64;
        let mut flush = |codes: &[u8], uppercase: &[u8]| -> Result<()> {
            m5.consume(uppercase);
            bases.push_codes(codes)?;
            if let Some(writer) = rank.as_mut() {
                writer.push_codes(codes)?;
            }
            length += codes.len() as u64;
            Ok(())
        };
        let mut used = 0;
        let mut line_start = true;
        loop {
            let chunk = reader.fill_buf()?;
            if chunk.is_empty() || (line_start && chunk[0] == b'>') {
                break;
            }
            // A refill (including a new gzip member) need not start a line.
            let mut len = 0;
            for &base in chunk {
                if matches!(base, b'\r' | b'\n') {
                    break;
                }
                let (uppercase, code) = FASTA_BASE[usize::from(base)];
                if code == 0 {
                    return Err(invalid(format!("invalid FASTA base byte: 0x{base:02x}")));
                }
                normalized[used] = uppercase;
                block[used] = code;
                used += 1;
                if used == block.len() {
                    flush(&block, &normalized)?;
                    used = 0;
                }
                len += 1;
            }
            let terminator = chunk.get(len).copied();
            line_start = terminator.is_some();
            let consumed = len + usize::from(line_start);
            reader.consume(consumed);
            if terminator == Some(b'\r') {
                // The LF may be in the next buffer.
                if !reader.fill_buf()?.starts_with(b"\n") {
                    return Err(invalid("expected LF after CR in FASTA sequence"));
                }
                reader.consume(1);
            }
            // Highly compressed FASTA can yield many buffers per file read.
            if consumed >= until_check {
                crate::runtime::cancel::check().map_err(invalid)?;
                until_check = 64 * 1024;
            }
            until_check = until_check.saturating_sub(consumed);
        }
        if used != 0 {
            flush(&block[..used], &normalized[..used])?;
        }
        if length == 0 {
            return Err(invalid(format!("FASTA contig {name} has no sequence")));
        }
        if let Some(writer) = rank.as_mut() {
            writer.finish_contig(&name)?;
        }
        contigs.push(ContigRecord {
            internal_id: contigs.len() as u64,
            name,
            base_offset: base_count(&contigs),
            base_length: length,
            m5: m5.finalize().into(),
        });
    }

    if contigs.is_empty() {
        return Err(invalid("FASTA contains no contig header"));
    }

    drop(seen);
    contigs.shrink_to_fit();
    Ok(contigs)
}

/// Only the identifier is stored in the reference. Skip the description in
/// the stream instead of constructing and retaining an arbitrary-sized line.
fn read_contig_name(reader: &mut impl BufRead) -> Result<Option<String>> {
    match reader.fill_buf()?.first() {
        None => return Ok(None),
        Some(b'>') => reader.consume(1),
        _ => return Err(invalid("invalid FASTA definition: expected '>'")),
    }
    let mut name = Vec::new();
    loop {
        let part = reader.fill_buf()?;
        if part.is_empty() {
            break;
        }
        let end = part.iter().position(u8::is_ascii_whitespace);
        let n = end.unwrap_or(part.len());
        // Keep the existing allocation guard for the identifier itself, not
        // the ignored description, whose length need not be bounded.
        if name.len() + n > 64 * 1024 * 1024 {
            return Err(invalid("FASTA contig ID exceeds 64 MiB"));
        }
        name.extend_from_slice(&part[..n]);
        reader.consume(n);
        if end.is_some() {
            reader.skip_until(b'\n')?;
            break;
        }
    }
    if name.is_empty() {
        return Err(invalid("FASTA header is missing a contig ID"));
    }
    if !valid_sam_reference_name(&name) {
        return Err(invalid("FASTA contig ID is not a valid SAM reference name"));
    }
    name.shrink_to_fit();
    Ok(Some(
        String::from_utf8(name).expect("validated SAM reference names are ASCII"),
    ))
}

fn open_fasta(path: &Path) -> Result<Box<dyn BufRead + Send>> {
    // Poll on actual reads, not on each base or line. This covers headers
    // and blank lines consumed inside the parser as well as sequence data.
    struct Input(File);

    impl Read for Input {
        fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
            crate::runtime::cancel::check().map_err(io::Error::other)?;
            let result = self.0.read(output);
            // A stopped FIFO producer may wake an interrupted read with EOF.
            crate::runtime::cancel::check().map_err(io::Error::other)?;
            result
        }
    }

    File::open(path)
        .and_then(|file| buffer_sequence(Input(file), Some(128 * 1024)))
        .map_err(|e| crate::runtime::input_file_error("FASTA", path, e).into())
}

#[cfg(test)]
pub(crate) mod test_support {
    use super::*;

    pub(crate) fn prepare_reference_base(input: &Path, output: &Path) -> Result<()> {
        let parent = output
            .parent()
            .filter(|path| !path.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."));
        fs::create_dir_all(parent)?;
        fs::create_dir(output)?;
        let manifest = write_canonical_artifact(input, output, false)?;
        write_manifest(output, &manifest)?;
        #[cfg(unix)]
        sync_artifact_directories(output, &[])?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn checkpoints_count_crossing_cpgs_but_never_cross_contigs() {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("input.fa");
        let root = dir.path().join("out");
        // Both a checkpoint and a full parser block end with a lowercase c.
        let seq = format!(
            "{}c\ng{}cgC",
            "a".repeat(511),
            "n".repeat(SEQUENCE_BLOCK - 514)
        );
        fs::write(&fasta, format!(">one\n{seq}\n>two\ngCG\n")).unwrap();
        prepare_reference(&fasta, &root).unwrap();
        let reference = super::super::CanonicalReference::open(&root).unwrap();
        let mut prefixes = Vec::new();
        assert_eq!(reference.load_cpg_rank(&mut prefixes).unwrap(), 3);
        assert_eq!(
            prefixes,
            [vec![0], vec![1; SEQUENCE_BLOCK / 512 - 1], vec![2, 2]].concat()
        );
        assert_eq!(
            fs::read_to_string(root.join("reference/cpg-dictionary.tsv")).unwrap(),
            "contig\tcpg_count\tfirst_cpg\none\t2\t1\ntwo\t1\t3\n"
        );
        let normalized = seq.replace('\n', "").to_ascii_uppercase();
        assert_eq!(
            reference.contigs()[0].m5,
            md5::compute(normalized.as_bytes()).0
        );
        assert_eq!(reference.packed_bases().last().unwrap() & 15, 0);
    }

    #[test]
    fn complete_blocks_keep_digest_and_pending_nibble_across_contigs() {
        let dir = tempfile::tempdir().unwrap();
        let fasta = dir.path().join("input.fa");
        let root = dir.path().join("out");
        let block = "aCgT".repeat(SEQUENCE_BLOCK / 4);
        fs::write(&fasta, format!(">one\nc\n>two\n{block}\n>three\ng\n")).unwrap();
        test_support::prepare_reference_base(&fasta, &root).unwrap();
        let reference = super::super::CanonicalReference::open(&root).unwrap();
        let normalized = block.to_ascii_uppercase();
        assert_eq!(
            reference.contigs()[1].m5,
            md5::compute(normalized.as_bytes()).0
        );
        assert_eq!(
            reference
                .sequence_by_internal_id(1, 0, SEQUENCE_BLOCK as u64)
                .unwrap(),
            normalized.as_bytes()
        );
        assert_eq!(reference.sequence_by_internal_id(2, 0, 1).unwrap(), b"G");
    }

    #[test]
    fn fasta_line_boundaries_are_independent_of_refills() {
        fn parse(input: &[u8], split: usize) -> Result<Vec<ContigRecord>> {
            let (first, second) = input.split_at(split);
            let dir = tempfile::tempdir()?;
            let mut bases = GlobalBaseWriter::new(&dir.path().join("bases"))?;
            parse_fasta_streaming(first.chain(second), &mut bases, None)
        }

        for input in [
            b">a\nACGT>b\nTGCA\n".as_slice(),
            b">a\nACGT\r>b\nTGCA\n",
            b">a\nACGT\rTGCA\n",
            b">a\nACGT\r",
        ] {
            for split in 0..=input.len() {
                assert!(parse(input, split).is_err(), "{input:?} split at {split}");
            }
        }

        let input = b">a desc\r\nac\r\nGT\n\r\n>b\nryN";
        let expected = parse(b">a\nACGT\n>b\nRYN\n", 0).unwrap();
        for split in 0..=input.len() {
            assert_eq!(parse(input, split).unwrap(), expected, "split at {split}");
        }
    }

    #[test]
    fn fasta_descriptions_do_not_have_to_fit_in_memory() {
        // Split the identifier and its delimiters across buffer boundaries.
        let input = b">chromosome ignored description\r\nACGT";
        let mut reader = io::BufReader::with_capacity(3, input.as_slice());
        assert_eq!(
            read_contig_name(&mut reader).unwrap().as_deref(),
            Some("chromosome")
        );
        let mut seq = Vec::new();
        reader.read_to_end(&mut seq).unwrap();
        assert_eq!(seq, b"ACGT");
    }

    #[test]
    fn sam_reference_name_contract() {
        assert!(valid_sam_reference_name(b"chr1"));
        assert!(valid_sam_reference_name(b"HLA-A*01:01"));
        assert!(!valid_sam_reference_name(b"*chr1"));
        assert!(!valid_sam_reference_name(b"=chr1"));
        assert!(!valid_sam_reference_name(b"chr 1"));
        assert!(!valid_sam_reference_name(b"chr[1]"));
    }
}

#[cfg(test)]
mod lifecycle_tests;
