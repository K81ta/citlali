use super::contigs::{base_count, reference_digest, sha256_label, ContigRecord};
use super::contract::{load_manifest, Manifest, BASES_PATH, CPG_RANK_PATH};
use super::cpg_rank::{count_cpgs, cpg_positions, read_cpg_count, read_rank, RANK_BLOCK};
use super::error::{invalid, resource, Result};
use super::packing::{
    decode_base, definite_words, map_file, packed_base_at, reserved_base_code,
    validate_base_layout, BASE_PAIRS,
};
use crate::runtime::prefetch::prefetch;
use crate::search::{ContigCursor, SearchSpace};
use memmap2::Mmap;
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::OnceLock;

pub struct CanonicalReference {
    reference_id: String,
    contigs: Vec<ContigRecord>,
    bases: Mmap,
    cpg_rank: PathBuf,
    cpg_count: OnceLock<u64>,
}

pub(crate) struct WorkingMemory {
    pub(crate) with_indexes: usize,
    pub(crate) without_indexes: usize,
}

impl CanonicalReference {
    pub fn open(root: &Path) -> Result<Self> {
        Self::from_manifest(root, load_manifest(root)?)
    }

    /// Budget the packed bases and selected indexes before mapping them.
    /// Export only opens the canonical reference.
    pub(crate) fn open_budgeted(
        root: &Path,
        spaces: &[SearchSpace],
        budget_bytes: u64,
    ) -> Result<(Self, WorkingMemory)> {
        let manifest = load_manifest(root)?;
        let canonical = super::resource::canonical_memory_bytes(&manifest.contigs)?;
        let mut bytes = canonical;
        for &space in spaces {
            let path = crate::search::index_path(root, space);
            let component = std::fs::metadata(&path)
                .map_err(|e| crate::search::index_file_error(space, &path, e))?;
            bytes = bytes
                .checked_add(component.len())
                .ok_or_else(|| resource("prepared reference size overflows"))?;
        }
        let with_indexes = budget_bytes.checked_sub(bytes).ok_or_else(|| {
            resource(format!("memory budget of {budget_bytes} bytes cannot hold the {bytes}-byte reference and selected search components"))
        })?;
        let without_indexes = usize::try_from(budget_bytes - canonical)
            .map_err(|_| resource("working memory exceeds the address space"))?;
        let working = WorkingMemory {
            with_indexes: with_indexes as usize,
            without_indexes,
        };
        Ok((Self::from_manifest(root, manifest)?, working))
    }

    pub(super) fn from_manifest(root: &Path, manifest: Manifest) -> Result<Self> {
        let contigs = manifest.contigs;
        let count = base_count(&contigs);
        let bases = map_file(&root.join(BASES_PATH))?;
        validate_base_layout(count, &bases)?;
        Ok(Self {
            reference_id: sha256_label(&reference_digest(&contigs)),
            contigs,
            bases,
            cpg_rank: root.join(CPG_RANK_PATH),
            cpg_count: OnceLock::new(),
        })
    }

    /// The number of rank checkpoints, one for each started block of a contig.
    pub(crate) fn cpg_rank_blocks(&self) -> usize {
        let blocks = |contig: &ContigRecord| contig.base_length.div_ceil(RANK_BLOCK);
        self.contigs.iter().map(blocks).sum::<u64>() as usize
    }

    /// Fills in the number of CpGs before each block and returns the total.
    pub(crate) fn load_cpg_rank(&self, prefixes: &mut Vec<u64>) -> Result<u64> {
        let blocks = self.cpg_rank_blocks();
        if let Some(total) = read_rank(&self.cpg_rank, self.base_count(), blocks, prefixes)? {
            return Ok(total);
        }
        let mut total = 0;
        for contig in &self.contigs {
            for start in (0..contig.base_length).step_by(RANK_BLOCK as usize) {
                prefixes.push(total);
                total += self.count_cpgs(contig, start..start + RANK_BLOCK);
            }
        }
        Ok(total)
    }

    /// The number of CpGs in the reference. A reference prepared for DNA only
    /// has to be scanned, once.
    pub(crate) fn cpg_count(&self) -> Result<u64> {
        if let Some(&count) = self.cpg_count.get() {
            return Ok(count);
        }
        let blocks = self.cpg_rank_blocks();
        let count = match read_cpg_count(&self.cpg_rank, self.base_count(), blocks)? {
            Some(count) => count,
            None => {
                let whole = |contig| self.count_cpgs(contig, 0..contig.base_length);
                self.contigs.iter().map(whole).sum()
            }
        };
        Ok(*self.cpg_count.get_or_init(|| count))
    }

    /// Counts the CpGs that start in `range` and end on the same contig.
    pub(crate) fn count_cpgs(&self, contig: &ContigRecord, range: Range<u64>) -> u64 {
        count_cpgs(&self.bases, cpg_starts(contig, range))
    }

    /// The positions of the CpGs that `count_cpgs` counts.
    pub(crate) fn cpg_positions(
        &self,
        contig: &ContigRecord,
        range: Range<u64>,
    ) -> impl Iterator<Item = u64> + '_ {
        let offset = contig.base_offset;
        cpg_positions(&self.bases, cpg_starts(contig, range)).map(move |p| p - offset)
    }

    pub fn base_count(&self) -> u64 {
        base_count(&self.contigs)
    }

    pub fn reference_id(&self) -> &str {
        &self.reference_id
    }

    pub fn contigs(&self) -> &[ContigRecord] {
        &self.contigs
    }

    pub(crate) fn packed_bases(&self) -> &[u8] {
        &self.bases
    }

    #[inline]
    pub(crate) fn definite(word: u64) -> bool {
        super::packing::definite(word)
    }

    /// An unchecked packed read must stay within a contig and have only
    /// definite bases. Inspect just the requested words, without allocating
    /// an auxiliary bitmap for the full reference.
    #[inline]
    pub(crate) fn may_be_irregular(&self, window: Range<u64>) -> bool {
        window.is_empty()
            || ContigCursor::new(self)
                .locate(window.start, window.end - window.start)
                .is_none()
            || !definite_words(&self.bases, window)
    }

    /// Announce a later read of the packed bases from a position on.
    #[inline]
    pub(crate) fn prefetch(&self, position: u64) {
        prefetch(&self.bases, (position / 2) as usize);
    }

    pub fn contig_by_internal_id(&self, internal_id: u64) -> Result<&ContigRecord> {
        let index = usize::try_from(internal_id)
            .map_err(|_| invalid(format!("internal contig ID is too large: {internal_id}")))?;
        let record = self
            .contigs
            .get(index)
            .ok_or_else(|| invalid(format!("unknown internal contig ID: {internal_id}")))?;
        Ok(record)
    }

    pub fn sequence_by_internal_id(
        &self,
        internal_id: u64,
        start: u64,
        length: u64,
    ) -> Result<Vec<u8>> {
        let mut output = Vec::new();
        self.append_sequence(internal_id, start, length, &mut output, &BASE_PAIRS)?;
        Ok(output)
    }

    #[cfg(feature = "diagnostics")]
    pub(crate) fn base_by_internal_id(&self, internal_id: u64, coordinate: u64) -> Result<u8> {
        let record = self.contig_by_internal_id(internal_id)?;
        if coordinate >= record.base_length {
            return Err(invalid(format!(
                "requested base crosses contig {}",
                record.name
            )));
        }
        self.base_at(record.base_offset + coordinate)
    }

    #[inline]
    pub(crate) fn base_at(&self, position: u64) -> Result<u8> {
        decode_base(packed_base_at(&self.bases, position))
    }

    /// Append a contig interval to the caller's buffer, projecting each decoded IUPAC base.
    pub(crate) fn append_sequence(
        &self,
        internal_id: u64,
        start: u64,
        length: u64,
        output: &mut Vec<u8>,
        alphabet: &[[u8; 2]; 256],
    ) -> Result<()> {
        let record = self.contig_by_internal_id(internal_id)?;
        let end = start
            .checked_add(length)
            .ok_or_else(|| invalid("requested sequence range overflow"))?;
        if end > record.base_length {
            return Err(invalid(format!(
                "requested sequence range crosses contig {}",
                record.name
            )));
        }
        if length == 0 {
            return Ok(());
        }
        let capacity =
            usize::try_from(length).map_err(|_| invalid("requested sequence is too large"))?;
        output
            .try_reserve_exact(capacity)
            .map_err(|e| resource(format!("allocating reference sequence: {e}")))?;
        let mut position = record.base_offset + start;
        let end = record.base_offset + end;
        let base = |pos| {
            let b = alphabet[usize::from(packed_base_at(&self.bases, pos))][1];
            if b == 0 {
                return Err(reserved_base_code());
            }
            Ok(b)
        };
        if position % 2 == 1 {
            output.push(base(position)?);
            position += 1;
        }
        let pairs = &self.bases[(position / 2) as usize..(end / 2) as usize];
        let decoded = output.len();
        output.resize(decoded + 2 * pairs.len(), 0);
        for (bases, &pair) in output[decoded..].as_chunks_mut().0.iter_mut().zip(pairs) {
            let decoded = alphabet[usize::from(pair)];
            if decoded[0] == 0 || decoded[1] == 0 {
                return Err(reserved_base_code());
            }
            *bases = decoded;
        }
        if end % 2 == 1 {
            output.push(base(end - 1)?);
        }
        Ok(())
    }
}

/// The packed positions in a range of a contig that can start a CpG, which the
/// last base cannot.
fn cpg_starts(contig: &ContigRecord, range: Range<u64>) -> Range<u64> {
    let end = range.end.min(contig.base_length.saturating_sub(1));
    contig.base_offset + range.start.min(end)..contig.base_offset + end
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mapping_charges_only_canonical_bases_and_selected_index_files() {
        let directory = tempfile::tempdir().unwrap();
        let (fasta, artifact) = (directory.path().join("r.fa"), directory.path().join("ref"));
        let bases = b"ACGTTGCATC".repeat(2000);
        std::fs::write(&fasta, [b">r\n", bases.as_slice(), b"\n"].concat()).unwrap();
        crate::reference::prepare_reference(&fasta, &artifact).unwrap();
        let manifest = load_manifest(&artifact).unwrap();
        let canonical = super::super::resource::canonical_memory_bytes(&manifest.contigs).unwrap();
        let size = |space| {
            std::fs::metadata(crate::search::index_path(&artifact, space))
                .unwrap()
                .len()
        };
        let budget = 1 << 30;
        let open = |spaces: &[SearchSpace], budget| {
            CanonicalReference::open_budgeted(&artifact, spaces, budget)
        };
        for spaces in [
            &[SearchSpace::Dna][..],
            &[SearchSpace::C2t],
            &[SearchSpace::G2a],
            &[SearchSpace::C2t, SearchSpace::G2a],
            &[],
        ] {
            let fixed = canonical + spaces.iter().map(|&s| size(s)).sum::<u64>();
            let (_, working) = open(spaces, budget).unwrap();
            assert_eq!(working.with_indexes as u64, budget - fixed);
            assert_eq!(working.without_indexes as u64, budget - canonical);
            assert!(open(spaces, fixed).is_ok());
            assert!(open(spaces, fixed - 1).is_err());
        }
    }

    #[test]
    fn packed_windows_respect_contig_edges_and_the_last_partial_word() {
        let dir = tempfile::tempdir().unwrap();
        let (fasta, root) = (dir.path().join("r.fa"), dir.path().join("ref"));
        let sequence = format!(">a\n{}\n>b\n{}\n", "A".repeat(201), "C".repeat(318));
        std::fs::write(&fasta, sequence).unwrap();
        crate::reference::test_support::prepare_reference_base(&fasta, &root).unwrap();
        let reference = CanonicalReference::open(&root).unwrap();
        let mut cursor = ContigCursor::new(&reference);
        for (start, len, expected) in [
            (201, 318, Some((1, 0))),
            (518, 2, None),
            (200, 2, None),
            (200, 1, Some((0, 200))),
            (519, 1, None),
            (u64::MAX, 2, None),
            (202, u64::MAX, None),
            (202, 1, Some((1, 1))),
        ] {
            assert_eq!(cursor.locate(start, len), expected);
        }
        for start in 0_u64..519 {
            for len in [1, 2, 15, 16, 17, 31, 32, 384] {
                let end = start + len;
                let first = start & !1;
                let last = first + (end - first).next_multiple_of(16);
                let crosses = start < 201 && end > 201;
                assert_eq!(
                    reference.may_be_irregular(start..end),
                    crosses || last > 519
                );
            }
        }
        for start in [519, 1 << 40, u64::MAX - 31] {
            assert!(reference.may_be_irregular(start..start + 31));
        }
    }

    #[test]
    fn cpgs_are_counted_within_contigs_from_every_offset() {
        let directory = tempfile::tempdir().unwrap();
        let (fasta, artifact) = (directory.path().join("r.fa"), directory.path().join("ref"));
        // Pairs across words and across contigs, soft-masked and ambiguous bases.
        let long = [b"cgCGNCGACgSGCS".repeat(5), b"C".to_vec()].concat();
        let contigs: [&[u8]; 4] = [&long, b"GCG", b"C", b"GTTCG"];
        let mut text = Vec::new();
        for (i, contig) in contigs.iter().enumerate() {
            text.extend(format!(">c{i}\n").bytes().chain(contig.iter().copied()));
            text.push(b'\n');
        }
        std::fs::write(&fasta, text).unwrap();
        crate::reference::prepare_reference(&fasta, &artifact).unwrap();
        let open = || CanonicalReference::open(&artifact).unwrap();
        let reference = open();
        let mut total = 0;
        for (contig, bases) in reference.contigs().iter().zip(contigs) {
            let bases = bases.to_ascii_uppercase();
            let starts: Vec<_> = (0..contig.base_length)
                .filter(|&p| bases[p as usize..].starts_with(b"CG"))
                .collect();
            total += starts.len() as u64;
            for start in 0..=contig.base_length {
                for end in start..=contig.base_length + 1 {
                    let expected: Vec<_> = starts
                        .iter()
                        .copied()
                        .filter(|p| (start..end).contains(p))
                        .collect();
                    let found: Vec<_> = reference.cpg_positions(contig, start..end).collect();
                    assert_eq!(found, expected);
                    let count = reference.count_cpgs(contig, start..end);
                    assert_eq!(count, expected.len() as u64);
                }
            }
        }
        assert_eq!(reference.cpg_count().unwrap(), total);
        // A reference prepared for DNA only has no rank file.
        std::fs::remove_file(artifact.join(CPG_RANK_PATH)).unwrap();
        assert_eq!(open().cpg_count().unwrap(), total);
    }

    #[test]
    fn sequences_match_single_bases_at_every_offset() {
        let directory = tempfile::tempdir().unwrap();
        let (fasta, artifact) = (directory.path().join("r.fa"), directory.path().join("ref"));
        // Contigs of odd length start at both nibbles.
        let contigs: [&[u8]; 3] = [b"ACMGRSVTWYHKDBN", b"TTGACNACG", b"GATTACAGATTACA"];
        let text: String = contigs
            .iter()
            .enumerate()
            .map(|(i, c)| format!(">c{i}\n{}\n", std::str::from_utf8(c).unwrap()))
            .collect();
        std::fs::write(&fasta, text).unwrap();
        crate::reference::prepare_reference(&fasta, &artifact).unwrap();
        let reference = CanonicalReference::open(&artifact).unwrap();
        for (id, bases) in contigs.iter().enumerate() {
            let id = id as u64;
            for start in 0..=bases.len() {
                for end in start..=bases.len() {
                    let found =
                        reference.sequence_by_internal_id(id, start as u64, (end - start) as u64);
                    assert_eq!(found.unwrap(), bases[start..end]);
                    let mut projected = vec![b'!'];
                    reference
                        .append_sequence(
                            id,
                            start as u64,
                            (end - start) as u64,
                            &mut projected,
                            &BASE_PAIRS.map(|p| p.map(|b| b.to_ascii_lowercase())),
                        )
                        .unwrap();
                    assert_eq!(projected[0], b'!');
                    assert_eq!(projected[1..], bases[start..end].to_ascii_lowercase());
                }
                let beyond = (bases.len() - start + 1) as u64;
                assert!(reference
                    .sequence_by_internal_id(id, start as u64, beyond)
                    .is_err());
            }
        }
    }
}
