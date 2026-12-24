# Reference Artifact

The current reference artifact is format `reference` version 2.

```text
REF_DIR/
├── manifest.json
├── reference/
│   ├── contigs.bin
│   ├── bases.bin
│   ├── cpg-rank.bin        # when Meth is selected
│   └── cpg-dictionary.tsv  # when Meth is selected
└── search/
    ├── dna/index.bin    # when DNA is selected
    ├── c2t/index.bin    # when Meth is selected
    └── g2a/index.bin    # when Meth is selected
```

The directory holds the reference sequence and the requested search indexes: DNA, C2T and G2A by default. Treat it as one unit. Do not edit or copy single files.

`run dna` requires the DNA index. `run meth` requires the C2T and G2A indexes. `export` needs only the sequence. The manifest records an index that was not requested as `absent`.

## Reference identity

The reference ID identifies the ordered contigs, regardless of FASTA line wrapping or sequence letter case. In FASTA order, append the following fields for each contig to a single SHA-256 digest:

1. The byte length of the contig name as a little-endian unsigned 64-bit integer, then the name bytes (the FASTA identifier, without its description).
2. The number of bases as a little-endian unsigned 64-bit integer.
3. The 16 raw bytes of the MD5 digest of the uppercase sequence, the same digest used for the BAM `@SQ M5` field.

The ID is `sha256:` followed by the lowercase hexadecimal digest. Changing a base (including an IUPAC ambiguity code), a contig name or the contig order changes the ID.

Rebuild older prepared references from the original FASTA in a new directory. To export a fragment file saved using a version 1 reference, use the matching version of CITLALI and the original prepared reference.

## Sampling and coordinates

Sampling begins at position zero of each contig. The word length is the floor of the logarithm of the total reference base count in the search alphabet's radix, minus one, clamped to a minimum of eight and a maximum of twelve bases in DNA or fifteen in C2T and G2A. The sampling stride is the word length minus seven, capped at six. A sampled word must fit inside its contig and contain only definite bases. C2T and G2A transformations preserve canonical coordinates.

## Components

| Path / component | Contract |
| --- | --- |
| `manifest.json` | Artifact version, canonical identity, contig/base counts, canonical-file metadata, completed search identities, producer information |
| `reference/contigs.bin` | Canonical contig dictionary |
| `reference/bases.bin` | Canonical sequence |
| `reference/cpg-rank.bin` | Optional forward CpG ordinal checkpoints for PAT |
| `reference/cpg-dictionary.tsv` | Human-readable [PAT dictionary for comparison with wgbstools](methylation.md#using-pat-with-wgbstools); not required to open the reference |
| `search/dna/index.bin` | Coordinate index using the A, C, G, T alphabet in that order |
| `search/c2t/index.bin` | Coordinate index using the A, C/T, G alphabet in that order |
| `search/g2a/index.bin` | Coordinate index using the A/G, C, T alphabet in that order |

A completed search component records its byte size and SHA-256 checksum. Canonical reference identities and component checksums use lowercase `sha256:<hex>` form.

## Optional CpG rank component

When Meth is selected, preparation records cumulative CpG checkpoints while reading the FASTA. The file starts with the eight ASCII bytes `CITLCPG1`, followed by little-endian u64 checkpoints in contig order (one at each 512-base boundary, beginning at position zero of each contig), the total CpG count as a little-endian u64, and the 32-byte canonical reference digest. A CG spanning a block boundary is included in the next checkpoint; a C and G across contig boundaries never form a CpG.

The optional `cpg_rank` manifest entry holds the fixed component path, byte count, and checksum. Only PAT output opens the file. If the reference has no entry, PAT computes the same checkpoints from the canonical bases.

## Search component layout

Each search component starts with an 80-byte little-endian header using magic `CITLSDX\0` and schema version 1, followed by a dense directory and packed array of postings. The header records the search space, canonical digest and base count, word length, stride, integer widths, and posting count.

Each transformed word is a radix-encoded key with its first digit most significant. The directory stores the start index of each key's bucket and the end index of the final bucket. Empty buckets have equal start and end indices. Directory entries occupy four bytes when the upper bound on the count fits in an unsigned 32-bit integer and eight bytes otherwise.

A posting contains a zero-based canonical global coordinate followed by a four-byte context. Coordinates occupy four bytes when the last reference position fits in an unsigned 32-bit integer and eight bytes otherwise. The context carries up to eight transformed bases on each side of the word, using two bits per base. The first base to the right of the word occupies the highest two bits, and the first base to the left occupies the lowest two bits. Ambiguous bases and positions outside the contig use digit three. Within each bucket, postings are sorted by context and then by coordinate.
