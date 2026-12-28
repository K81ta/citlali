# Reference Artifact

Run `citlali --version` to see the prepared-reference format supported by your executable.

```text
REF_DIR/
├── manifest.json
├── reference/
│   ├── bases.bin
│   ├── cpg-rank.bin        # when Meth is selected
│   └── cpg-dictionary.tsv  # when Meth is selected
└── search/
    ├── dna/index.bin    # when DNA is selected
    ├── c2t/index.bin    # when Meth is selected
    └── g2a/index.bin    # when Meth is selected
```

The directory holds the reference sequence and the requested search indexes: DNA, C2T and G2A by default. Treat it as one unit. Do not edit or copy single files.

`run dna` requires the DNA index. `run meth` requires the C2T and G2A indexes. `export` needs only the sequence. An index that was not requested has no file. PAT and CpG counting additionally use saved CpG checkpoints when available.

## Reference identity

The reference ID identifies the ordered contigs, regardless of FASTA line wrapping or sequence letter case. In FASTA order, append the following fields for each contig to a single SHA-256 digest:

1. The byte length of the contig name as a little-endian unsigned 64-bit integer, then the name bytes (the FASTA identifier, without its description).
2. The number of bases as a little-endian unsigned 64-bit integer.
3. The 16 raw bytes of the MD5 digest of the uppercase sequence, the same digest used for the BAM `@SQ M5` field.

The ID is `sha256:` followed by the lowercase hexadecimal digest. Changing a base (including an IUPAC ambiguity code), a contig name or the contig order changes the ID.

Format 5 changes the converted indexes. Rebuild older prepared references from the original FASTA in a new directory, including directories prepared for DNA alone. To export an older fragment archive, use the producing release and the matching prepared reference.

## Sampling and coordinates

Sampling begins at position zero of each contig. The word length is the floor of the logarithm of the total reference base count in the search alphabet's radix, minus one, clamped to a minimum of eight and a maximum of twelve bases in DNA or sixteen in C2T and G2A. Word lengths 8–9 use stride 1, lengths 10–11 use stride 3 and longer words use stride 5. A sampled word must fit inside its contig and contain only definite bases. C2T and G2A transformations preserve canonical coordinates.

For a reference of 3.1 billion bases, each converted index has at most 620 million postings of seven bytes each and a directory of `3^16 + 1` four-byte offsets. The two indexes and the packed reference together need at most 10.58 GB (decimal) for these arrays. Contig metadata, working buffers and output processing require additional memory. See [memory budgeting](../guide/results.md#memory-budget).

## Components

| Path / component | Contract |
| --- | --- |
| `manifest.json` | Format number and ordered contig dictionary |
| `reference/bases.bin` | Two IUPAC codes per byte, high nibble first; an odd final base has a zero low nibble |
| `reference/cpg-rank.bin` | Optional forward CpG ordinal checkpoints for PAT and CpG counting |
| `reference/cpg-dictionary.tsv` | Human-readable [PAT dictionary for comparison with wgbstools](methylation.md#using-pat-with-wgbstools); not required to open the reference |
| `search/dna/index.bin` | Coordinate index using the A, C, G, T alphabet in that order |
| `search/c2t/index.bin` | Coordinate index using the A, C/T, G alphabet in that order |
| `search/g2a/index.bin` | Coordinate index using the A/G, C, T alphabet in that order |

The manifest contains only `format` (the prepared-reference format number) and `contigs`. Each contig has a `name`, a `length` in bases, and an `m5` field containing the 32 hexadecimal digits of its SAM M5. In array order, each contig begins where its predecessor ends; packing continues across contig boundaries.

The binary components do not contain checksums or reference IDs. Checks catch malformed structure and truncation, but cannot detect all altered bytes or distinguish files from different references that have the same layout. Keep the directory together and use an external checksum to verify a transfer.

## Optional CpG rank component

When Meth is selected, preparation writes one little-endian u64 cumulative CpG count at each 512-base boundary, starting at position zero of each contig. A CG spanning a block boundary is included in the next checkpoint; bases from different contigs never form a CpG. The last checkpoint is followed by the total CpG count as a little-endian u64. PAT and the counting of CpG calls for the coverage and CpG outputs open this file. If the file is absent, they compute the checkpoints from the canonical bases. Reading only the total checks the file length and verifies that the total does not exceed half the number of reference bases. Loading the checkpoints also verifies that they start at zero, never decrease and never exceed the total.

## Search component layout

Each index consists of a dense directory followed by a packed array of postings, with no header or footer. Geometry is calculated from the search alphabet and total reference length. Opening an index checks its byte length and requires nondecreasing directory offsets from zero to the exact posting count.

Each transformed word is a radix-encoded key with its first digit most significant. The directory stores the start index of each key's bucket and the end index of the final bucket. Empty buckets have equal start and end indices. Directory entries occupy four bytes when the upper bound on the count fits in an unsigned 32-bit integer and eight bytes otherwise.

A posting starts with a zero-based canonical global coordinate. Coordinates occupy four bytes when the last reference position fits in an unsigned 32-bit integer and eight bytes otherwise. The following context depends on the search space.

- **DNA** uses four bytes with two bits per base for eight bases on each side. The nearest right base occupies the highest two bits and the nearest left base the lowest two bits. Ambiguous bases and positions outside the contig use digit three.
- **C2T and G2A** use three bytes, with the left flank in the low 12 bits and the right flank in the high 12 bits of a little-endian integer. Each flank starts with code zero. Moving outward from the word, update `code = 3 × code + digit + 1` for each definite base. Stop at the first ambiguous base, the contig boundary or seven bases. Codes 0 through 3279 cover all lengths, including empty flanks.

Postings in each bucket sort by decoded context and then by coordinate. The decoded order compares the right flank nearest base first, then the left flank farthest base first. Missing positions use digit three.
