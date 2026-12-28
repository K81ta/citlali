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

Rebuild older prepared references from the original FASTA in a new directory. To export an older fragment archive, use the producing release and the matching prepared reference.

## Sampling and coordinates

Format 5 keeps the DNA q-gram index unchanged. DNA sampling begins at position zero of each contig. The word length is the floor of the base-four logarithm of the total reference length minus one, clamped to 8–12 bases. Word lengths 8–9, 10–11 and 12 use strides 1, 3 and 5, respectively.

C2T and G2A preserve canonical coordinates. Each uses centered open syncmers (`k=13, s=7, t=3`). A 13-mer qualifies when the leftmost minimum SplitMix64 hash of its seven internal 7-mers occurs at zero-based offset 3. A reference key needs 34 Huffman bits starting there. Words and keys stop at ambiguous bases and contig ends.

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

Each index has a directory followed by a packed array of postings. Opening an index checks its byte length and requires nondecreasing directory offsets from zero to the exact posting count.

The DNA index has no header or footer. Each DNA word is a radix-encoded key with its first digit most significant. The directory stores the start index of each key's bucket and the end index of the final bucket. Empty buckets have equal start and end indices. Directory entries occupy four bytes when the upper bound on the count fits in an unsigned 32-bit integer and eight bytes otherwise.

A DNA posting contains a zero-based canonical global coordinate followed by a four-byte context. Coordinates occupy four bytes when the last reference position fits in an unsigned 32-bit integer and eight bytes otherwise. The context carries up to eight transformed bases on each side of the word, using two bits per base. The first base to the right of the word occupies the highest two bits, and the first base to the left occupies the lowest two bits. Ambiguous bases and positions outside the contig use digit three. Within each bucket, postings are sorted by context and then by coordinate.

Each WGBS index begins with a 32-byte header containing `CTLMETH2`, the space (1 for C2T, 2 for G2A), the directory bit count, tag, offset and coordinate widths in bytes, three zero bytes and the base and posting counts as little-endian u64 values.

In C2T, the Huffman codes for C/T, A and G are `0`, `10` and `11`. In G2A the same codes represent A/G, C and T. The `permute34` bijection mixes all 34 bits of the Huffman prefix. The high `dir_bits` bits select the radix bucket and the remaining `34 - dir_bits` bits form the tag. Queries must match all 34 bits. The directory can grow to 18 or 26 bits to reduce the tag width to two bytes or one byte, respectively, when the estimated combined size of the directory and postings does not increase. Each bucket stores compact little-endian `[tag, coordinate]` records sorted by tag and then by zero-based global coordinate.
