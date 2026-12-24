# Reference Artifact

The current reference artifact is format 3.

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

`run dna` requires the DNA index. `run meth` requires the C2T and G2A indexes. `export` needs only the sequence. An index that was not requested has no file. PAT additionally uses saved CpG checkpoints when available.

## Reference identity

The reference ID identifies the ordered contigs, regardless of FASTA line wrapping or sequence letter case. In FASTA order, append the following fields for each contig to a single SHA-256 digest:

1. The byte length of the contig name as a little-endian unsigned 64-bit integer, then the name bytes (the FASTA identifier, without its description).
2. The number of bases as a little-endian unsigned 64-bit integer.
3. The 16 raw bytes of the MD5 digest of the uppercase sequence, the same digest used for the BAM `@SQ M5` field.

The ID is `sha256:` followed by the lowercase hexadecimal digest. Changing a base (including an IUPAC ambiguity code), a contig name or the contig order changes the ID.

Rebuild older prepared references from the original FASTA in a new directory. Format 3 preserves format 2 reference IDs, so an archive saved with format 2 can be exported against that rebuilt reference. To export a fragment file saved using a version 1 reference, use the matching version of CITLALI and the original prepared reference.

## Sampling and coordinates

Sampling begins at position zero of each contig. The word length is the floor of the logarithm of the total reference base count in the search alphabet's radix, minus one, clamped to a minimum of eight and a maximum of twelve bases in DNA or fifteen in C2T and G2A. The sampling stride is the word length minus seven, capped at six. A sampled word must fit inside its contig and contain only definite bases. C2T and G2A transformations preserve canonical coordinates.

## Components

| Path / component | Contract |
| --- | --- |
| `manifest.json` | Format number and ordered contig dictionary |
| `reference/bases.bin` | Two IUPAC codes per byte, high nibble first; an odd final base has a zero low nibble |
| `reference/cpg-rank.bin` | Optional forward CpG ordinal checkpoints for PAT |
| `reference/cpg-dictionary.tsv` | Human-readable [PAT dictionary for comparison with wgbstools](methylation.md#using-pat-with-wgbstools); not required to open the reference |
| `search/dna/index.bin` | Coordinate index using the A, C, G, T alphabet in that order |
| `search/c2t/index.bin` | Coordinate index using the A, C/T, G alphabet in that order |
| `search/g2a/index.bin` | Coordinate index using the A/G, C, T alphabet in that order |

The manifest contains only `format` (the integer `3`) and `contigs`. Each contig has a `name`, a `length` in bases, and an `m5` field containing the 32 hexadecimal digits of its SAM M5. In array order, each contig begins where its predecessor ends; packing continues across contig boundaries.

Each binary index has a 32-byte footer. The component identity is the SHA-256 of the ASCII string `CITLALI-REFERENCE-COMPONENT`, a zero byte, the raw 32-byte reference digest, and the ASCII role (`dna`, `c2t`, `g2a` or `cpg-rank`). This rejects an index from another genome of the same length as well as a C2T index placed at the G2A path. The search indexes store that identity directly; it does not checksum the postings. Keep the directory together; use an external checksum if verifying a copy or transfer.

## Optional CpG rank component

When Meth is selected, preparation writes one little-endian u64 cumulative CpG count at each 512-base boundary, starting at position zero of each contig. A CG spanning a block boundary is included in the next checkpoint; bases from different contigs never form a CpG. The last checkpoint is followed by the total CpG count (u64) and a 32-byte footer: SHA-256 of the checkpoint bytes, the total in its on-disk encoding, then the raw CpG-rank component identity. PAT verifies that digest when loading the table, so an altered checkpoint cannot silently shift CpG ordinals. Only PAT opens this file. A missing file is rebuilt in memory from the canonical bases, while a malformed file produces an error.

## Search component layout

Each index consists of a dense directory, a packed array of postings, and its component identity. Geometry is calculated from the search alphabet and total reference length. Opening an index checks its byte length and requires nondecreasing directory offsets from zero to the exact posting count.

Each transformed word is a radix-encoded key with its first digit most significant. The directory stores the start index of each key's bucket and the end index of the final bucket. Empty buckets have equal start and end indices. Directory entries occupy four bytes when the upper bound on the count fits in an unsigned 32-bit integer and eight bytes otherwise.

A posting contains a zero-based canonical global coordinate followed by a four-byte context. Coordinates occupy four bytes when the last reference position fits in an unsigned 32-bit integer and eight bytes otherwise. The context carries up to eight transformed bases on each side of the word, using two bits per base. The first base to the right of the word occupies the highest two bits, and the first base to the left occupies the lowest two bits. Ambiguous bases and positions outside the contig use digit three. Within each bucket, postings are sorted by context and then by coordinate.
