# Reference Artifact

The current reference artifact is format `reference` version 1.

```text
REF_DIR/
├── manifest.json
├── reference/
│   ├── contigs.bin
│   ├── bases.bin
│   ├── mask.bin
│   └── cpg-rank.bin   # when Meth is selected
└── search/
    ├── dna/index.bin    # when DNA is selected
    ├── c2t/index.bin    # when Meth is selected
    └── g2a/index.bin    # when Meth is selected
```

Every prepared artifact contains canonical reference data and the requested DNA, C2T and/or G2A search components. The default contains all three. The search components share one canonical reference identity. Alignment compares observed bases with the canonical sequence.

## Construction and coordinates

Preparation writes the packed canonical sequence, mask, contig dictionary, and reference identity first. The requested indexes share the packed canonical sequence and can be built together within the resource budget. For each index, two passes over the packed sequence count the postings per key and then fill their buckets. The builder sorts each bucket before writing the completed index.

Sampling begins at position zero of each contig. The word length is the floor of the logarithm of the total reference base count in the search alphabet's radix, minus one, clamped to a minimum of eight and a maximum of twelve bases in DNA or fifteen in C2T and G2A. The sampling stride is the word length minus seven, capped at six. A sampled word must fit inside its contig and contain only definite bases. C2T and G2A transformations preserve canonical coordinates.

## Components

| Path / component | Contract |
| --- | --- |
| `manifest.json` | Artifact version, canonical identity, contig/base counts, canonical-file metadata, completed search identities, producer information |
| `reference/contigs.bin` | Canonical contig dictionary |
| `reference/bases.bin` | Canonical sequence |
| `reference/mask.bin` | Canonical masking information |
| `reference/cpg-rank.bin` | Optional forward CpG ordinal checkpoints for PAT |
| `search/dna/index.bin` | Coordinate index using the A, C, G, T alphabet in that order |
| `search/c2t/index.bin` | Coordinate index using the A, C/T, G alphabet in that order |
| `search/g2a/index.bin` | Coordinate index using the A/G, C, T alphabet in that order |

A completed search component records its byte size and SHA-256 checksum. Canonical reference identities and component checksums use lowercase `sha256:<hex>` form.

## Optional CpG rank component

When Meth is selected, preparation records cumulative CpG checkpoints while reading the FASTA. This uses about one eight-byte checkpoint per 512 bases and does not change the canonical reference identity. The file starts with the eight ASCII bytes `CITLCPG1`, followed by little-endian u64 checkpoints in contig order (one at each 512-base boundary, beginning at position zero of each contig), the total CpG count as a little-endian u64, and the 32-byte canonical reference digest. A CG spanning a block boundary is included in the next checkpoint; a C and G across contig boundaries never form a CpG.

The optional `cpg_rank` manifest entry holds the fixed component path, byte count, and checksum. Only PAT output opens the file. If the reference has no entry, PAT computes the same checkpoints from the canonical bases. An advertised but damaged or mismatched component is rejected when read. Older CITLALI binaries that predate this manifest entry do not read newly prepared Meth references; existing references still work with the newer binary without rebuilding.

## Search component layout

Each search component starts with an 80-byte little-endian header using magic `CITLSDX\0` and schema version 1, followed by a dense directory and packed array of postings. The header records the search space, canonical digest and base count, word length, stride, integer widths, and posting count.

Each transformed word is a radix-encoded key with its first digit most significant. The directory stores the start index of each key's bucket and the end index of the final bucket. Empty buckets have equal start and end indices. Directory entries occupy four bytes when the upper bound on the count fits in an unsigned 32-bit integer and eight bytes otherwise.

A posting contains a zero-based canonical global coordinate followed by a four-byte context. Coordinates occupy four bytes when the last reference position fits in an unsigned 32-bit integer and eight bytes otherwise. The context carries up to eight transformed bases on each side of the word, using two bits per base. The first base to the right of the word occupies the highest two bits, and the first base to the left occupies the lowest two bits. Ambiguous bases and positions outside the contig use digit three. Within each bucket, postings are sorted by context and then by coordinate.

## Search-component opening checks

Mapping validates the header, layout, size, canonical identity, and bucket offsets of each required index. Export uses the canonical files and contig dictionary.

Treat the completed directory as one unit. Editing or copying individual component files can break manifest consistency.

Preparation constructs a fresh private artifact for each invocation. Canonical files and selected search components are completed first. CITLALI then writes `manifest.json` and publishes the directory with an atomic no-replace rename. See [Reference Preparation](../guide/reference.md) for retry behavior and [Reproducibility & Compatibility](compatibility.md) for release compatibility.

The manifest records the state of all three search components. Components omitted by `--indexes dna` or `--indexes meth` have `absent` state. `run dna` requires the DNA index and `run meth` requires the C2T and G2A indexes.
