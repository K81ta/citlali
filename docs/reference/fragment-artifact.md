# Fragment Artifact

`run dna` and `run meth` write `mapping.citlali-fragments` by default. Use `--no-fragments` to omit it. `citlali export` reads this file and its matching prepared reference.

If mapping finishes but a later output step fails, the command still exits with an
error. When it can preserve the completed archive, it prints its path next to the
requested output directory (for example, `sample.recovered.citlali-fragments`).
Use that file with `citlali export` and the same prepared reference to regenerate
outputs in a new directory without remapping. To match the original outputs,
repeat any options supported by `export`, such as `--emit bam,coverage,pat`,
or `--no-mbias`. The archive already holds the read-group fields, including
`--platform`. No partial output directory is published. Interrupted runs, incomplete archives and runs with `--no-fragments`
do not create a recovery file. If the recovery name is occupied, CITLALI tries
the next numbered name (for example, `sample.recovered-1.citlali-fragments`).
Use separate output paths for concurrent runs: a competing recovery can replace
a file created between the name check and the rename.

## Semantic layers

| Layer | Contents |
| --- | --- |
| Run catalog | Producer software version, analysis mode including WGBS directionality, reference identity/contig dictionary, single-end or paired-end layout, trim and ignore lengths, where 3′ lengths start, adapter candidates, read-group ID, sample, library and platform |
| FragmentRecord stream | One finalized record for each fragment, in input order |
| Final summary | Fragment, physical, search and source counts |

The catalog records `--max-mate-gap` in base pairs, including its default of 1,000. For paired-end input, export reports the saved setting without remapping.

Adapter candidate sequences in the run catalog use canonical uppercase A/C/G/T, for both explicit and built-in candidates.

Export applies the saved trim lengths and the requested ignore lengths (saved values by default), and the start of the 3′ ignore length if `--end-3p` is given, to the original fragment intervals using the recorded template ends and physical geometry; it does not remap reads. It can also [replace the saved read-group fields](bam.md#header).

## Framing

The writer validates the header and reserves its memory before creating the archive file. An invalid or oversized header does not leave an empty archive.

| Part | Current contract |
| --- | --- |
| File magic | Eight bytes `CITLFRGZ` |
| Header | 32-bit little-endian length, postcard data of at most 8 MiB that starts with the format number, then a 32-bit little-endian CRC32 of that data |
| Block marker | `BLK2` |
| Block metadata | Fragment count, first ordinal, the stored and the decoded size of each of the 15 columns, CRC32 of the stored payload, and CRC32 of the marker and the metadata before it, in that order. The ordinal is 64-bit and the other fields are 32-bit. All are little-endian. |
| Block payload | The [columns](#columns), one after the other. Equal stored and decoded sizes indicate raw bytes. A smaller stored size indicates one Zstandard frame with its decoded size. The decoded block is bounded by 64 MiB. The writer closes a block at about 1 MiB of decoded data. |
| Trailer marker | `END1` |
| Trailer | 32-bit little-endian length, postcard summary of at most 1 MiB, then a 32-bit little-endian CRC32 of the encoded summary |

### Columns

A block stores each kind of value for all of its records together, in this order. Similar values compress better side by side. Integers are variable-length, seven bits in each byte.

| Column | Contents |
| --- | --- |
| Qualities | Phred+33 bytes, R1 before R2 |
| Sequences | Two bits per base for A, C, G and T, four bases in each byte. Each read starts a new byte. |
| Sequence exceptions | Runs of N and other IUPAC bases, only for reads that contain them |
| Names | Read names |
| Lengths | Name length, read lengths, and the number of bases of each read after the end of the fragment |
| Record flags | How the fragment length was resolved, `equal_best_distinct_identity`, whether the search was limited, and the number of sources |
| Fragment lengths | Resolved lengths |
| MAPQ | Of the fragment and of each source |
| Source flags | Orientation, chemistry, ties, and which bases can give methylation calls |
| Contigs | Contig of each source |
| Shared ranges | Reference ranges that all close competitors share |
| Interval shapes | Operation of each interval, the mates that cover it, and whether it continues the previous one |
| Interval lengths | Length of each interval |
| Read starts | Read positions that do not follow from the previous interval |
| Reference starts | First reference position of each source, and jumps between its intervals |

The bases and qualities of every read are restored exactly, including bases outside the alignment.

## Decoder contract

A complete decode validates the following properties.

- Format version, bounded lengths, and the CRCs of the header, the blocks and the trailer
- Fragment ordinal continuity and consistency with the library’s single-end or paired-end layout
- Column lengths, codes, read positions and reference coordinates, so that no record points outside its reads or its contig
- Reference identity and contig dictionary
- Fragment total, mapped/unmapped totals, and EOF

A consumer must reach the completed trailer for full artifact validation. Other summary counts are kept as recorded by the producer for reporting, not recomputed for validation.

Molecule grouping uses the unclipped 5′ end of each mate in the deterministic representative alignment. It is extended outward from the mate's earliest aligned base in a source that does not tie. A tied source supplies the end only when the mate has no other. The key combines these ends with their contig and orientation, the read role and conversion strand for bisulfite libraries, and the resolved fragment length, if known, for single-end reads. Whether a base is certain does not affect the key.

Downstream processing derives molecule keys and group identifiers from the representative alignment. MAPQ plays no role in the keys. It is used only to [choose the representative](bam.md#duplicate-marking) of a group.

The header starts with a format number. `citlali export` reads only the current fragment format. Run `citlali --version` to see the format supported by your executable. See [Compatibility](compatibility.md).

## Placement and confidence

The summary `states` array is ordered `[Mapped, Unmapped]`. Every record stores whether its search was limited and has a separate `equal_best_distinct_identity` flag. A mapped record holds one deterministic representative alignment, as one or more genomic sources. Separated mate pieces can belong to the same source.

Each source stores its contig, orientation, chemistry and aligned intervals. An interval is a match, an insertion or a deletion. It gives the length, the start in each mate that covers it, and the start on the reference. Bases in no interval are clipped.

A match interval is either certain or uncertain. In methylation runs, bases are uncertain if optimal alignments of the selected placement put them at different coordinates, or if they lie near an ambiguous junction or in an unsupported terminal extension. They appear in the BAM as ordinary aligned bases but give no methylation evidence. DNA runs mark every match as certain, because no DNA output uses the distinction.

The mapper judges the confidence of each placement and stores the results, not the scores behind them:

- the [MAPQ](bam.md#estimated-mapq) of the fragment and of each source, which is 0 only for the sources that tie;
- whether a source ties and whether its original close competitors share any coordinates for duplicate grouping;
- whether [cytosine conversion](methylation.md#when-placement-depends-on-cytosine-conversion) rules out all methylation evidence from the source;
- which certain bases of a source are [accepted for methylation calls](methylation.md#confidence-of-the-placement): none, all, or those in the ranges that pass both the original and conversion checks.

Export uses the conversion decisions saved during mapping. To test saved reads against new competing placements or apply a new conversion check, remap the original reads.

Export applies the stored `state_dependent` flag first. When set, it excludes the entire source in every cytosine context, even if the record also stores support for all coordinates or for shared ranges. When some coordinates survive rescoring, the mapper leaves the flag clear and stores only the shared ranges that passed both checks. Withholding a call at raw offset zero leaves the physical 5′ end and the duplicate key unchanged.

These results cover the placements kept by the [heuristic search](placement.md). Export uses them as they are, so a later version with other MAPQ rules applies them only to newly mapped reads. The duplicate and molecular counting rules are applied at export. See also [BAM projection](bam.md#placement-projection).
