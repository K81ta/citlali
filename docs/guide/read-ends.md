# Read ends and methylation bias

A dip in methylation near a read end can come from a primer, end repair or poor base quality. The choice of setting depends on whether those bases help place the fragment and where the effect begins.

## Locate the physical end

Two 100-base reads from a 160-base insert overlap for 40 bases. The last cycle of each read falls inside the insert. With a 75-base insert, both reads can sequence past the opposite end into an adapter. In that case the last template base occurs before the final sequencing cycle.

![Overlapping mates share the middle of a long insert. On a short insert each mate reads through the opposite end into adapter sequence.](../assets/fragment-ends.svg)

Keep the original FASTQs. The transition into adapter sequence and agreement between overlapping mates help establish where the insert ends. Removing an adapter in advance can erase the evidence that a read reached the end.

By default, `--adapter auto` checks the first 20,000 fragments across all input files for one kit per sample. It recognizes TruSeq, Nextera/DNA Prep, MGI and Element Elevate. If the evidence is weak or conflicting, automatic matching stays off. You can select a kit with `--adapter truseq`, `nextera`, `mgi` or `elevate`, or disable matching with `--adapter none`.

Use `--adapter1` or `--adapter2` to override either mate. Supply at least six A, C, G or T bases as they appear in that read, or `none` to disable matching for that mate. With one override, automatic detection uses only the other mate.

## Choose which evidence to exclude

| Observation | Setting | Effect |
| --- | --- | --- |
| Primer sequence or unreliable bases interfere with placement | `--trim` at 5′ or `--trim-3p` at 3′ | Exclude from alignment and methylation. Changing this requires a new run. |
| Bases align well but their methylation is biased | `--ignore` at 5′ or `--ignore-3p` at 3′ | Exclude only from methylation. You can [change this with export](results.md#export). |

Lengths are in bases, in raw sequencing order. One number applies to both mates. A pair of numbers always means R1,R2, even on the reverse strand. Use one number for single-end data. Each mate has its own exclusions. An observation from the other mate can still support a call at the same position.

Ignore lengths start after trimming. For example, `--trim 4,0 --ignore 2,0` removes the first four bases of R1 from placement and excludes its first six bases from methylation. R2 is unchanged.

Trim and ignore windows also affect [molecule retention](results.md#interpret-molecule-retention). The caller combines the remaining evidence from both mates before testing the molecule. The M-bias profiles show observations before these counting exclusions and before molecule filtering. Calibration uses its own CpG calls and has no non-conversion filter.

### Choose the origin for a 3′ length

- **`--end-3p read`** is the default. Count back from the last template base in every read, before any recognized adapter. Use this for a problem at the tail of each read.
- **`--end-3p fragment`** counts back from a known physical fragment end. Only sequenced bases within that window are affected. A read ending far inside a long insert loses nothing. If the end is unknown, no fragment-based 3′ cut is made.

For example, to exclude a four-base fill-in tract at the R2 start and the same end as seen by R1, try `--ignore 0,4 --ignore-3p 4,0 --end-3p fragment`. This assumes the bases are useful for alignment. Verify the extent on your library.

## Calibrate a PBAT library

### Inspect the starts separately

Use a representative library and the orientation indicated by its preparation. This screen varies each start from zero through twelve bases in steps of two. Adjust the range to bracket your expected primers.

```sh
citlali calibrate meth -r refs/genome -1 R1.fastq.gz -2 R2.fastq.gz \
  -d pbat --pairs 40000 --ends r1-5p,r2-5p --trim-range 0:12:2 \
  --end-3p fragment -o results/primer-screen
```

Each condition uses the same first 40,000 pairs, or all available pairs if fewer. Calibration detects the kit once for all conditions. When you request fewer than 20,000 pairs, the suggested run command includes the kit or `--adapter none` to preserve that decision. The sweep changes one end at a time while holding the other settings fixed. It does not try every combination. With no sweep or cases, calibration profiles just the supplied settings.

Open `results/primer-screen/calibrate.html`. Select a row in **Measured settings** to update the comparison and production command. **Placements** lists strand counts for each trim setting. In **Read ends**, use **Compare B** to overlay a second placement in rust. The lower strip shows the counts for placement A. Hover to inspect both placements. These profiles precede additional ignore settings. Base composition and mean quality use the raw input shared by all placements. Hover over each cycle to see its counts or open `calibrate-cycles.tsv`. Use **Export** to save the current view as SVG or PNG.

For a trim sweep, **Effect of trimming** compares each trim length with zero when available or with the preceding measured length. Inspect changes in placement, CpG calls, methylation and median resolved fragment length. Choose a baseline in **Comparison** to see how the selected setting changes the counts. Call transitions and unmatched groups are available for the pairs measured in `calibrate-changes.tsv`. Copy the candidate command and replace its reference, read and output placeholders before use.

Find where each mate begins to resemble its interior. If unusual composition and mismatches persist through cycle eight in R1 and cycle ten in R2, test A = 8 and B = 10. If only methylation changes, test an ignore setting as well. Replace these illustrative lengths with your own measurements.

### Test both ends together

Use a tab-separated candidate table to test the mirrored 3′ lengths and a counting-only alternative. The following shell command writes the exact header and two named rows.

```sh
printf 'name\ttrim\tignore\ttrim-3p\tignore-3p\nmirrored\t8,10\t0\t10,8\t0\ncounting\t0\t8,10\t0\t10,8\n' > ends.tsv
citlali calibrate meth -r refs/genome -1 R1.fastq.gz -2 R2.fastq.gz \
  -d pbat --pairs 40000 --end-3p fragment --cases ends.tsv \
  -o results/primer-check
```

Compare both rows with the unchanged baseline in `calibrate.tsv`. Review mapped pairs, methylated and unmethylated calls, unresolved calls and covered CpG sites. Use `calibrate-changes.tsv` to see whether fragments moved, disappeared or gained a placement. A higher call count can reflect retained primer sequence. Favor the shortest setting supported by the protocol and profiles that removes the artifact while preserving informative sequence.

### Apply the decision

Calibration produces a comparison, leaving the full library untouched. The `run_argv_json` column gives command arguments with placeholder paths. Transfer the selected settings to [the full mapping command](map.md#pbat) and check M-bias again. If the first lane differs from the others, screen another lane independently before applying one setting across the library.
