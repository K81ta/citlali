# Compare methylation end settings

Use `citlali calibrate meth` before mapping a large library when choosing how much of each read end to exclude. It runs the same mapper and molecule-level CpG caller as `run meth` on the same prefix of the input FASTQ(s). It measures alternatives; it does not choose or apply a setting. Use the prepared reference and FASTQs from [your WGBS workflow](../get-started.md) and the **same direction as your production run** (for example `pbat` if your library retains CTOT/CTOB).

```bash
citlali calibrate meth -r refs/meth -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -d directional -o results/sample-calibrate
```

By default, the screen maps the **first 40,000 fragments** (pairs or single reads) once at the supplied trim lengths. It shows terminal profiles and counts CpG methylation once at the supplied ignore lengths. Unspecified lengths are zero. For single-end input, supply `-1` alone and use one length per option, including in a case file. For paired reads alternating in a single stream, use `--interleaved FILE` instead of `-1 R1 -2 R2`.

End lengths work as in [run](run.md#read-ends-and-fragment-intervals): 5′ lengths count from the first base of each read; 3′ lengths count back from its last base before any adapter. With `--end-3p fragment`, the 3′ lengths count from a known fragment end instead. This setting applies to the whole screen and is recorded in `calibrate-metadata.tsv` and `run_argv_json`.

Use `--pairs N` to change the depth. All conditions in a report use the same fragments. When multiple FASTQs are supplied per mate, calibration reads the files in the given order, moving to the next lane only if the prefix is not yet complete. If the prefix is not representative, for example because the input is coordinate-sorted, sample across the library and keep mates paired.

For fixed-end libraries such as RRBS or amplicons where fragments with matching endpoints should not be collapsed as PCR duplicates, pass `--no-dedup`. Fragments with identical genomic coordinates are then counted separately (while overlapping mates within a paired fragment still contribute at most one call per CpG). The grouping policy is recorded in `calibrate-metadata.tsv` (`molecule_grouping`), shown in `calibrate.html`, and forwarded as `--no-dedup` in the `run_argv_json` column of `calibrate.tsv`.

## Test trim lengths when needed

Trimming changes placement and requires mapping again. The end profiles only count comparable bases, so a flat profile does not rule out losing bases to clipping or poor placement. To test 0, 5 and 10 bp of R2 5′ trim on a smaller prefix, with ignore set to zero:

```bash
citlali calibrate meth -r refs/meth -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -d directional --ends r2-5p --trim-range 0:10:5 --pairs 4000 -o results/sample-trim
```

`--trim-range START:END:STEP` measures only lengths reached by the step. The tested end varies; other trim lengths and all ignore lengths stay at their supplied values. `--ends` applies only with `--trim-range` and selects which ends to vary, one at a time. It does not limit the terminal profiles. Compare trim settings within one report, not between different prefixes.

## Compare specific settings together

The profiles help identify candidate lengths. They do not show exactly which molecule-level calls will change, because the other mate can still support a call. Use a tab-separated case file (`--cases FILE`) to measure named ignore settings or combined trim and ignore settings on the same prefix. Cases with the same trim share a placement. If you already have a saved mapping for the library, `citlali export --ignore` or `--ignore-3p` can re-count without remapping.

Its header and an example joint condition are:

```text
name	trim	ignore	trim-3p	ignore-3p
joint	5,5	5,5	0,10	0,0
```

A single value means the same length in R1 and R2; a comma-separated pair means R1,R2. An empty setting field inherits that option from the command line. To test [one fragment end in both mates](run.md#one-fragment-end-in-both-mates), use a joint case together with `--end-3p fragment`. A joint case is run directly; separate single-end curves are never added together. Before mapping, the command prints the actual numbers of unique placements and quantifications. Use `-t`, `-m`, and `-T` to specify threads, memory and temporary storage.

## Reading the results

Open `calibrate.html` in the output directory (for the first command, `results/sample-calibrate/calibrate.html`). Its tables and figures distinguish read-level observations from **molecule-level** CpG calls. For the same trim, changing ignore leaves placement unchanged but can change molecular CpG counts. Rates with denominator zero are missing, not zero. All-input base composition and quality include unmapped pairs; a reference mismatch requires a mapped, comparable base. A read-through 3′ profile counts from the last template base inward rather than from the end of the sequenced adapter. A position in the R1 or R2 5′, ordinary 3′ or read-through 3′ plot is a position in **that** coordinate system.

`calibrate-cycles.tsv` reports CpG, CHG, and CHH M and U observations after trim and before additional ignore, separately at each mate and end position. For each context, the denominator (`cpg_called`, `chg_called`, or `chh_called`) follows its M and U columns and equals their sum. The methylation profiles include observations whose own quality can support a call (currently Phred 9 or above). The mismatch, clipping, raw-base and quality summaries keep their own denominators. These cycle totals are not the NoCall (`N`) outcomes in `calibrate-changes.tsv`. The clipping denominator (`clip_eligible`) counts retained template positions on placed reads; positions outside all selected alignment pieces count as clipped. Trimmed bases enter neither clipping count, while raw input base composition and quality still include them. These profiles describe observations, not final molecule counts; the per-setting molecular comparisons remain CpG-only.

**How much depth is enough?** Compare neighboring positions to the interior of the same mate, end and context. At 50% methylation, 25 independent observations give a sampling standard error of about 10 percentage points, 100 give 5, and 400 give 2.5. These are noise estimates, not cutoffs. Use that position's denominator; more CHH observations do not improve a sparse CpG profile. PCR copies and repeated sites can reduce the effective count.

`calibrate-diagnostic.svg` shows the terminal profiles. When a trim series has more than one length, `calibrate-comparison.svg` shows placement changes against zero where measured (otherwise against the previous tested trim), mapped fragment lengths, CpG counts, and methylated fraction at fixed ignore settings. `calibrate.tsv` lists exact settings, native argument vectors (replace the input/output path placeholders, including one FASTQ path per lane), and measured counts. The companion TSVs identify the FASTQ prefix and reference, profile numerators and denominators, and physical-length and boundary-support distributions. Known fragment lengths appear in numeric order, followed by separated and unresolved categories when present. `calibrate-sweep.tsv` lists measured trim-series settings when a range is requested. When comparisons were made, `calibrate-changes.tsv` lists changes from the supplied baseline for named cases and from zero and between consecutive measured trim settings, regardless of step size. A step starting at zero is listed once as a comparison to zero. Unmatched molecule groups and partial evidence are reported separately from call changes within a matched molecule and locus. No per-condition BAM or saved fragment file is published.

To confirm that two screens used the same reads, compare `prefix_id` in `calibrate-metadata.tsv`. It covers the decoded reads that were used, in order, and not file paths or compression.
