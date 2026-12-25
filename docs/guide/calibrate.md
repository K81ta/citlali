# Compare methylation end settings

> This guide describes the current source (`main`). The downloadable v0.4.0 release defaults to 1,024 fragments and sweeps both trim and ignore lengths from 0 to 15 bp. See the [v0.4.0 calibration guide](https://github.com/K81ta/citlali/blob/v0.4.0/docs/guide/calibrate.md) when using that release.

Use `citlali calibrate meth` before mapping a large library when choosing how much of each read end to exclude. It runs the same mapper and molecule-level CpG caller as `run meth` on the same prefix of the input FASTQ(s). It measures alternatives; it does not choose or apply a setting. Use the prepared reference and FASTQs from [your WGBS workflow](../get-started.md) and the **same direction as your production run** (for example `pbat` if your library retains CTOT/CTOB).

```bash
citlali calibrate meth -r refs/meth -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -d directional -o results/sample-calibrate
```

By default, the screen maps the **first 40,000 fragments** (pairs or single reads) once, using the supplied `--trim` and `--trim-3p` values (zero if omitted). It then tests ignore lengths from 0 to 15 bp, one end at a time, holding the other ends at their supplied settings. At all-zero settings this is one placement and 61 quantified conditions for paired reads. For single-end input, supply `-1` alone: only the two R1 ends are tested, giving 31 conditions. Use one length per option for single-end reads, including in a case file. For paired reads alternating in a single stream, use `--interleaved FILE` instead of `-1 R1 -2 R2`.

End lengths work as in [run](run.md#read-ends-and-fragment-intervals): 5′ lengths count from the first base of each read; 3′ lengths count back from its last base before any adapter. With `--end-3p fragment`, the 3′ lengths count from a known fragment end instead. This setting applies to the whole screen and is recorded in `calibrate-metadata.tsv` and `run_argv_json`.

Use `--pairs N` to change the depth. All conditions in a report use the same fragments. When multiple FASTQs are supplied per mate, calibration reads the files in the given order, moving to the next lane only if the prefix is not yet complete. If the prefix is not representative, for example because the input is coordinate-sorted, sample across the library and keep mates paired.

For fixed-end libraries such as RRBS or amplicons where fragments with matching endpoints should not be collapsed as PCR duplicates, pass `--no-dedup`. Fragments with identical genomic coordinates are then counted separately (while overlapping mates within a paired fragment still contribute at most one call per CpG). The grouping policy is recorded in `calibrate-metadata.tsv` (`molecule_grouping`), shown in `calibrate.html` and `calibrate-comparison.svg`, and forwarded as `--no-dedup` in the `run_argv_json` column of `calibrate.tsv`.

## Test trim lengths when needed

Trimming changes placement and requires mapping again. The end profiles only count comparable bases, so a flat profile does not rule out losing bases to clipping or poor placement. To test 0, 5 and 10 bp of R2 5′ trim on a smaller prefix, with ignore set to zero:

```bash
citlali calibrate meth -r refs/meth -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -d directional --ends r2-5p --trim-range 0:10:5 --ignore-range 0:0:1 --pairs 4000 -o results/sample-trim
```

With `--trim-range`, the trim lengths replace the supplied trim on the end being tested. To sweep trim lengths from 0 to 15 bp on the first 1,024 fragments, use `--pairs 1024 --trim-range 0:15:1`. Compare trim settings within one report, not by comparing total counts between different prefixes.

Ranges are inclusive `START:END:STEP`; values are measured only when reached by the step. A larger step omits intermediate measurements. To measure several ends together, supply an **additional** tab-separated case file via `--cases FILE`. Its header and an example joint condition are:

```text
name	trim	ignore	trim-3p	ignore-3p
joint	5,5	5,5	0,10	0,0
```

A single value means the same length in R1 and R2; a comma-separated pair means R1,R2. An empty setting field inherits that option from the command line. To test [one fragment end in both mates](run.md#one-fragment-end-in-both-mates), use a joint case together with `--end-3p fragment`. A joint case is run directly; separate single-end curves are never added together. Before mapping, the command prints the actual numbers of unique placements and quantifications. Use `-t`, `-m`, and `-T` to specify threads, memory and temporary storage.

## Reading the results

Open `calibrate.html` in the output directory (for the first command, `results/sample-calibrate/calibrate.html`). Its tables and figures distinguish read-level observations from **molecule-level** CpG calls. For the same trim, changing ignore leaves placement unchanged but can change molecular CpG counts. Rates with denominator zero are missing, not zero. All-input base composition and quality include unmapped pairs; a reference mismatch requires a mapped, comparable base. A read-through 3′ profile counts from the last template base inward rather than from the end of the sequenced adapter. A position in the R1 or R2 5′, ordinary 3′ or read-through 3′ plot is a position in **that** coordinate system.

`calibrate-cycles.tsv` reports raw CpG, CHG, and CHH M and U counts after trim and before additional ignore, separately at each mate and end position. For each context, the denominator (`cpg_n`, `chg_n`, or `chh_n`) follows its M and U columns and equals their sum. These profiles describe observations, not final molecule counts; the per-setting molecular comparisons remain CpG-only.

**How much depth is enough?** Compare neighboring positions to the interior of the same mate, end and context. At 50% methylation, 25 independent observations give a sampling standard error of about 10 percentage points, 100 give 5, and 400 give 2.5. These are noise estimates, not cutoffs. Use that position's denominator; more CHH observations do not improve a sparse CpG profile. PCR copies and repeated sites can reduce the effective count.

The two standalone vector figures, `calibrate-diagnostic.svg` and `calibrate-comparison.svg`, can be used in supplementary material. `calibrate.tsv` lists exact settings, native argument vectors (replace the input/output path placeholders, including one FASTQ path per lane), and measured counts. The companion TSVs identify the FASTQ prefix and reference, profile numerators and denominators, physical-length and boundary-support distributions, sweep membership, and changes from zero and between measured adjacent 1 bp settings. The zero of an end-specific curve fixes the other ends at their supplied values. Unmatched molecule groups and partial evidence are reported separately from call changes within a matched molecule and locus. No per-condition BAM or saved fragment file is published.

To confirm that two screens used the same reads, compare `prefix_id` in `calibrate-metadata.tsv`. It covers the decoded reads that were used, in order, and not file paths or compression.
