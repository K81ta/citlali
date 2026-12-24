# Compare methylation end settings

Use `citlali calibrate meth` before mapping a large library when choosing how much of each read end to exclude. It runs the same mapper and molecule-level CpG caller as `run meth` on the same prefix of the input FASTQ(s). It measures alternatives; it does not choose or apply a setting. Use the prepared reference and FASTQs from [your WGBS workflow](../get-started.md) and the **same direction as your production run** (for example `pbat` if your library retains CTOT/CTOB).

```bash
citlali calibrate meth -r refs/meth -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -d directional -o results/sample-calibrate
```

The default screen tests the R1 and R2 5′ and 3′ ends **separately** at 1 bp resolution. On a given end it tries each `trim` from 0 through 15; for each placement it measures each additional `ignore` from 0 through 15. The other three ends retain their supplied settings. At an all-zero starting setting this costs 61 distinct placements and 1,021 distinct quantifications, not 1,021 remappings. The settings work as in [run](run.md#read-ends-and-fragment-intervals): 5′ lengths count from the first base of a read, and 3′ lengths count back from its last base before any adapter. Each length applies to the named read only. With `--end-3p fragment`, 3′ lengths count from the known fragment end instead. One value applies to the whole screen, including the case file, and it is recorded in `calibrate-metadata.tsv` and in `run_argv_json`.

Use `--interleaved FILE` instead of `-1 R1 -2 R2` for paired reads alternating in one stream. For single-end input, supply `-1` alone. Only R1 5′ and R1 3′ are swept (31 placements and 511 quantifications with the defaults). Use one length per option, including in a case file. An adapter-supported far end is profiled separately from the ordinary read end.

For fixed-end libraries such as RRBS or amplicons where fragments with matching endpoints should not be collapsed as PCR duplicates, pass `--no-dedup`. Fragments with identical genomic coordinates are then counted separately (while overlapping mates within a paired fragment still contribute at most one call per CpG). The grouping policy is recorded in `calibrate-metadata.tsv` (`molecule_grouping`), shown in `calibrate.html` and `calibrate-comparison.svg`, and forwarded as `--no-dedup` in the `run_argv_json` column of `calibrate.tsv`.

## See individual end positions before testing trim lengths

The default tests many trim settings on the **first 1,024 fragments** (pairs or single reads). To see a small bias at one base, spend the mapping time on more fragments instead: map once without trimming and sweep only `ignore`. For example:

```bash
citlali calibrate meth -r refs/meth -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -d directional --pairs 40000 --trim-range 0:0:1 -o results/sample-profile
```

With no other end settings this gives one placement and 61 quantified settings for paired reads (31 for single-end). It can show a bias in the raw observations and how many molecule-level CpG calls ignoring those bases would cost. Unmapped bases cannot contribute to these methylation profiles: if an end maps poorly, test a trim even when the untrimmed profile looks flat. For example, to ask whether trimming R2 5′ helps placement, compare 0, 5 and 10 bases on a smaller sample, with ignore fixed at zero:

```bash
citlali calibrate meth -r refs/meth -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -d directional --ends r2-5p --trim-range 0:10:5 --ignore-range 0:0:1 --pairs 4000 -o results/sample-trim
```

Conditions **within** each report use the same fragments. Compare trim lengths within the focused screen, not by subtracting totals from runs of different depths. The input is read in order, not randomly sampled. If it is coordinate-sorted or its first records all come from one lane, a longer prefix can still misrepresent the library. Use a representative subset drawn across the original input, keeping mates paired.

Ranges are inclusive `START:END:STEP`; values are measured only when reached by the step. A larger step omits intermediate measurements. To measure several ends together, supply an **additional** tab-separated case file via `--cases FILE`. Its header and an example joint condition are:

```text
name	trim	ignore	trim-3p	ignore-3p
joint	5,5	5,5	0,10	0,0
```

A single value means the same length in R1 and R2; a comma-separated pair means R1,R2. An empty setting field inherits that option from the command line. To test [one fragment end in both mates](run.md#one-fragment-end-in-both-mates), use a joint case together with `--end-3p fragment`. A joint case is run directly; separate single-end curves are never added together. Before mapping, the command prints the actual numbers of unique placements and quantifications. Use `-t`, `-m`, and `-T` to specify threads, memory and temporary storage.

## Reading the results

Open `calibrate.html` in the output directory (for the first command, `results/sample-calibrate/calibrate.html`). Its tables and figures distinguish read-level observations from **molecule-level** CpG calls. For the same trim, changing ignore leaves placement unchanged but can change molecular CpG counts. Rates with denominator zero are missing, not zero. All-input base composition and quality include unmapped pairs; a reference mismatch requires a mapped, comparable base. A read-through 3′ profile counts from the last template base inward rather than from the end of the sequenced adapter. A position in the R1 or R2 5′, ordinary 3′ or read-through 3′ plot is a position in **that** coordinate system.

`calibrate-cycles.tsv` reports raw CpG, CHG, and CHH M and U counts after trim and before additional ignore, separately at each mate and end position. For each context, the denominator (`cpg_n`, `chg_n`, or `chh_n`) follows its M and U columns and equals their sum. These profiles describe observations, not final molecule counts; the per-setting molecular comparisons remain CpG-only.

**How much depth is enough?** Read the count at the exact mate, end, position and context you want to interpret. As a scale for sampling noise, at 50% methylation, 25 independent observations give a standard error of about 10 percentage points; 100 give 5 points and 400 give 2.5. These are single-position standard errors, not cutoffs or confidence intervals. PCR copies and repeated observations of the same locus can make the effective count smaller. Compare several neighboring positions to the interior of the same profile. A single jump with few calls, or a flat line with very few methylated CHH calls, is not evidence for a trim length. Increase the sample if the difference of interest is smaller than this noise. High CHH depth does not make a sparse CpG or read-through profile more precise.

The two standalone vector figures, `calibrate-diagnostic.svg` and `calibrate-comparison.svg`, can be used in supplementary material. `calibrate.tsv` lists exact settings, native argument vectors (replace the input/output path placeholders), and measured counts. The companion TSVs identify the FASTQ prefix and reference, profile numerators and denominators, physical-length and boundary-support distributions, sweep membership, and changes from zero and between measured adjacent 1 bp settings. The zero of an end-specific curve fixes the other ends at their supplied values. Unmatched molecule groups and partial evidence are reported separately from call changes within a matched molecule and locus. No per-condition BAM or saved fragment file is published.

To confirm that two screens used the same reads, compare `prefix_id` in `calibrate-metadata.tsv`. It covers the decoded reads that were used, in order, and not file paths or compression.
