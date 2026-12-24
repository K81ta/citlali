# Compare methylation end settings

Use `citlali calibrate meth` before mapping a large library when choosing how much of each read end to exclude. It runs the same mapper and molecule-level CpG caller as `run meth` on the same prefix of the input FASTQ(s). It measures alternatives; it does not choose or apply a setting. Use the prepared reference and FASTQs from [your WGBS workflow](../get-started.md) and the **same direction as your production run** (for example `pbat` if your library retains CTOT/CTOB).

```bash
citlali calibrate meth -r refs/meth -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -d directional -o results/sample-calibrate
```

The default screen tests **R1 5′ and R2 5′** for paired-end reads, including `--interleaved FILE`. With single-end input (`-1` alone), it tests **R1 5′ and R1 3′**; use one length per option, including in case files. Ends are tested separately. On each end, it tries each trim length from 0 through 15 and measures each additional ignore length from 0 through 15 at each placement. Other ends retain their supplied settings. With all starting settings at zero, both default screens use 31 distinct placements and 511 distinct quantifications.

The settings work as in [run](run.md#read-ends-and-fragment-intervals): 5′ lengths count from the first base of a read, and 3′ lengths count back from its last base before any detected adapter, including when it stops inside the fragment. Once the fragment length is known, the other mate is excluded at the same positions.

For fixed-end libraries such as RRBS or amplicons where fragments with matching endpoints should not be collapsed as PCR duplicates, pass `--no-dedup`. Fragments with identical genomic coordinates are then counted separately (while overlapping mates within a paired fragment still contribute at most one call per CpG). The grouping policy is recorded in `calibrate-metadata.tsv` (`molecule_grouping`), shown in `calibrate.html` and `calibrate-comparison.svg`, and forwarded as `--no-dedup` in the `run_argv_json` column of `calibrate.tsv`. For conventional directional single-end MspI RRBS, use the [same preprocessing and duplicate policy as in the run](run.md#single-end-rrbs).

The original input is read through at most the first 1,024 fragments (single reads or pairs), in order. Increase `--pairs` for more observations, including at rare read-through ends, or reduce it for a shorter run. The per-position counts show exactly what each input prefix contributed. To sweep the two paired-end 3′ ends instead, use `--ends r1-3p,r2-3p`:

```bash
citlali calibrate meth -r refs/meth -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -d directional --ends r1-3p,r2-3p --trim-range 0:12:1 --ignore-range 0:15:1 --pairs 25000 -o results/sample-calibrate-3p
```

Ranges are inclusive `START:END:STEP`; values are measured only when reached by the step. A larger step omits intermediate measurements. To measure several ends together, supply an **additional** tab-separated case file via `--cases FILE`. Its header and an example joint condition are:

```text
name	trim	ignore	trim-3p	ignore-3p
joint	5,5	5,5	0,10	0,0
```

A single value means the same length in R1 and R2; a comma-separated pair means R1,R2. An empty setting field inherits that option from the command line. A joint case is run directly; separate single-end curves are never added together. Before mapping, the command prints the actual numbers of unique placements and quantifications. Use `-t`, `-m`, and `-T` to specify threads, memory and temporary storage.

## Reading the results

Open `calibrate.html` in the output directory (for the first command, `results/sample-calibrate/calibrate.html`). Its tables and figures distinguish read-level observations from **molecule-level** CpG calls. For the same trim, changing ignore leaves placement unchanged but can change molecular CpG counts. Rates with denominator zero are missing, not zero. All-input base composition and quality include unmapped pairs; a reference mismatch requires a mapped, comparable base. The ordinary and read-through 3′ profiles are produced even when no 3′ end is swept. The ordinary profile counts back from the end of the read when no technical 3′ tail is identified. The read-through profile counts back from the last template base, not the end of the sequenced adapter. The [run and export M-bias figure](../reference/methylation.md#m-bias) shows only reads that reach a known fragment end in its 3′ charts.

`calibrate-cycles.tsv` reports raw CpG, CHG, and CHH M and U counts after trim and before additional ignore, separately at each mate and end position. For each context, the denominator (`cpg_n`, `chg_n`, or `chh_n`) follows its M and U columns and equals their sum. These profiles describe observations, not final molecule counts; the per-setting molecular comparisons remain CpG-only.

The two standalone vector figures, `calibrate-diagnostic.svg` and `calibrate-comparison.svg`, can be used in supplementary material. `calibrate.tsv` lists exact settings, native argument vectors (replace the input/output path placeholders), and measured counts. The companion TSVs identify the FASTQ prefix and reference, profile numerators and denominators, physical-length and boundary-support distributions, sweep membership, and changes from zero and between measured adjacent 1 bp settings. The zero of an end-specific curve fixes the other ends at their supplied values. Unmatched molecule groups and partial evidence are reported separately from call changes within a matched molecule and locus. No per-condition BAM or saved fragment file is published.

To confirm that two screens used the same reads, compare `prefix_id` in `calibrate-metadata.tsv`. It covers the decoded reads that were used, in order, and not file paths or compression.
