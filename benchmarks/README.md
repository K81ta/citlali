# Benchmarks

## Fragment search on GRCh38

We compared the fragment mapper at `c11c6cc` with main at `9c026c3` and five other aligners. Both CITLALI builds report version 0.5.0. The mapper and the evaluation plan were fixed before scoring these simulated reads. The read generator was also used during development, with different random seeds.

### CpG recovery and errors

Each cell gives **correct / excess CpG observations**. A correct observation matches a chromosome, strand-specific cytosine and post-conversion state, up to the simulated count for that combination. Excess observations are those left after matching. They can reflect an incorrect placement, a state error or a difference in duplicate handling. A cytosine that escaped conversion counts as C in this test. The simulator records what the molecule carried after conversion.

| Method | WGBS | Short inserts | PBAT | Chimeras |
| --- | ---: | ---: | ---: | ---: |
| Expected observations | 249,304 | 77,171 | 223,762 | 253,816 |
| CITLALI `c11c6cc` (raw) | 238,496 / 139 | 66,737 / 13 | 212,451 / 132 | 226,167 / 3,416 |
| CITLALI main `9c026c3` (raw) | 236,387 / 183 | 62,414 / 2 | 209,603 / 134 | 163,004 / 214 |
| Bismark | 238,171 / 338 | 66,519 / 48 | 211,672 / 364 | 132,520 / 816 |
| Bismark local | 238,154 / 951 | 66,635 / 56 | 211,592 / 429 | 179,716 / 8,280 |
| minibwa with MethylDackel | 237,396 / 166 | 66,863 / 15 | 211,754 / 116 | 0 / 0 |
| minibwa with MethylDackel (raw) | 237,782 / 156 | 53,640 / 717 | 211,906 / 219 | 0 / 0 |
| bwa-meth with MethylDackel | 236,535 / 128 | 66,292 / 5 | 211,004 / 113 | 11,640 / 778 |
| Abismal with DNMTools | 237,922 / 1,068 | 64,100 / 582 | 210,921 / 695 | 195,637 / 9,109 |
| BISCUIT | 228,531 / 106 | 60,617 / 14 | 203,520 / 63 | 185,250 / 1,892 |
| CITLALI `c11c6cc` (common trim) | 238,097 / 141 | 66,728 / 23 | 212,207 / 136 | 225,948 / 3,333 |

The first three panels together contain 550,237 expected observations. CITLALI recovered 9,280 more than main. Of that gain, 8,644 came from autosomal RepeatMasker intervals, 140 from other autosomal sequence and 496 from the rest of the reference. Counting CpGs with at least one correct observation, merging both strands and counting each panel separately, gave 515,852 for CITLALI and 514,547 for Bismark. Requiring the originating molecule to match as well as the cytosine and state left all four CITLALI raw counts unchanged.

The recovery difference depends on preprocessing and extraction. Relative to Bismark with Trim Galore, the gain of 1,322 observations falls to 670 with common preprocessing. CITLALI then recovered 74 fewer observations in WGBS, 209 more on short inserts and 535 more in PBAT. With raw WGBS reads on both sides, Bismark recovered 238,546 and CITLALI 238,496. The shortest WGBS insert was longer than a read, so this panel had no adapter read-through.

As a separate control, we used the same trimmed reads, removed simulated copies by their known identities and extracted CpGs from the BAM records with one shared method and no MAPQ cutoff. That gave 517,035 correct and 295 excess observations for CITLALI, compared with 517,227 and 639 for Bismark. Taken together, these results support similar recovery. The small difference in either direction cannot be attributed to the mapper alone.

### Placement and confidence

We compared each aligned base with the known reference sequence, coordinate and strand of the original read cycle. Primary records take precedence over supplementary records. Each cycle counts once. After excluding the known primer, assigning adapter read-through to the genome counts as an error. A pair with no scored aligned bases counts as unmapped. MAPQ 255 means quality unavailable. All reported mappings contribute to this check, including ambiguous ones that the extraction step can exclude.

| Method | Correct CpG observations | Recovery | Excess observations | Correctly placed bases | Misplaced bases | Of those, MAPQ ≥ 40 | Unmapped pairs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| CITLALI `c11c6cc` (raw) | 517,684 | 94.08% | 284 | 70,728,637 | 7,900 | 824 | 17,013 |
| CITLALI main `9c026c3` (raw) | 508,404 | 92.40% | 319 | 71,405,357 | 2,700,026 | 1,624 | 65 |
| Bismark | 516,362 | 93.84% | 750 | 70,524,222 | 34,299 | 83 | 17,106 |
| Bismark local | 516,381 | 93.85% | 1,436 | 70,533,106 | 41,787 | 430 | 16,853 |
| minibwa with MethylDackel | 516,013 | 93.78% | 297 | 71,388,128 | 2,526,671 | 1,150 | 8 |
| minibwa with MethylDackel (raw) | 503,328 | 91.47% | 1,092 | 71,531,993 | 10,784,093 | 129,347 | 0 |
| bwa-meth with MethylDackel | 513,831 | 93.38% | 246 | 71,399,177 | 2,515,095 | 642 | 0 |
| Abismal with DNMTools | 512,943 | 93.22% | 2,345 | 69,807,672 | 118,036 | — | 24,822 |
| BISCUIT | 492,668 | 89.54% | 183 | 71,341,909 | 2,570,415 | 8,296 | 0 |
| CITLALI `c11c6cc` (common trim) | 517,032 | 93.97% | 300 | 70,525,233 | 8,793 | 854 | 17,025 |

This table pools WGBS, short inserts and PBAT. CITLALI placed more bases correctly than Bismark across these panels and fewer than main. The methods also differ in how often they place bases incorrectly. At the same number of aligned bases per panel, retaining the highest MAPQ values and averaging over ties at the cutoff, CITLALI would have 5,443 misplaced bases compared with 34,299 for Bismark.

Two limitations stand out. On short inserts CITLALI misplaced 3,128 bases across 40 pairs, compared with 1,032 across 11 pairs for Bismark. All 3,128 involved the wrong chromosome or orientation. Across the three panels, CITLALI misplaced 824 of 68,031,372 bases at MAPQ ≥ 40, compared with 83 of 66,501,891 for Bismark. These errors affected 13 and 18 pairs, respectively. Four pairs accounted for 808 of the misplaced bases in CITLALI. In Bismark the largest error in any one pair involved 11 bases. At MAPQ ≥ 20 the ordering changed, with 2,334 misplaced bases out of 69,362,990 for CITLALI and 18,247 out of 69,886,553 for Bismark. The mapper compares candidates that it actually found, so missing a competitor can lead to overconfidence.

Some methods report many ambiguous alignments at MAPQ 0. Excluding these leaves 43,673 misplaced bases for minibwa with trimming and 152,143 for main, compared with 7,756 for CITLALI and 33,141 for Bismark. The raw minibwa workflow assigned 8,216,646 read-through bases to genomic sequence in the short-insert panel. External trimming reduced this to 3,248.

Every fragment in the separate chimera test joins two genomic regions. CITLALI recovered more observations here than Bismark and misplaced 245,040 bases versus 77,765. Extraction rules have a large effect. The default MethylDackel pair filters gave no observations on the trimmed minibwa chimera result. With `--keepSingleton --keepDiscordant` the same BAM yielded 201,196 correct and 981 excess observations.

The faster search also has a cost relative to the earlier fragment mapper at `e88c1de`. On the three main panels it recovered 18 more correct observations and misplaced 1,720 fewer bases. On chimeras, correct observations fell from 227,177 to 226,167, excess observations rose from 1,902 to 3,416 and misplaced bases rose from 139,491 to 245,040. The results for ordinary PBAT should not be extrapolated to libraries rich in chimeras.

A separate GRCh38 simulation with frequent insertions and deletions used 80,000 pairs of 125-base reads. We counted a read as misplaced if its primary alignment was on a different reference sequence or began outside the interval from 30 bases before the source segment to five bases beyond its end. This coarser test can miss local errors. At MAPQ ≥ 40, CITLALI misplaced 118 of 139,518 reads and Bismark misplaced 4 of 85,948. Restricting both to 85,948 reads and averaging over ties at the cutoff gave about 30 errors for CITLALI versus 4 for Bismark. A development experiment with 50-base single-end reads also found more misplacements than Bismark at comparable recovery, even when retaining every available seed.

### Conversion and library direction

When the library direction was given, switching the state of one CpG in each of 72,000 pairs left positions and mapping qualities unchanged. When both conversions were allowed, placements changed for 20 pairs with CITLALI and 18 with Bismark on the same preprocessed data. The opposite conversion can distinguish bases that are equivalent under the actual conversion.

A separate non-directional Mason2 test used 50,000 pairs of 125-base reads. CITLALI recovered 113,714 CpG observations with 337 excess, compared with 114,013 and 381 for Bismark. The [placement scorer](placement_bench/score.py) found 1,131 clearly misplaced bases at MAPQ ≥ 20 for CITLALI and 281 for Bismark. This scorer separates ties and lower-cost alternative placements from clear errors.

### Inputs and settings

We used the full GRCh38 no-alt analysis set, including sex chromosomes and unplaced sequences. [The simulator](simulate.py) generated 100,000 pairs per panel with seed `783951263`, `READ_LENGTH = 150` and `METHYLATED_CPG = 0.35`. The fragment length ranges were 180–480 bases for WGBS, 35–120 for short inserts, 130–360 for PBAT and 70–210 for each of two joined pieces in the chimera panel. Other settings came from `CONDITIONS`.

Rows marked raw start with the original reads. CITLALI used automatic adapter detection and `--trim 6` for PBAT and chimeras, `--trim 0` otherwise. The common preprocessing used paired Trim Galore with `--no_poly_g --length 20`, adding `--clip_R1 6 --clip_R2 6` for PBAT and chimeras. CITLALI used `--adapter none --trim 0` on this input. The raw minibwa workflow masked the six primer bases at extraction time for PBAT and chimeras.

The comparison used Bismark 3.6.0 with Bowtie 2.5.5, [minibwa at `18bd00a`](https://github.com/lh3/minibwa/tree/18bd00aaa868529c9dc5357a59d767d17d5da44a) in methylation mode, bwa-meth 0.2.10 with BWA-MEM 0.7.19, Abismal 3.3.0 with DNMTools 1.5.1 and BISCUIT 1.11.0. The minibwa and bwa-meth pipelines used samtools fixmate, coordinate sorting and duplicate handling before MethylDackel 0.6.2. For PBAT and chimeras, Bismark processed unpaired remainders separately as single ends, and minibwa, bwa-meth and BISCUIT received R2 first. The historical examples below use different settings.

### Full human WGBS library

We processed all 57,642,732 read pairs in [HG002 WGBS SRR13051103](https://www.ebi.ac.uk/ena/browser/view/SRR13051103). In the raw workflow CITLALI trimmed three bases from the start of R1 and 20 from the start of R2, with automatic adapter detection. Common external trimming retained 57,601,741 pairs. We counted reference CpGs across all contigs, merging the two strands for each CpG.

| Workflow | CpGs covered | Observations at reference CpGs | CpGs covered at least five times |
| --- | ---: | ---: | ---: |
| CITLALI, raw | 25,957,028 | 86,255,750 | 5,433,520 |
| CITLALI, trimmed | 25,921,253 | 85,681,388 | 5,341,291 |
| Bismark, trimmed | 24,752,271 | 71,628,609 | 3,576,614 |
| Bismark local, trimmed | 25,971,841 | 85,330,041 | 5,177,140 |
| minibwa with MethylDackel, trimmed | 25,704,482 | 83,204,859 | 5,100,199 |

These are yields. To check agreement with an independent assay, we used [Oxford Nanopore data](real_validation/manifest.json) from a separate culture and required at least 20 Nanopore observations per autosomal CpG. At the 23,310,223 sites all five workflows covered, the mean absolute differences in methylation were 13.72, 13.73, 14.50, 13.89 and 13.68 percentage points in table order. The comparison gives every site equal weight.

Additional coverage was less concordant. Among sites missed by standard Bismark, raw CITLALI and trimmed minibwa had equal depth at 812,710 sites. Their mean absolute differences from Nanopore were 17.48 and 17.30 points. At the 208,643 sites covered by raw CITLALI and missed by both of those other workflows, the mean absolute difference was 29.68 points and methylation was 10.52 points lower on average. Most had a single observation. The assays and the genomic regions selected by each pipeline differ, so this comparison cannot establish the correctness of individual placements.

We separately checked memory use on a larger Linux workstation with a 13 GiB cgroup limit including file cache and with swap disabled. This leaves about 2 GB for other uses on a 16 GB machine. Reference preparation, the complete raw run using the static Linux build and the complete pretrimmed run using the GNU build each finished with cold inputs. Cache usage reached the limit. The raw run reached 6.65 GB peak RSS and used about 17.02 GB of temporary space at the largest sampled point. Final outputs including the fragment archive, BAM, index, both coverage tables and reports occupied 17.61 GB. Re-exporting the archive of the pretrimmed run reproduced both compressed coverage tables byte for byte.

### End-to-end throughput

We timed the complete workflow from paired raw FASTQ.gz files to a coordinate-sorted BAM with duplicate handling, a BAM index and CpG counts. CITLALI also wrote its fragment archive and reports in that time. We measured wall time for the workflow including external preprocessing when used. We prepared each reference in advance and checked results after timing. Jobs ran one at a time on a Ryzen 9 9950X with enough RAM for each pipeline. The separate memory check above used a lower limit.

We drew one million pairs without replacement from each of the WGBS library above and [HG002 EM-seq SRR13051142](https://www.ebi.ac.uk/ena/browser/view/SRR13051142), using seeds 7216599 and 518729666. Each workflow ran three times in rotating order on the same eight physical cores, one hardware thread per core. We report the counts from the run with median elapsed time. The observations include all reported M and U counts. The last column counts distinct reference CpGs after combining strands. In WGBS we excluded 1,379 observations outside reference CpGs for Bismark and 2,546 for Bismark local from that column only.

CITLALI used the WGBS settings above. For EM-seq we removed the first three bases of R2, based on another library. Direct minibwa aligned the raw reads. MethylDackel excluded the corresponding initial cycles using `--nOT 4,0,0,20 --nOB 0,3,21,0` for WGBS and `--nOT 0,0,0,3 --nOB 0,0,4,0` for EM-seq. Masking the original cycles in mapped primary reads independently reproduced the count tables. The other external workflows used paired Trim Galore with the same initial cuts, `--no_poly_g --length 20` and, for EM-seq, `--trim-n`. After trimming, 999,285 WGBS and 998,893 EM-seq pairs reached the aligners.

#### WGBS subset

| Workflow | Median wall seconds (range) | Observations reported | Reference CpGs covered |
| --- | ---: | ---: | ---: |
| main (GNU) | 14.73 (14.56–14.89) | 1,527,366 | 1,447,740 |
| minibwa with trimming | 28.97 (27.84–29.03) | 1,620,578 | 1,527,296 |
| CITLALI `0e5185c` | 29.63 (29.44–30.21) | 1,687,598 | 1,578,370 |
| CITLALI (static Linux) | 33.84 (33.76–33.89) | 1,676,789 | 1,570,944 |
| CITLALI (GNU) | 33.85 (33.63–33.91) | 1,676,789 | 1,570,944 |
| minibwa direct | 37.57 (32.52–41.49) | 1,630,303 | 1,535,230 |
| CITLALI `e88c1de` | 86.57 (86.38–86.89) | 1,669,623 | 1,565,318 |
| Abismal | 113.23 (110.80–113.28) | 1,654,091 | 1,544,018 |
| Bismark | 117.89 (117.65–118.07) | 1,385,442 | 1,312,928 |
| bwa-meth | 170.01 (169.81–170.11) | 1,633,930 | 1,538,453 |
| BISCUIT | 186.09 (185.76–187.15) | 1,455,684 | 1,393,642 |
| Bismark local | 199.36 (199.07–199.54) | 1,654,514 | 1,543,804 |

#### EM-seq subset

| Workflow | Median wall seconds (range) | Observations reported | Reference CpGs covered |
| --- | ---: | ---: | ---: |
| main (GNU) | 15.73 (15.72–15.93) | 2,050,120 | 1,921,793 |
| CITLALI `0e5185c` | 32.52 (32.12–32.65) | 2,270,613 | 2,083,534 |
| CITLALI (static Linux) | 35.56 (35.15–35.83) | 2,253,642 | 2,073,541 |
| minibwa direct | 35.84 (35.75–36.26) | 2,160,781 | 2,011,366 |
| CITLALI (GNU) | 36.03 (35.74–36.14) | 2,253,642 | 2,073,541 |
| minibwa with trimming | 36.12 (35.81–39.72) | 2,155,589 | 2,006,945 |
| CITLALI `e88c1de` | 89.57 (89.49–89.62) | 2,243,843 | 2,067,105 |

On WGBS, static CITLALI took 16.8% longer than the faster minibwa pipeline, which included external trimming. It reported 56,211 more observations across 43,648 more CpGs in total. On EM-seq, direct minibwa had the lower median among the two minibwa workflows. The timing ranges for static CITLALI and direct minibwa overlapped. CITLALI reported 92,861 more observations across 62,175 more CpGs in total. The GNU build used about 2.3 times the wall time of main on both samples. Compared with the earlier fragment search at `e88c1de`, it used about 60% less wall time.

The intermediate version `0e5185c` stopped after finding two independent seeds in each view. It ran faster than `c11c6cc` and reported more observations on both real samples. However, in the first three simulated panels, it misplaced 12,932 bases, including 1,724 at MAPQ ≥ 40. Looking for three non-overlapping seeds protects one of them from two substitutions when three are available. With this change and the path construction optimizations, `c11c6cc` misplaced 7,900 bases, including 824 at MAPQ ≥ 40.

#### Sustained throughput on the full WGBS library

We also timed each workflow once on all 57,642,732 raw pairs using 16 logical CPUs on separate physical cores. All runs used the same storage device for temporary and final output. We imposed no memory limit in this timing comparison. The counts include both CpG strands, collapsed to one location for the final column.

We compared the two unrestricted CITLALI runs with the 13 GiB run. All three produced byte-identical fragment archives and strand-specific CpG tables. We also checked every BAM alignment record, index counts and indexed retrieval on chromosomes 1, X, Y and M. Those comparisons agreed across the three runs. The BAM program headers record different command lines.

| Workflow | Wall seconds | Observations reported | Reference CpGs covered |
| --- | ---: | ---: | ---: |
| main (GNU) | 613.37 | 78,646,273 | 25,200,615 |
| minibwa with trimming | 925.16 | 83,204,859 | 25,704,482 |
| minibwa direct | 1088.43 | 83,704,731 | 25,751,018 |
| CITLALI (static Linux) | 1295.68 | 86,255,750 | 25,957,028 |
| CITLALI (GNU) | 1401.71 | 86,255,750 | 25,957,028 |

Trimming took 23.49 seconds and left 57,601,741 pairs for minibwa. The indexed BAM with duplicate flags was ready at 912.14 seconds, followed by CpG counts at 925.16 seconds. Static CITLALI at `c11c6cc` took 40.0% longer than that workflow and 19.0% longer than direct minibwa. It reported 3,050,891 more observations across 252,546 more reference CpGs than the trimmed workflow. Compared with main, the GNU build took 2.29 times as long and reported 7,609,477 more observations across 756,413 more CpGs.

On autosomes, CITLALI and minibwa with trimming both covered 24,529,832 CpGs. CITLALI alone covered 317,570 and trimmed minibwa alone covered 91,681. For the 4,357,337 autosomal CpGs with at least five observations from each of CITLALI, main and both minibwa workflows and at least 20 from ONT, mean absolute differences from ONT were 10.55 percentage points for CITLALI, 10.60 for main and 10.55 for each minibwa workflow. Counts on the real sample measure coverage. Only the simulations identify the true origin of each observation.

## CITLALI v0.4

[PR #370](https://github.com/K81ta/citlali/pull/370) compared `ac130e1` with main at `7284537` and the PR baseline at `006386c`. The chr22 simulations pooled equal numbers of WGBS, short-insert, PBAT and chimeric pairs. CpG totals include all mapping qualities. Throughput divides correct calls by summed CPU time.

| Build | Correct CpGs | Wrong CpGs | CPU seconds | Correct CpGs per CPU second |
| --- | ---: | ---: | ---: | ---: |
| Main | 85,209 | 92 | 4.0568 | 21,004.1 |
| PR baseline | 85,294 | 85 | 6.4247 | 13,276.0 |
| v0.4 candidate | 82,157 | 112 | 3.0537 | 26,903.8 |

Relative to main, throughput rose 28.1%. The candidate recovered 3,052 fewer correct CpGs, with 3,020 of that loss on chimeras. PBAT accounted for 19 of the 20 additional wrong calls. On the separate ordinary DNA panel at MAPQ ≥20, correctly placed bases increased from 1,941,355 to 1,952,862 and misplaced bases fell from 1,141 to 335.

On four real libraries of 100,000 pairs each, the candidate used less CPU time than both controls at four and sixteen threads. Within each build, BAM records and decompressed coverage agreed across thread counts. Methylation call yield fell relative to main for EpiQC WGBS and non-directional mouse PBAT. These libraries lack placement truth. See [whole-genome resource measurements](../docs/install.md#size-a-workstation-or-cluster-job).

## Historical comparison with other tools

The [v0.3.0 comparison](https://github.com/K81ta/citlali/blob/v0.3.0/docs/reference/benchmarks.md) used 40,000 simulated hg38 chr22 pairs of 2 × 100 bp. Of 93,202 expected CpG calls, CITLALI 0.3.0 recovered 84,567 with 234 excess calls, Bismark 3.6.0 recovered 77,052 with 214 excess and BISCUIT 1.11.0 recovered 75,569 with 298 excess. The largest difference was on chimeras. The scorer excluded secondary alignments, including BISCUIT split evidence. The [supplementary clipping check](https://github.com/K81ta/citlali/blob/7284537e279f7065d3820f21ba6cf8e8353af50d/docs/reference/benchmarks.md#does-supplementary-clipping-affect-the-biscuit-result) records the rerun and input hashes. These results predate v0.4. The comparison did not measure speed.

## Run a fresh comparison

From the repository root with [Pixi](https://pixi.sh) installed, run the following commands. For historical comparisons, pin the simulator, scoring code and binaries together.

```sh
curl -LO https://hgdownload.soe.ucsc.edu/goldenpath/hg38/chromosomes/chr22.fa.gz
cargo build --release --locked --bin citlali
pixi run --manifest-path benchmarks/pixi.toml python benchmarks/compare.py chr22.fa.gz results/benchmark --pairs 10000 --seed 1 --threads 16
```

`simulate.py` creates reads with known origins and CpG states. `compare.py` scores the selected tools and writes `summary.md`, `summary.tsv` and `commands.log`. Use `--conditions` and `--tools` to select a subset. [`tests/integration/accuracy.rs`](../tests/integration/accuracy.rs) uses the simulator on a smaller panel, and the [tutorial](../example/README.md) uses its end-repair simulation.

## Placement benchmark

The independent `placement_bench/` suite requires Python 3.11 or newer. Use `generate.py` to simulate known origins, `oracle.py` to compare placement alternatives and `score.py` to score bases, fragments and molecular CpGs. The scorer also accepts Bismark and BISCUIT outputs from `compare.py`. The `diagnostics` feature builds `citlali-bench-diag`, which traces the production pipeline.

```bash
cd benchmarks/placement_bench
OUT=../../results/small  # ignored by git
cargo build --release --locked --features diagnostics
python3 generate.py --make-small-ref $OUT
../../target/release/citlali prepare $OUT/small.fa -o $OUT/index
python3 run_baseline.py $OUT/small.fa $OUT/index $OUT/small.regions.json $OUT/baseline --exhaustive
python3 -m unittest discover -s .
```

For a real genome, replace `--make-small-ref` with `--mine-regions genome.fa regions.json` and omit `--exhaustive`. Develop on `dev` (odd autosomes). Reserve `eval` (even autosomes with different simulation settings) for evaluation.

Each sample uses one library preparation kit. The kit determines the read-through sequences, which can differ between R1 and R2. Both `generate.py` and `run_baseline.py` accept `--adapter truseq` (the default), `nextera`, `mgi` or `elevate`. To compare kits on the same molecules, keep the split, panel, seed and pair count fixed and use a separate output directory for each kit.

```bash
for kit in truseq nextera mgi elevate; do
    python3 run_baseline.py "$OUT/small.fa" "$OUT/index" "$OUT/small.regions.json" "$OUT/$kit" \
        --panels short_readthrough --adapter "$kit"
done
```

`run_baseline.py` writes `breakdown.md`, `breakdown.json` and `manifest.json`. Rescoring with `--rescore` verifies the original FASTQ, truth and diagnostic fingerprints and run settings, retaining separate mapper and scorer identities. Pass the same `--adapter` when rescoring. Older manifests without fingerprints or a recorded kit require remapping because earlier panels could mix kits within a sample. Rescoring needs neither fragment archives nor production comparison files.

### Interpreting placement scores

- `complete_correct` requires every genomic base across both mates to be right. `all_units_touched_right` allows clipping. Each mate's part of each true segment is assessed independently.
- `equal_cost_alt` and `lower_cost_alt` compare a misplaced path's edit count with truth after conversion. Only the small-reference oracle checks all ungapped alternatives within `MAX_EDITS`, reporting `unique`, `tied` or `better_alt`.
- `paralog_mu` compares methylated and unmethylated molecules across near-identical copies differing at a CpG versus TpG or CpA, with exact repeats as controls. Real-genome pairs are mined from existing sequence.
- `--panels false_overlap_short` tests disjoint DNA reads whose repeated outer ends suggest a false overlap. It requires eligible direct repeats.
- Use `--enlarge-budget` and `--inject-truth` only to diagnose losses. Inspect natural support without injected truth. In `stage_trace.jsonl.gz`, use `report.search_limited` and `mapping.primary_words` to inspect search limits. The best competing score in `report.mapq_evidence` comes from a different placement the mapper actually evaluated. A missing competitor means none was recorded within the search budget.
- `mapping.primary_words.occurrences` sums the lengths of the posting lists. `nominated` counts distinct seed and position pairs admitted before merging projections. `probes` counts coordinate reads, including unsuccessful checks and rereads. Skipping a range in an ordered list can save many probes.
- Each component of a placement witness describes a continuous aligned run and the corresponding original read offsets. All ranges are zero-based and half-open. A null mate interval means that mate contributes no bases to this run. Unsequenced spans, insertions and deletions never stand in for measured bases. Rescore older traces with the matching version of the scorer.

### External simulators

`external_sim.py` runs an independent simulator and writes the reads and `truth.tsv.gz` that `score.py` reads. Read names become `ext_<n>` in random order, so they carry no truth. Its docstring lists the coordinate, strand and CIGAR conventions.

| `--simulator` | `--mode` | Source |
| --- | --- | --- |
| `sherman` | `directional`, `non-directional` | [Script](https://github.com/FelixKrueger/Sherman) at commit `c6f1c9b`, checked by SHA-256. It has no conda package. A copy that also logs the truth of each pair runs, and writes the same reads as the original for the same seed. |
| `art` | `dna` | `pixi.toml` |
| `mason` | `directional`, `non-directional`, `dna` | `pixi.toml` |

```bash
cd benchmarks
OUT=../results/external  # ignored by git
SHERMAN=c6f1c9b33d49b69d74047c07b3a7d8387b36ea2a
mkdir -p $OUT
curl -fLo $OUT/Sherman https://raw.githubusercontent.com/FelixKrueger/Sherman/$SHERMAN/Sherman
pixi run python placement_bench/external_sim.py ../results/small/small.fa $OUT/reads --simulator sherman --sherman $OUT/Sherman
../target/release/citlali-bench-diag --mode directional -r ../results/small/index -1 $OUT/reads/R1.fastq.gz -2 $OUT/reads/R2.fastq.gz -o $OUT/run
python3 placement_bench/score.py ../results/small/small.fa $OUT/reads $OUT/run --exhaustive
```

These reads have sequencing errors but no variants, adapters or PCR copies. Sherman pairs never overlap, because it converts each mate on its own.
