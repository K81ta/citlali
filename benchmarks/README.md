# Benchmarks

## CITLALI 0.6.0 on GRCh38

We compared CITLALI with main at `9c026c3` and five other aligners. We fixed the candidate (`5fbb41d`) and scoring rules before scoring four new panels. We had already used the [simulator](simulate.py) with different random seeds in development. After refactoring, we ran both the static Linux and GNU builds of 0.6.0 on the same panels with raw and preprocessed input. The BAM records, fragment data and both CpG tables matched the candidate in every run. This verifies the results on these inputs. The repeat runs share the original simulations.

### CpG recovery and errors

Each cell gives **correct / excess CpG observations**. We matched counts by chromosome, strand-specific cytosine and post-conversion state, up to the expected count for each combination. M means a retained C, including a failed conversion, and U means a converted C. In the truth set, overlapping mates and PCR copies contribute once per original molecule at each cytosine. Excess calls can arise from placement, state assignment or duplicate handling.

| Method | WGBS | Short inserts | PBAT | Chimeras |
| --- | ---: | ---: | ---: | ---: |
| Expected observations | 249,171 | 76,958 | 225,019 | 253,703 |
| CITLALI 0.6.0 (raw) | 238,350 / 224 | 66,217 / 8 | 213,733 / 102 | 226,796 / 3,331 |
| CITLALI main `9c026c3` (raw) | 236,434 / 197 | 62,133 / 0 | 210,857 / 116 | 163,193 / 186 |
| Bismark | 238,012 / 371 | 65,974 / 57 | 213,072 / 431 | 133,259 / 799 |
| Bismark local | 237,963 / 1,067 | 66,096 / 62 | 213,038 / 467 | 180,021 / 8,187 |
| minibwa with MethylDackel | 237,327 / 209 | 66,349 / 17 | 213,111 / 100 | 0 / 0 |
| minibwa with MethylDackel (raw) | 237,738 / 210 | 53,372 / 707 | 213,347 / 217 | 0 / 0 |
| bwa-meth with MethylDackel | 236,459 / 162 | 65,841 / 3 | 212,334 / 93 | 11,944 / 873 |
| Abismal with DNMTools | 237,637 / 1,145 | 63,468 / 766 | 212,269 / 626 | 196,151 / 9,031 |
| BISCUIT | 228,190 / 123 | 60,075 / 11 | 204,988 / 59 | 186,306 / 1,903 |
| CITLALI 0.6.0 (common trim) | 237,994 / 221 | 66,209 / 10 | 213,483 / 105 | 226,594 / 3,284 |

We pooled WGBS, short inserts and PBAT, keeping the all-chimera test separate. CITLALI on raw reads recovered 182,969 of 194,539 M observations and 335,331 of 356,609 U observations. Compared with main, it gained 8,962 correct observations and lost 86. Of the net gain of 8,876, autosomal RepeatMasker intervals accounted for 8,262, other autosomal sequence for 86 and the rest of the reference for 528.

Merging both strands and counting each CpG with a correct observation once per panel gave 516,444 sites for CITLALI, 507,593 for main and 515,205 for Bismark out of 549,134 expected sites. Requiring the original molecule to match left the pooled CITLALI count unchanged. Of its 334 excess observations, 253 had the wrong state and 81 were at unexpected positions. In the chimera test, matching by molecule reduced the correct count to 226,791.

### Effects of trimming and extraction

CITLALI on raw input recovered 1,242 more correct observations than Bismark after Trim Galore. Giving both the same trimmed reads reduced the difference to 628. CITLALI recovered 18 fewer in WGBS, 235 more on short inserts and 411 more in PBAT.

We then used the same trimmed input and a shared BAM extractor with no MAPQ cutoff. We kept one known original per simulated molecule, required a base quality of at least 10 and used the higher-quality base where mates overlapped, dropping conflicting ties. CITLALI yielded 517,689 correct and 337 excess observations, Bismark 517,867 and 744, and minibwa 525,926 and 25,015. At MAPQ ≥ 20 the corresponding counts were 505,676 and 272, 511,536 and 476, and 513,641 and 273. Under shared extraction, CITLALI recovered 178 fewer observations than Bismark without filtering and 5,860 fewer at MAPQ ≥ 20. At that threshold it recovered 7,965 fewer than minibwa with nearly the same number of excess observations.

### Placement and confidence

We scored the reference sequence, coordinate and strand of each original read cycle once, taking primary alignments before supplementary ones. We excluded known primers and counted adapter read-through aligned to the genome as misplaced. A pair with no scored aligned bases counts as unmapped. Placement includes ambiguous mappings that downstream filters may discard. MAPQ 255 means unavailable.

| Method | Correct CpG observations | Recovery | Excess observations | Correctly placed bases | Misplaced bases | Of those, MAPQ ≥ 40 | Unmapped pairs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| CITLALI 0.6.0 (raw) | 518,300 | 94.04% | 334 | 70,671,207 | 9,940 | 202 | 17,228 |
| CITLALI main `9c026c3` (raw) | 509,424 | 92.43% | 313 | 71,366,047 | 2,722,089 | 621 | 86 |
| Bismark | 517,058 | 93.81% | 859 | 70,474,076 | 41,761 | 66 | 17,231 |
| Bismark local | 517,097 | 93.82% | 1,596 | 70,477,741 | 50,428 | 390 | 17,017 |
| minibwa with MethylDackel | 516,787 | 93.77% | 326 | 71,368,713 | 2,530,767 | 871 | 3 |
| minibwa with MethylDackel (raw) | 504,457 | 91.53% | 1,134 | 71,490,984 | 10,841,546 | 130,743 | 0 |
| bwa-meth with MethylDackel | 514,634 | 93.37% | 258 | 71,372,453 | 2,526,573 | 561 | 0 |
| Abismal with DNMTools | 513,374 | 93.15% | 2,537 | 69,743,858 | 121,853 | — | 24,986 |
| BISCUIT | 493,253 | 89.50% | 193 | 71,310,932 | 2,586,056 | 9,282 | 0 |
| CITLALI 0.6.0 (common trim) | 517,686 | 93.93% | 336 | 70,470,001 | 10,509 | 391 | 17,237 |

Across the three pooled panels, CITLALI left more pairs unmapped than main and placed fewer bases correctly. Excluding MAPQ 0 left 9,642 misplaced bases for CITLALI, 153,502 for main and 41,868 for trimmed minibwa. Matching Bismark's aligned base count within each panel by taking the highest MAPQ values and averaging over ties gave an estimated 5,545 misplaced bases for CITLALI versus 41,761 for Bismark.

The difference varied by library. CITLALI and Bismark misplaced 6,185 and 17,953 bases in WGBS and 1,481 and 22,577 in PBAT. On short inserts CITLALI misplaced 2,274 bases across 33 pairs, all on the wrong chromosome or strand, compared with 1,231 across 11 pairs for Bismark. On this panel minibwa placed 8,248,380 read-through bases on the genome with raw input and 2,257 after trimming.

At MAPQ ≥ 40, CITLALI misplaced 202 of 67,947,957 aligned bases and Bismark 66 of 66,486,215. All came from PBAT. Read-through accounted for 58 of the CITLALI errors and all 66 Bismark errors. A missed competitor can make the reported MAPQ too high because CITLALI compares the placements it found.

At MAPQ ≥ 20 the comparison changes. Both main and bwa-meth placed more bases than CITLALI with fewer errors. On short inserts the error counts were 1,186 of 13,496,696 bases for CITLALI, 74 of 13,684,426 for main and 809 of 13,932,541 for Bismark.

| Method | Aligned bases at MAPQ ≥ 20 | Misplaced bases at MAPQ ≥ 20 |
| --- | ---: | ---: |
| CITLALI 0.6.0 | 69,329,108 | 2,473 |
| CITLALI main `9c026c3` | 69,826,112 | 1,447 |
| Bismark | 69,821,196 | 19,764 |
| minibwa with trimming | 70,054,752 | 3,436 |
| bwa-meth | 69,718,691 | 2,074 |

### Chimeric fragments

Every pair in this stress test came from two joined genomic segments. CITLALI left 726 pairs unmapped versus 27,580 for Bismark and recovered more CpG observations. It also misplaced 235,497 bases versus 78,848, including 120,862 versus 5,783 at MAPQ ≥ 40. The default MethylDackel pair filters yielded no CpG calls for minibwa. Adding `--keepSingleton --keepDiscordant` to extraction on the same trimmed minibwa BAM gave 201,837 correct and 989 excess observations.

### Accuracy during optimization

The earlier fragment mapper at `e88c1de` recovered 518,269 correct observations across the three ordinary panels, compared with 518,300 in `5fbb41d`. Misplaced bases increased from 8,008 to 9,940 across 68 and 77 affected pairs respectively, including 1,478 and 2,473 misplaced bases at MAPQ ≥ 20. The preceding build `c11c6cc` had 518,298 correct observations and 10,672 misplaced bases.

The trade-off was larger for chimeras. From `e88c1de` to `5fbb41d`, correct observations fell from 227,627 to 226,796 and excess observations rose from 1,825 to 3,331. Misplaced bases rose from 132,558 to 235,497, affecting 7,719 and 12,070 pairs respectively. The number of misplaced bases at MAPQ ≥ 40 rose from 64,407 to 120,862. This last count was identical in `c11c6cc`. Main had 36,476 misplaced bases among 19,548,506 reported at this threshold, compared with 24,877,297 bases reported by `5fbb41d`.

### Conversion and library direction

We changed the state of one CpG per pair in an earlier simulation of 36,000 directional and 36,000 PBAT pairs. Specifying the library direction preserved the positions and MAPQ of all 72,000 pairs in CITLALI 0.6.0 and Bismark with common preprocessing. CITLALI also preserved them with internal trimming.

Allowing both conversions changed positions for 20 pairs in CITLALI and 18 in Bismark with common preprocessing. A change in state moved 35 pairs across the MAPQ 20 threshold in CITLALI and 14 in Bismark. With internal trimming, CITLALI changed positions for 19 pairs, MAPQ for 122 pairs and the threshold decision for 35 pairs. Four pairs contributed the test observation only in the M version and two only in the U version.

A separate GRCh38 simulator used seeds prefixed with `qa-next-1835046297-`. We reran six conditions with 0.6.0 and verified all 1,120,001 BAM records and the CpG counts against `5fbb41d`. We scored each read by whether its primary alignment started on the source chromosome from 30 bases before the segment to five bases beyond its end. This test can miss local errors. On non-directional pairs of 100-base reads, CITLALI misplaced 256 reads and Bismark 314 out of 160,000. At MAPQ ≥ 40 CITLALI misplaced more reads in all four paired-end conditions. The last column limits each method to the smaller number of accepted reads, averaging over ties.

| Paired reads | CITLALI, wrong / accepted | Bismark, wrong / accepted | Estimated errors at equal counts, CITLALI / Bismark |
| --- | ---: | ---: | ---: |
| 150 bases per end | 26 / 283,834 | 2 / 254,012 | 10 / 2 |
| 100 bases per end, overlapping | 42 / 182,386 | 2 / 159,252 | 18 / 2 |
| 100 bases per end, non-directional | 19 / 148,047 | 6 / 132,108 | 9 / 6 |
| 125 bases per end, frequent indels | 91 / 139,614 | 6 / 86,404 | 29 / 6 |

We reran both tools on an earlier development set of 200,000 short single-end reads from simulated 50-base fragments. Reads ranged from 46 to 50 bases after simulated indels. By the same start-position rule, CITLALI 0.6.0 placed 166,415 reads correctly and 2,142 incorrectly. Bismark had 165,834 correct and 578 incorrect. Of the 2,142 errors in CITLALI, Bismark placed 927 correctly, left 838 unmapped and misplaced 377.

Taking CITLALI reads in descending MAPQ order and averaging over ties, we estimated 1,641 errors at the same number of reported reads as Bismark, or 1,750 at the same number of correct reads. Short single-end reads remain a weakness.

We also ran 0.6.0 on two earlier Mason2 panels of 50,000 pairs of 125-base reads each and compared it with saved Bismark results. Both used the same preprocessed reads. The [placement scorer](placement_bench/score.py) separates clearly misplaced bases from equivalent placements, ties and lower-cost alternatives.

| Library | Method | Correct CpG observations | Excess observations | Clearly misplaced bases / placed bases at MAPQ ≥ 20 |
| --- | --- | ---: | ---: | ---: |
| Directional | CITLALI | 112,577 | 267 | 647 / 11,844,613 |
| Directional | Bismark | 112,529 | 332 | 20 / 11,831,544 |
| Non-directional | CITLALI | 113,718 | 324 | 637 / 11,796,882 |
| Non-directional | Bismark | 114,013 | 381 | 281 / 11,802,072 |

### Inputs and settings

We used the full GRCh38 no-alt analysis set, including sex chromosomes and unplaced sequences. Each main simulation panel used 100,000 pairs of 150-base reads, seed `1835046297` combined with the panel name and `METHYLATED_CPG = 0.35`. Fragment lengths were 180–480 bases for WGBS, 35–120 for short inserts, 130–360 for PBAT and 70–210 for each joined segment in the chimera test. Only WGBS included simulated PCR copies, with 89,861 original molecules among 100,000 pairs. Other settings came from `CONDITIONS`.

Rows marked raw start with the original reads. CITLALI used automatic adapter detection and `--trim 6` for PBAT and chimeras, `--trim 0` otherwise. The common preprocessing used paired Trim Galore with `--no_poly_g --length 20`, adding `--clip_R1 6 --clip_R2 6` for PBAT and chimeras. CITLALI used `--adapter none --trim 0` on this input. The raw minibwa workflow masked the six primer bases at extraction time for PBAT and chimeras.

The comparison used Bismark 3.6.0 with Bowtie 2.5.5, [minibwa at `18bd00a`](https://github.com/lh3/minibwa/tree/18bd00aaa868529c9dc5357a59d767d17d5da44a) in methylation mode, bwa-meth 0.2.10 with BWA-MEM 0.7.19, Abismal 3.3.0 with DNMTools 1.5.1 and BISCUIT 1.11.0. The minibwa and bwa-meth pipelines used samtools fixmate, coordinate sorting and duplicate handling before MethylDackel 0.6.2. Bismark deduplicated and extracted CpGs separately for each alignment run. For PBAT and chimeras, Bismark realigned unmapped mates as single ends, and minibwa, bwa-meth and BISCUIT received R2 first. The historical examples below use different settings.

### Full human WGBS library

We processed all 57,642,732 pairs in [HG002 WGBS SRR13051103](https://www.ebi.ac.uk/ena/browser/view/SRR13051103). With raw FASTQ, CITLALI used automatic adapter detection and removed the first three bases of R1 and the first 20 of R2. External trimming retained 57,601,741 pairs for the trimmed workflows. We combined both strands of each reference CpG across all contigs. We excluded 72,068 observations outside reference CpGs from the standard Bismark totals and 130,494 from the local Bismark totals.

| Workflow | CpGs covered | Observations at reference CpGs | CpGs covered at least five times |
| --- | ---: | ---: | ---: |
| CITLALI 0.6.0, raw | 25,956,599 | 86,254,017 | 5,433,436 |
| CITLALI `5fbb41d`, trimmed | 25,920,658 | 85,679,425 | 5,341,271 |
| Bismark, trimmed | 24,752,271 | 71,628,609 | 3,576,614 |
| Bismark local, trimmed | 25,971,841 | 85,330,041 | 5,177,140 |
| minibwa with MethylDackel, trimmed | 25,704,482 | 83,204,859 | 5,100,199 |

We reran raw CITLALI and trimmed minibwa in the [full timing comparison](#sustained-throughput-on-the-full-wgbs-library). The remaining rows come from an earlier comparison. To check agreement with an independent assay, we used [Oxford Nanopore data](real_validation/manifest.json) from a separate culture and required at least 20 Nanopore observations per autosomal CpG. At the 23,310,286 sites covered by all five workflows, the mean absolute differences in methylation were 13.72, 13.73, 14.50, 13.89 and 13.68 percentage points in table order. Each site had equal weight.

Agreement varied by which sites were covered. Among sites missed by standard Bismark, raw CITLALI and trimmed minibwa had equal depth at 812,733 sites. Their mean absolute differences from Nanopore were 17.48 and 17.30 points. At the 208,357 sites covered by raw CITLALI and missed by both of those workflows, the mean absolute difference was 29.68 points and methylation was 10.53 points lower on average. Of these, 173,951 had only one observation. The assays and the regions selected by each pipeline differ. These data describe yield and agreement, and cannot establish the correctness of individual placements.

We tested the static Linux build of CITLALI 0.6.0 in a separate run on a larger workstation. A 13 GiB Linux cgroup limit, including the file cache, left about 2 GB for other uses on a 16 GB machine. We disabled swap for the job. Before each step we verified that its input files were absent from the page cache. Preparing both indexes took 17.37 seconds at 5.03 GB peak RSS using 10 threads. The raw run with 16 threads took 887.70 seconds at 6.70 GB peak RSS. The job reached the cgroup limit as the cache filled. Neither step triggered an out-of-memory event. The temporary directory occupied 17.00 GB at the largest sampled point. The final fragment archive, BAM, index, both coverage tables and reports occupied 17.61 GB.

### End-to-end throughput

We timed the complete workflow from paired raw FASTQ.gz files to a coordinate-sorted BAM with duplicate handling, a BAM index and CpG counts. CITLALI also wrote its fragment archive and reports in that time. We measured wall time for the workflow including external preprocessing when used. We prepared each reference in advance and checked results after timing. Jobs ran one at a time on a Ryzen 9 9950X with enough RAM for each pipeline. The separate memory check above used a lower limit.

We drew one million pairs without replacement from each of the WGBS library above and [HG002 EM-seq SRR13051142](https://www.ebi.ac.uk/ena/browser/view/SRR13051142), using seeds 7216599 and 518729666. The first 40,000 pairs of the WGBS subset were also used to profile development builds. These are repeated measurements on known libraries. Each workflow ran three times in rotating order on the same eight physical cores, one hardware thread per core. We report the counts from the run with median elapsed time. CPU time sums the work across threads, with a separate median across runs. The observations include all reported M and U counts. The last column counts distinct reference CpGs after combining strands. In WGBS we excluded 1,379 observations outside reference CpGs for Bismark and 2,546 for Bismark local from that column only.

CITLALI used the WGBS settings above. For EM-seq we removed the first three bases of R2, based on another library. Direct minibwa aligned the raw reads. MethylDackel excluded the corresponding initial cycles using `--nOT 4,0,0,20 --nOB 0,3,21,0` for WGBS and `--nOT 0,0,0,3 --nOB 0,0,4,0` for EM-seq. Masking the original cycles in mapped primary reads independently reproduced the count tables. The other external workflows used paired Trim Galore with the same initial cuts, `--no_poly_g --length 20` and, for EM-seq, `--trim-n`. After trimming, 999,285 WGBS and 998,893 EM-seq pairs reached the aligners.

#### WGBS subset

| Workflow | Median wall seconds (range) | Median CPU seconds | Observations reported | Reference CpGs covered |
|---|---:|---:|---:|---:|
| CITLALI 0.6.0 (static Linux) | 25.81 (25.67–26.48) | 189.34 | 1,676,811 | 1,570,945 |
| CITLALI 0.6.0 (GNU) | 25.00 (24.97–25.14) | 185.88 | 1,676,811 | 1,570,945 |
| minibwa with trimming | 31.05 (30.37–52.42) | 185.34 | 1,620,578 | 1,527,296 |
| minibwa direct | 34.89 (33.02–37.82) | 225.64 | 1,630,303 | 1,535,230 |
| CITLALI main `9c026c3` (GNU) | 14.67 (14.50–14.67) | 100.63 | 1,527,366 | 1,447,740 |
| CITLALI `5fbb41d` (static Linux) | 26.56 (26.35–28.95) | 194.70 | 1,676,811 | 1,570,945 |

The static build of 0.6.0 used 16.9% less wall time and 2.2% more CPU time than trimmed minibwa. It reported 56,233 more CpG observations and covered 43,649 more sites in total. The minibwa log reported the index loaded after 23.15, 3.76 and 3.40 seconds in its three trimmed runs. We retained the first run. The fastest trimmed minibwa run still took longer than the slowest static 0.6.0 run.

#### EM-seq subset

| Workflow | Median wall seconds (range) | Median CPU seconds | Observations reported | Reference CpGs covered |
|---|---:|---:|---:|---:|
| CITLALI 0.6.0 (static Linux) | 27.29 (27.04–27.40) | 197.08 | 2,253,416 | 2,073,398 |
| CITLALI 0.6.0 (GNU) | 26.63 (26.57–26.88) | 195.20 | 2,253,416 | 2,073,398 |
| minibwa with trimming | 36.29 (36.25–36.55) | 241.96 | 2,155,589 | 2,006,945 |
| minibwa direct | 36.84 (36.01–37.36) | 247.65 | 2,160,781 | 2,011,366 |
| CITLALI main `9c026c3` (GNU) | 15.64 (15.63–15.86) | 108.80 | 2,050,120 | 1,921,793 |
| CITLALI `5fbb41d` (static Linux) | 27.92 (27.92–27.99) | 203.07 | 2,253,416 | 2,073,398 |

The static build used 24.8% less wall time and 18.5% less CPU time than trimmed minibwa, the faster minibwa workflow by median wall time. It reported 97,827 more observations and covered 66,453 more CpGs in total.

On both subsets the GNU build took 1.70 times as long as main. Comparing the static builds before and after the refactoring, 0.6.0 used 2.8% less wall time on WGBS and 2.3% less on EM-seq by median. The WGBS ranges overlap. All six workflows gave consistent count totals across their repetitions. On each subset we verified the BAM records, index counts, fragment archives and strand-specific CpG tables across all six 0.6.0 runs and a separate run on 16 cores.

#### Earlier measurements on the same subsets

These workflows were timed in an earlier series with the same raw input subsets, endpoints, CPU placement and three-run design. The earlier CITLALI builds help show what changed during development. The earlier series included the other aligners on WGBS only. For Abismal, the observation count varied by one across repetitions.

| Workflow | WGBS wall seconds (range) | Observations | CpGs | EM-seq wall seconds (range) | Observations | CpGs |
|---|---:|---:|---:|---:|---:|---:|
| CITLALI `e88c1de` (GNU) | 86.57 (86.38–86.89) | 1,669,623 | 1,565,318 | 89.57 (89.49–89.62) | 2,243,843 | 2,067,105 |
| CITLALI `0e5185c` (GNU) | 29.63 (29.44–30.21) | 1,687,598 | 1,578,370 | 32.52 (32.12–32.65) | 2,270,613 | 2,083,534 |
| CITLALI `c11c6cc` (static Linux) | 33.90 (33.76–34.13) | 1,676,789 | 1,570,944 | 35.48 (35.34–35.57) | 2,253,642 | 2,073,541 |
| Bismark | 117.89 (117.65–118.07) | 1,385,442 | 1,312,928 | — | — | — |
| Bismark local | 199.36 (199.07–199.54) | 1,654,514 | 1,543,804 | — | — | — |
| Abismal | 113.23 (110.80–113.28) | 1,654,091 | 1,544,018 | — | — | — |
| bwa-meth | 170.01 (169.81–170.11) | 1,633,930 | 1,538,453 | — | — | — |
| BISCUIT | 186.09 (185.76–187.15) | 1,455,684 | 1,393,642 | — | — | — |

The intermediate version `0e5185c` stopped after finding two independent seeds in each view. It reported more observations on both real samples. On the three ordinary simulation panels above it misplaced 15,477 bases, including 1,052 at MAPQ ≥ 40. With three disjoint seeds, two substitutions can disrupt at most two of them. After restoring this search and changing path construction, `c11c6cc` misplaced 10,672 bases, including 202 at MAPQ ≥ 40. These measurements compare complete builds and do not isolate the effect of any one change.

#### Sustained throughput on the full WGBS library

We timed each workflow once on all 57,642,732 raw pairs, using 16 physical cores with one logical CPU per core. All runs used the same storage device for temporary files and final output. There was no memory limit in this timing comparison. We ran trimmed minibwa first, then static and GNU CITLALI 0.6.0, direct minibwa and main. Cache state and run-to-run variation can affect the differences below.

| Workflow | Wall seconds | CPU seconds | CpG observations | Reference CpGs covered | CpGs covered at least five times |
| --- | ---: | ---: | ---: | ---: | ---: |
| CITLALI 0.6.0 (static Linux) | 854.48 | 12,079.03 | 86,254,017 | 25,956,599 | 5,433,436 |
| CITLALI 0.6.0 (GNU) | 940.30 | 11,681.46 | 86,254,017 | 25,956,599 | 5,433,436 |
| minibwa with trimming | 944.91 | 11,514.53 | 83,204,859 | 25,704,482 | 5,100,199 |
| minibwa direct | 1,107.25 | 14,266.38 | 83,704,731 | 25,751,018 | 5,154,173 |
| CITLALI main `9c026c3` (GNU) | 612.29 | 6,483.65 | 78,646,273 | 25,200,615 | 4,654,367 |

Trimming took 23.24 seconds and left 57,601,741 pairs for minibwa. The indexed BAM with duplicate flags was ready at 931.79 seconds and the CpG counts at 944.91 seconds. Static CITLALI used 9.6% less wall time and 4.9% more CPU time than that workflow. It reported 3,049,158 more observations and covered 252,117 more CpGs in total. The GNU build finished 4.61 seconds before trimmed minibwa. Compared with main, the GNU build took 1.54 times as long and reported 7,607,744 more observations across 755,984 more CpGs.

On autosomes, CITLALI 0.6.0 and trimmed minibwa both covered 24,529,895 CpGs. CITLALI alone covered 317,164 and trimmed minibwa alone covered 91,618. At 4,357,351 autosomal CpGs with at least five observations from each of CITLALI 0.6.0, main and both minibwa workflows and at least 20 from Nanopore, the mean absolute differences from Nanopore were 10.55 percentage points for CITLALI 0.6.0, 10.60 for main and 10.55 for each minibwa workflow. Counts on the real sample measure coverage. Only the simulations identify the true origin of each observation.

We compared both 0.6.0 runs in this table with the memory-limited run. The three fragment archives matched byte for byte, as did their strand-specific CpG tables. Every BAM alignment record, index counts and indexed retrieval on chromosomes 1, X, Y and M agreed. We excluded command lines from the comparison of program headers.

#### Processing two samples with a shared limit

We processed the one-million-pair WGBS and EM-seq subsets with the static 0.6.0 build under a single 13 GiB limit with swap disabled. Each invocation produced both coverage tables as well as the fragment archive, reports, BAM and BAM index. We checked that no pages of the input reads or prepared reference were resident before each schedule. Between jobs within a schedule we kept the cache.

| Schedule | Physical cores per job | Memory setting per job | Seconds for both samples |
| --- | ---: | ---: | ---: |
| Sequential | 16 | Automatic | 35.99 |
| Sequential | 8 | 6,656 MiB | 57.42 |
| Concurrent | 8 | 6,656 MiB | 33.26 |

For concurrent processing we assigned disjoint cores. Although each mapping job requested eight threads, we observed up to 11 OS threads per process including helpers. For each sample the BAM records, index queries, fragment archive, coverage tables and reports agreed across schedules. Each schedule ran once. These results do not establish the best level of concurrency for full libraries or larger batches.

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
