# Benchmarks

Use the comparisons to measure where a workflow loses or adds CpG observations and how often it places sequenced bases incorrectly. Report each library and layout separately. The [runner](compare.py) fixes the eligible workflows before execution. A missing program fails the run. Results from a subset selected with `--tools` are development checks.

## Run on Linux x86-64

From the repository root, build the binary and install the locked Pixi environments. The default environment also supports macOS arm64 for the original tools. The full panel needs Linux. BSMAP uses a private Python 2 runtime and a legacy samtools solely for methratio. Keep inputs trusted.

```bash
cargo build --release --locked
cd benchmarks
pixi install --locked -e default -e panel -e gembs -e bsbolt -e bsmap
pixi run --locked python compare.py ../example/genome.fa.gz ../results/paired --pairs 400 --threads 4
pixi run --locked python compare.py ../example/genome.fa.gz ../results/single --pairs 400 --threads 4 --single
pixi run --locked python compare.py ../example/genome.fa.gz ../results/trim --suite trimmers --pairs 400 --threads 4
```

The example reference checks execution and formats. For a measurement, choose the reference, sample size, thread budget and seed before running. Use a fresh output directory. The default seed is 20270102. Set `--conditions` to restrict the panel. Simulations cover directional and mixed WGBS, complementary and mixed PBAT, and MspI RRBS. The short-insert and chimera regression cases require explicit selection. The mixed simulations sample both orientations equally. The RRBS simulation samples complete MspI fragments of 40–220 bases with fill-in. No SE or RRBS simulation injects PCR copies.

Use actual FASTQs for EM-seq and unconverted DNA. Supply R1 alone for SE, or R1 and R2 in sequencing order for PE. For example, the registered EpiQC EM-seq protocol uses these calibrated start lengths.

```bash
pixi run --locked python compare.py reference.fa ../results/epiqc-em --conditions em-seq --reads R1.fastq.gz R2.fastq.gz --clips 0 3
```

See [real-library validation](real_validation/README.md) for source accessions, independent calibration runs and orthogonal assays. Use synchronized gzip-compressed four-line FASTQs ending in `.gz` with Illumina adapters. Use one library per run. Record any sampling before preprocessing. When a file is coordinate-sorted, sample across the entire file. Keep naturally occurring split reads.

To run all local controls after installing the environments, expose the additional executables to the integration tests. Keep the modern samtools ahead of the private BSMAP copy.

```bash
export PATH="$PWD/.pixi/envs/default/bin:$PWD/.pixi/envs/panel/bin:$PWD/.pixi/envs/bsbolt/bin:$PWD/.pixi/envs/gembs/bin:$PWD/.pixi/envs/bsmap/bin:$PATH"
python -m unittest discover -s . -v
```

## Comparison matrix

| Library | Both SE and PE | Additional PE workflows |
| --- | --- | --- |
| Directional WGBS or directional EM-seq | CITLALI, Bismark, BISCUIT, BSBolt, Abismal, gemBS, BSMAP, HISAT-3N, bwa-meth, minibwa | |
| Complementary PBAT | CITLALI, Bismark, BISCUIT, BSBolt, Abismal, gemBS, BSMAP, HISAT-3N | bwa-meth, minibwa |
| Mixed PBAT or non-directional WGBS | CITLALI, Bismark, BISCUIT, BSBolt, Abismal, gemBS, BSMAP, HISAT-3N | |
| Directional MspI RRBS | CITLALI, Bismark, BISCUIT, BSBolt, Abismal, gemBS, BSMAP, HISAT-3N, bwa-meth, minibwa | |
| Unconverted DNA | CITLALI DNA, BWA-MEM2, Bowtie 2, minibwa DNA | |

In the common-input comparison, all converted workflows use the same Trim Galore files. CITLALI disables adapter matching and fixed clipping on these files. A second CITLALI row measures integrated preprocessing on the raw input. RRBS uses Trim Galore RRBS mode once for all tools, full-genome indices and no coordinate deduplication. This assumes a directional MspI protocol requiring fill-in correction. DNA workflows receive the raw reads with CITLALI adapter matching disabled.

| Mapper | Paired whole-genome duplicate handling | Methylation output |
| --- | --- | --- |
| CITLALI | Built-in representative selection | Strand-specific coverage |
| Bismark with Bowtie 2 | Bismark dedup | Bismark extract with overlap removal, then coverage |
| BISCUIT | dupsifter | pileup with zero end exclusions, then vcf2bed with counts |
| BSBolt | samtools fixmate and markdup with XG | CallMethylation, CpG CGmap, minimum depth 1 |
| Abismal | DNMTools format, sort and uniq | DNMTools counts |
| gemBS | bs_call internal | Strand-specific mextr, genotype threshold 0 for low-depth counts, reference CpGs only |
| BSMAP | methratio duplicate removal | methratio CG counts |
| bwa-meth with BWA-MEM | samtools fixmate and markdup with YD | MethylDackel CpG bedGraph |
| minibwa in methylation mode | samtools fixmate and markdup with the conversion strand derived from mate and orientation | MethylDackel CpG bedGraph |
| HISAT-3N | No duplicate processing | Placement only |

SE omits positional duplicate removal. PE compares the mapper's paired workflow without a separate rescue pass. Callers retain their other native filters and overlap policies. BSMAP’s native duplicate removal can collapse opposite strands with identical endpoints. In mixed libraries, Abismal and gemBS can also collapse different sequencing orientations of the same converted strand at identical endpoints. Interpret the counts as workflow results.

For complementary PBAT, CITLALI and Bismark use PBAT mode, Abismal uses PBAT for PE and A-rich for SE, gemBS uses reverse conversion and HISAT-3N uses reverse directional mapping. After trimming, BISCUIT, BSBolt, BSMAP, bwa-meth and minibwa receive R2 first for PE. BISCUIT selects daughter strands for SE. BSBolt and BSMAP search both orientations for complementary SE. Mixed libraries use unrestricted orientation in all eligible tools. No input swap is applied to mixed libraries.

## Trimmer comparison and interpretation

The trimmer suite fixes the downstream Bismark workflow and also runs minibwa wherever its directional model applies. Compare Trim Galore, Cutadapt, fastp, AdapterRemoval and a Cutadapt control with adapter removal off. All use the same start clips, a minimum length of 20 bases, no quality trimming, no poly-G trimming and no merging. fastp and AdapterRemoval can also detect mate overlap. AdapterRemoval applies the fixed cut after adapter detection. RRBS requires protocol-aware corrections and has no generic trimmer comparison.

- `manifest.json` records the command, workflow selection, seed, threads and SHA-256 digests. Each workflow retains its native files and command log. Completed rows are flushed to `summary.partial.tsv` and published as `summary.tsv` once every selected workflow succeeds.
- `summary.tsv` reports raw and retained fragments. For simulations, a correct base matches the contig, position and strand of the original cycle. Wrong placements with MAPQ zero have a separate count. Aligned adapter bases count as errors. Primer and synthetic fill-in cycles are excluded.
- CpG matches are capped at the expected number of observations per cytosine and M/U state. Count an overlap once and PCR copies once per original molecule. Aggregate matching can conceal offsetting errors. Blank CpG fields identify placement-only workflows.
- Real inputs report primary mapped reads and native CpG observation totals. They cannot establish per-read accuracy. Use an independent assay for concordance.
- Times are diagnostics. Trimming is shared and recorded separately. Workflow time includes index construction, alignment and calling. Allocate space for per-workflow indices. Do not rank throughput from these timings.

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
