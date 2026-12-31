# Benchmarks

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
