# Benchmarks

Compare CITLALI with Bismark and BISCUIT on simulated reads. The [benchmark page](../docs/reference/benchmarks.md) has the results, the settings and the command to reproduce them.

| File | Role |
| --- | --- |
| `simulate.py` | Simulate read pairs with known origins and CpG states. Needs only Python. |
| `compare.py` | Run the three tools, score them, and write `summary.md`, `summary.tsv` and `commands.log`. |
| `pixi.toml` | Versions of the tools used for the comparison, and of the external simulators. |

`--pairs`, `--seed`, `--conditions` and `--tools` change what is run. Run the comparison by hand before a release that changes mapping or methylation calling, then update the page.

`tests/accuracy.rs` checks a small set from the same simulator on every pull request, without the other tools. The same simulator made the reads in [`example/`](../example/README.md).

## Placement benchmark

`placement_bench/` asks where a placement or a molecule's CpG call is lost. It shares no code with `simulate.py` or with the mapper, and needs only Python 3.11 or later.

| File | Role |
| --- | --- |
| `generate.py` | Simulate ten panels with a truth table, on a small synthetic reference or on a real genome. |
| `oracle.py` | Exhaustive placement on the small reference, and edit counts of any two paths. |
| `score.py` | Score bases, fragments, the stages of CITLALI, and single molecule CpGs. Also reads Bismark and BISCUIT runs in the layout of `compare.py`. |
| `run_baseline.py` | Generate, run and score, then write `manifest.json`, `breakdown.json` and `breakdown.md`. |
| `test_scorer.py` | Planted failures that the scorer must name correctly. |
| `external_sim.py` | Turn reads of Sherman, ART or Mason2 into the same files, to check the results on reads from other generators. |
| `test_external_sim.py` | Strands, coordinates, indels and read names of these adapters, on hand-made simulator files. |

The stage trace comes from `citlali-bench-diag`, which exists only with `--features diagnostics` and runs the same pipeline as `citlali run`.

```bash
cd benchmarks/placement_bench
OUT=../../results/small  # ignored by git
cargo build --release --locked --features diagnostics
python3 generate.py --make-small-ref $OUT
../../target/release/citlali prepare $OUT/small.fa -o $OUT/index
python3 run_baseline.py $OUT/small.fa $OUT/index $OUT/small.regions.json $OUT/baseline --exhaustive
python3 -m unittest discover -s .
```

For a real genome, `generate.py --mine-regions genome.fa regions.json` replaces `--make-small-ref`, and `--exhaustive` is left out.

- **Splits.** `dev` uses odd autosomes and `eval` uses even ones, with other error, variant, length and adapter settings. Develop on `dev` only.
- **`paralog_mu`.** Two copies of a stretch differ in one base: a CpG in the first is TpG (or CpA) in the second. Each locus gets matched methylated and unmethylated molecules that cover the CpG, some molecules of the second copy, and one from an exact repeat. The small reference is built with such pairs. In a real genome they are mined, never inserted, so the word frequencies stay real.
- **`--enlarge-budget`** raises the limits of the search: postings 16-fold, primary anchors, loci searched for the other mate, seeds per base and ranked candidates 4-fold. **`--inject-truth`** appends the true loci as anchors after discovery. Both only locate a loss.
- **Alternatives.** A wrong placement that needs as many edits as the truth is an `equal_cost_alt`, and one that needs fewer is a `lower_cost_alt`, given the bisulfite conversion. This compares two paths. It does not prove that a read is ambiguous genome-wide.
- **Exhaustive oracle.** Its scope is the small reference, ungapped, within `MAX_EDITS`. There, a true segment is `unique`, `tied` with another placement, or worse than one (`better_alt`).
- **Fragments.** Each part of a true segment that a mate reads is judged alone, so a correct mate cannot hide a wrong or unmapped one. `complete_correct` needs every genomic base right. `all_units_touched_right` ignores clipping and is counted apart.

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

## Comparing calibration depths

The example library has end repair bias and 8,000 paired reads. Compare the single-base profiles from two nested prefixes on the same untrimmed placement (no large download):

```bash
citlali prepare example/genome.fa.gz -i meth -o refs/example
for n in 1024 8000; do
  citlali calibrate meth -r refs/example -1 example/sample_R1.fastq.gz -2 example/sample_R2.fastq.gz \
    -d directional --pairs "$n" --trim-range 0:0:1 --ignore-range 0:0:1 -o "results/cal-$n"
done
python3 benchmarks/calibration_depth.py --edge 15 --interior 31 50 results/cal-1024 results/cal-8000 > results/cal-depth.tsv
```

Each row compares **one** base with the pooled interior M/(M+U) for the same mate, end class and context. The difference is in percentage points; the counts on both sides stay visible. A missing denominator gives `NA`, not zero. Positions 31–50 are a comparison window for this 100-base example, not an assumed plateau for every library. R2 5′ CpG is the known affected profile in this fixture. Compare depths by whether the end differs from the interior at the expected cycles, not by how smooth a line looks.

For a real library, use its reference, direction and a representative, mate-preserving subset. Supply report directories from the same library and binary; the summary selects the all-zero trim placement even when the report contains others. To compare cost, time the current default (no range overrides) and the deeper one-placement screen **with its ignore sweep enabled** as in the [calibration guide](../docs/guide/calibrate.md), on the same machine and thread count. A profile-only timing from the fixture above omits that cost.
