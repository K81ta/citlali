# Benchmarks

Compare CITLALI with Bismark and BISCUIT on simulated reads. The [benchmark page](../docs/reference/benchmarks.md) has the results, the settings and the command to reproduce them.

| File | Role |
| --- | --- |
| `simulate.py` | Simulate read pairs with known origins and CpG states. Needs only Python. |
| `compare.py` | Run the three tools, score them, and write `summary.md`, `summary.tsv` and `commands.log`. |
| `pixi.toml` | Versions of the tools used for the comparison. |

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
- **`--enlarge-budget`** raises the limits of the search: postings and rescue anchors 16-fold, primary anchors, seeds per base and ranked candidates 4-fold. **`--inject-truth`** offers the true loci as anchors. Both only locate a loss.
- **Ties.** A wrong placement counts as `indistinguishable_tie` if it needs no more edits than the truth, given the bisulfite conversion.
