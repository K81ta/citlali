# Benchmarks

Compare CITLALI with Bismark and BISCUIT on simulated reads. The [benchmark page](../docs/reference/benchmarks.md) has the results, the settings and the command to reproduce them.

| File | Role |
| --- | --- |
| `simulate.py` | Simulate read pairs with known origins and CpG states. Needs only Python. |
| `compare.py` | Run the three tools, score them, and write `summary.md`, `summary.tsv` and `commands.log`. |
| `pixi.toml` | Versions of the tools used for the comparison. |

`--pairs`, `--seed`, `--conditions` and `--tools` change what is run. Run the comparison by hand before a release that changes mapping or methylation calling, then update the page.

`tests/accuracy.rs` checks a small set from the same simulator on every pull request, without the other tools. The same simulator made the reads in [`example/`](../example/README.md).
