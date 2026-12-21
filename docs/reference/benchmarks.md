# Benchmarks

This page compares CITLALI 0.1.1 with Bismark 3.6.0 and BISCUIT 1.11.0 on simulated reads, whose true origin and methylation are known. The results describe these simulated conditions. They do not predict accuracy on a particular library, and speed was not compared.

## Results

A real library mixes ordinary, short and chimeric fragments, so the main result combines four conditions in equal parts. Together they contain 40,000 read pairs of 2 × 100 bp from human chromosome 22 (hg38).

| Tool | CpG calls correct | CpG calls wrong | Bases placed correctly | Bases placed elsewhere | Elsewhere, MAPQ 0 |
| --- | ---: | ---: | ---: | ---: | ---: |
| CITLALI | 84,404 / 93,202 (90.6%) | 536 | 93.95% | 0.64% | 5.17% |
| Bismark | 77,052 / 93,202 (82.7%) | 214 | 82.24% | 0.10% | 0.04% |
| BISCUIT | 75,569 / 93,202 (81.1%) | 298 | 91.52% | 0.53% | 4.99% |

CITLALI recovers the most CpG calls, mainly because it can place chimeric fragments. It also makes the most wrong calls. The equal mixture is not an estimate of how often each kind of fragment occurs in a library.

## Results by condition

Each condition has 10,000 pairs. Use this table to see where the tools differ.

| Condition | Simulated library |
| --- | --- |
| `wgbs` | Directional, 150–400 bp fragments, about 10% PCR copies |
| `short` | Directional, 30–90 bp fragments that read into the adapter |
| `pbat` | PBAT, 110–300 bp fragments, mismatches in 6 bp primers |
| `chimera` | PBAT, two unrelated 55–150 bp pieces joined in one fragment, same primers |

| Condition | Tool | CpG calls correct | CpG calls wrong | Bases placed correctly | Bases placed elsewhere | Elsewhere, MAPQ 0 |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `wgbs` | CITLALI | 27,316 / 28,799 (94.9%) | 127 | 96.81% | 0.53% | 2.66% |
| `wgbs` | Bismark | 27,434 / 28,799 (95.3%) | 44 | 95.13% | 0.06% | 0.00% |
| `wgbs` | BISCUIT | 25,831 / 28,799 (89.7%) | 9 | 96.79% | 0.09% | 2.60% |
| `short` | CITLALI | 8,316 / 9,626 (86.4%) | 37 | 90.13% | 0.46% | 9.39% |
| `short` | Bismark | 8,217 / 9,626 (85.4%) | 6 | 86.95% | 0.00% | 0.00% |
| `short` | BISCUIT | 6,956 / 9,626 (72.3%) | 3 | 90.55% | 0.07% | 9.29% |
| `pbat` | CITLALI | 24,917 / 26,689 (93.4%) | 103 | 95.97% | 0.45% | 3.58% |
| `pbat` | Bismark | 25,101 / 26,689 (94.0%) | 55 | 93.92% | 0.11% | 0.01% |
| `pbat` | BISCUIT | 23,436 / 26,689 (87.8%) | 17 | 95.85% | 0.12% | 3.49% |
| `chimera` | CITLALI | 23,855 / 28,088 (84.9%) | 269 | 91.33% | 1.06% | 6.74% |
| `chimera` | Bismark | 16,300 / 28,088 (58.0%) | 109 | 53.86% | 0.20% | 0.15% |
| `chimera` | BISCUIT | 19,346 / 28,088 (68.9%) | 269 | 82.20% | 1.69% | 6.29% |

For ordinary WGBS and PBAT fragments, Bismark recovers slightly more CpG calls than CITLALI and makes fewer wrong ones.

## How to read the tables

- **Bases placed correctly** are read bases aligned to their true coordinate and strand. The denominator is every genomic base sequenced, excluding primers and adapters. Trimmed, clipped and unaligned bases make up the rest.
- **Elsewhere, MAPQ 0** are misplaced bases that the tool itself marked as ambiguous. Bismark discards ambiguous reads, whereas CITLALI and BISCUIT report one candidate.
- **CpG calls** are compared as methylated and unmethylated molecule counts at each cytosine. A PCR copy that is counted twice is a wrong call.

## Settings

CITLALI reads the untrimmed FASTQs. The other tools receive the same reads after Trim Galore 2.7.0 with its default settings. All three exclude the 6 bp primers in `pbat` and `chimera`.

- **Bismark** uses Bowtie 2 end-to-end alignment, deduplication and extraction with default settings. For PBAT it follows [Bismark's strategy for low mapping efficiency](https://felixkrueger.github.io/Bismark/faq/single-cell-pbat/), which maps the mates of unplaced pairs separately. The optional `--local` mode was not used.
- **BISCUIT** uses directional alignment and Dupsifter 1.4.0. Its end filters are off because the simulated ends carry no bias. For PBAT, improper pairs are kept. Its default filters on mapping quality (40) and base quality (20) remain, which lowers its recovery.

The simulated reads contain sequencing errors but no SNPs, indels or end bias. The simulator was written for CITLALI, so check any conclusion that matters to you on your own data.

## Reproduce

The scripts are in [`benchmarks/`](https://github.com/K81ta/citlali/tree/main/benchmarks). With [Pixi](https://pixi.sh) installed, the comparison took about 1.5 minutes with 16 threads:

```sh
curl -LO https://hgdownload.soe.ucsc.edu/goldenpath/hg38/chromosomes/chr22.fa.gz
cargo build --release --locked
pixi run --manifest-path benchmarks/pixi.toml python benchmarks/compare.py chr22.fa.gz results/benchmark --threads 16
```
