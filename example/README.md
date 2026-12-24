# Example data

A small directional WGBS library to try CITLALI with. The reads are synthetic.

| File | Content |
| --- | --- |
| `genome.fa.gz` | 100 kb of human chromosome 22 (GRCh38, UCSC hg38 `chr22:30,000,001-30,100,000`), named `chr22_slice`. |
| `sample_R1.fastq.gz`, `sample_R2.fastq.gz` | 8,000 simulated read pairs, 2 x 100 bases. |

70% of the CpGs are methylated and 0.5% of the other cytosines stay unconverted. About 15% of the pairs are PCR copies. Up to 12 bases at the 3' end of each fragment strand are filled in with unmethylated bases, as in end repair.

From the directory that contains `example/`:

```sh
citlali prepare example/genome.fa.gz -i meth -o refs/example
citlali run meth -r refs/example -1 example/sample_R1.fastq.gz -2 example/sample_R2.fastq.gz -d directional -o results/example
```

Open `results/example/citlali.html`. Look at the mapped and duplicate pairs, the CpG methylation, and the low CpG methylation at the 5′ end of R2 and the fragment 3′ end of R1 under M-bias. The [tutorial](https://k81ta.github.io/citlali/get-started/) gives the expected numbers and explains them.

`benchmarks/simulate.py` in the source repository made the reads:

```sh
python3 benchmarks/simulate.py example/genome.fa.gz example --example
```
