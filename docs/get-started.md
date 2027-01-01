# Your first WGBS analysis

Use the synthetic directional whole-genome bisulfite sequencing (WGBS) library to practice two decisions you will make on real data. How many independent fragments support the methylation estimates? Are the ends of those fragments representative of the DNA inside them?

## Prepare the example reference

[Install CITLALI](install.md), then work in the release directory or repository root, where you can see `example/`. The FASTA contains a 100 kb slice of human chromosome 22. Positions in this example are relative to the slice.

```sh
citlali prepare example/genome.fa.gz -i meth -o refs/example
```

The `meth` index supports all methylation library orientations. You can reuse this directory for any sample that belongs on the same reference. Use a new or empty output directory for each command.

## Map the paired reads

The sample contains 8,000 pairs of 100-base reads. Give CITLALI the original files, including adapter sequence. The simulator made R1 from the original strands, so choose `directional`.

```sh
citlali run meth -r refs/example -1 example/sample_R1.fastq.gz -2 example/sample_R2.fastq.gz -d directional -o results/example
```

Open `results/example/citlali.html` in a browser or [view the completed example report](assets/examples/directional-wgbs.html). The online copy shows the report only. Its file links work in your local results directory. Compare the summary at the top and the first R2 point in the CpG M-bias profile.

| Measure | Expected result |
| --- | ---: |
| Mapped | 99.2% |
| Duplicates | 14.4% |
| CpG methylation | 67.9% |
| CHH methylation | 0.55% |
| M-bias, CpG at the first base of R2 | 4% |

## Follow the counts

**Mapping.** CITLALI mapped 7,935 of 8,000 fragments and left 65 unmapped. A pair contributes one fragment to this total even if only one mate has an alignment. When equally good placements have no supported stretch in common, the fragment stays unmapped.

**Duplicate marking.** All 7,935 mapped fragments in this sample were eligible for grouping. The run marked 1,139 duplicates, leaving 6,796 groups. Divide the number of duplicates by the eligible count to reproduce the displayed percentage.

**Methylation.** The groups contributed 5,808 methylated and 2,745 unmethylated CpG calls. A single fragment can span several CpGs. If both mates cover the same cytosine, they still contribute at most one call there. The overall percentage weights each call equally. Averaging site percentages would give a different weight to sparsely covered sites.

## Find the end-repair signal

The simulator added up to 12 unmethylated bases during end repair. Look at CpG methylation near the start of R2. Only 4 of 90 observations at its first base were methylated. Farther into the read the fraction rises toward the interior level.

Now compare the actual 3′ ends. Among reads reaching the opposite end of the fragment, the last four template bases of R1 have about 12% CpG methylation, compared with 76% for R2. The start of R2 and the far end of R1 sample the same physical end. That correspondence helps distinguish end repair from a problem affecting the final sequencing cycles of both reads.

These values check the example installation. Set expectations for your own samples using their biology and controls. Next, [choose the right library settings](guide/map.md), [measure end bias](guide/read-ends.md) or [recount with an exclusion](guide/results.md#export).
