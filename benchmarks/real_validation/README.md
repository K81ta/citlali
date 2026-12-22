# Real-library validation

Inputs, settings and evaluation code for [issue #72](https://github.com/K81ta/citlali/issues/72). **Nothing has been run on real libraries.** The runs wait until #70 and #71 freeze the mapper policy. Do not use these libraries to choose that policy.

| File | Role |
| --- | --- |
| `manifest.json` | Accessions, sizes, MD5, protocols, preprocessing arms and command templates |
| `evaluate.py` | Site, recovery, gain and poly-G reports |
| `hairpin_proxy.py` | Two-strand reconstruction and origin score for hairpin reads |
| `test_evaluate.py` | Tests on small synthetic input |

Python 3.11 or later is enough. Reading BAM also needs `samtools`; SAM does not.

```sh
python3 -m unittest discover -s benchmarks/real_validation -v
```

## Panels

| Panel | Data | Question |
| --- | --- | --- |
| EpiQC WGBS and EM-seq | GSE186383, HG002 and HG005 | Sites against ONT and the EPIC array |
| Mouse PBAT 1 | GSE203292, NextSeq 500 | Low-input random priming, poly-G |
| Mouse PBAT 2 | GSE76261, HiSeq X Ten | Independent random-priming study |
| Hairpin BS-seq | GSE48229 | Origin of one converted strand, single-end only |
| Standard DNA | SRR12898333, HG002 | Comparison with BWA-MEM2 |
| Short paired-end DNA | PRJNA1338699, plasma cfDNA | Comparison with Bowtie 2 |

GSE248696 is not a random-priming replicate; the manifest gives the reason.

## Before the first run

1. Record the frozen CITLALI commit in the manifest.
2. Resolve `manual_confirmation`. The main gaps are the EpiQC ONT files, which are not in the accessions the paper cites, and the clip length of GSE203292.
3. Measure the matched 5′ and 3′ trim lengths on `calibration_runs` and lock them. The 9N primer length does not set them.

## Preprocessing arms

- **Original study:** the published settings.
- **Matched 5′/3′:** one trimmed FASTQ for every tool. Use it to attribute a difference to the mapper.
- **Documented per tool:** each tool as its own documentation describes. Use it for user-facing claims.

Poly-G trimming is a separate on/off comparison within the matched arm.

## Reports

All reports are JSON on stdout.

```sh
# Strand-merged CpG calls against ONT, with a second tool and variant strata
evaluate.py sites --calls methylation.merged_CpG.cov.gz --comparator cpg.CpG_report.merged_CpG_evidence.cov.gz \
  --truth SAMPLE.wf_mods.*.bedmethyl.gz --vcf HG002.vcf.gz --confident-bed HG002.bed --contigs chr1 --fragments N
# Soft-clipped and split recovery over the Bismark rescue workflow (PBAT)
evaluate.py recovery --test alignments.bam --baseline swap=pair_pe.bam 1=single1.bam 2=single2.bam
evaluate.py gains --citlali alignments.bam --baseline swap=pair_pe.bam 1=single1.bam 2=single2.bam
evaluate.py polyg R1.fastq.gz R2.fastq.gz
```

- **Sites:** an additional or missing site is *supported* when the orthogonal level is within `--tolerance`, *unsupported* when it is not, and *no_truth* when the assay does not cover it. ONT 5mC and 5hmC are summed, because bisulfite and EM-seq cannot separate them.
- **Variant strata** (C/T, G/A, other SNP, indel, non-SNP) are for stratification only. Sites outside the confident regions are `not_assessed`.
- **Recovery:** a read with an `SA` tag is split; a read with clipped ends and no `SA` tag is soft-clipped. `Bismark --local` can only give the second.
- **Gains:** `ZT:i:1` or MAPQ 0 is ambiguous, MAPQ above 20 is clear, and MAPQ 1–20 is `search_limited_proxy`. The BAM does not flag a limited search, so this class also holds low score margins. Compare it with `counts.search` in `citlali.json`.
- **Bismark PBAT pairs** flag R1 as the second mate. Give them as `swap=FILE`, and single-end files as `1=FILE` or `2=FILE`.

`recovery`, `gains` and `polyg --sam` keep one entry per read in memory. Use the same fixed subset for every tool on large libraries.

## Hairpin proxy

`reconstruct` removes the hairpin, combines both strands into the unconverted sequence, and writes the matching converted R1. Place the first with BWA-MEM2 and the second, as single-end reads, with the tested mapper. `score` counts a placement as correct when most of its aligned bases have the coordinates of an unambiguous, full-length two-strand placement.

This tests one strand of single-end reads. The unambiguous subset is easier than the library, so do not pool the result with PE or PBAT, or quote it as a library-wide error rate.

## Not implemented

- The true-3′ endpoint subset from adapter and overlap evidence in the FASTQ.
- A placement comparison for the two DNA panels, which have no per-read truth.
