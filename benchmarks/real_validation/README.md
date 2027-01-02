# Real-library validation

Use the [protocol runner](../README.md) for comparisons. This directory supplies source accessions, calibration records and optional analyses for interpreting individual libraries. Record the exact FASTQ and reference digests for every new comparison. Calibration data must stay separate from evaluation libraries.

| File | Role |
| --- | --- |
| `manifest.json` | Accessions, sizes, MD5, protocols, study preprocessing and calibration provenance |
| `evaluate.py` | Site, recovery, gain, true 3′ end, DNA placement and poly-G reports |
| `endpoints.py` | Finds pairs that reach the true 3′ end, from the FASTQ sequences |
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
| Mouse PBAT 2 | GSE76261, HiSeq X Ten | Independent random-priming study, run as **non-directional** |
| Hairpin BS-seq | GSE48229 | Origin of one converted strand, single-end only |
| `standard_dna` | SRR12898333, HG002, 2×151 nt | Comparison with BWA-MEM2 |
| `short_fragment_dna` | PRJNA1338699, plasma cfDNA, reads of about 148 nt | Short fragments and overlapping mates, against Bowtie 2 |
| `short_read_dna` | GSM3536510, K562 CUT&Tag, 2×25 nt | Short reads, against Bowtie 2 |

GSE76261 contains both R1 orientations. Run [the comparison](../compare.py) with `--conditions pbat-mixed` so every eligible workflow searches both orientations. GSE203292 uses `--conditions pbat`.

For the optional scBS-map comparison, both mates have already been clipped. The [pinned script](https://github.com/wupengomics/scBS-map/blob/4aab67be46dc9a6228c376f4a140467e9f7d636b/scBS-map.pl#L105-L149) takes a **one-based start**, so pass `-l 1`, not `-l 0`. The latter removes nine additional bases. Even with `-l 1`, the tool discards reads shorter than 35 bases. Count these per mate in the FASTQ supplied to scBS-map (e.g. `gzip -dc "$mate" | awk 'NR%4==2 {n++; if(length($0)<35) s++} END {print s+0, n+0}'`); retain them in the original input denominator, not as placement errors. On known 34/35/44/45-base inputs, `-l 1` retained lengths 35/44/45; `-l 0` retained only 35/36.

GSE248696 is not a random-priming replicate; the manifest gives the reason.

The plasma cfDNA panel tests short inserts with long reads. The CUT&Tag panel tests short reads as sequenced.

GSM3536510 (SRR8383503, HiSeq 2500) was sequenced as 2×25 nt:

- CITLALI and Bowtie 2 get the same FASTQ, GRCh38 reference and preprocessing.
- The original analysis used UCSC hg19 and Bowtie 2 2.2.5 with `--end-to-end --very-sensitive --no-mixed --no-discordant --phred33 -I 10 -X 700`. These options drop unpaired and discordant alignments, so they are not used for the comparison.
- The public BED only serves to check that the original analysis is reproduced. It never gives the true coordinates of a read.
- The library is enriched for H3K27me3 regions and K562 is aneuploid, so its mapping rates do not carry over to whole-genome DNA.

### EpiQC reference

The EpiQC panel is a **human-reference-only comparison** on the standard GRCh38 no-alt analysis set. `GRCh38_no_alt_analysis_set` already includes `chrEBV` (`AC:AJ507799.2`) as a decoy contig. It omits the spike-in controls of the EpiQC paper: `lambda`, `T4`, `Xp12` and `pUC19`.

To reproduce the spike-in reference of the original study:

- check it against the existing `chrEBV`, to avoid duplicate EBV contigs;
- give every tool the exact same spike-in FASTA;
- report human contigs separately from spike-in control contigs.

### EM-seq input order

The EM-seq calibration run SRR13051147 is **sorted by coordinate**: 99.9% of the confident reads in its first 500,000 pairs hit chr1:0.8–9.9 Mb. Check the sort order of every EM-seq evaluation run, and sample any subset uniformly from the whole file. Most adapters of this run are also masked with `N`, so Trim Galore needs `--trim-n`.

The EM-seq lengths were therefore checked again on 500,000 pairs drawn uniformly from all 170,047,747 (seed 72). There, 0.28% of the confident reads lie on chr1:0.8–9.9 Mb. The run came from SRA, not ENA, and was checked by its MD5 and pair count; `calibration_sample` in the manifest records the source, the method and the SHA-256 of the sample.

## Before the final evaluation

1. Resolve `manual_confirmation`. The main gaps are the EpiQC ONT files, which are not in the accessions the paper cites, and the clip length of GSE203292.
2. Check the sort order of the EM-seq evaluation runs (above).
3. Record the shared mapper commit and the SHA-256 of the evaluation binary. Verify that the command and read-end settings match the intended preprocessing arm.

The ONT levels come from a **separate culture** of the same cell lines (HG002 and HG005). They are not same-specimen truth for EpiQC, so a difference can be biological. The EPIC array data come from the EpiQC study.

### Preprocessing for the registered libraries

These lengths come from separate calibration samples. Enter them in R1, R2 order before any mapper-specific mate swap.

| Library | Condition | R1 start | R2 start |
| --- | --- | ---: | ---: |
| EpiQC WGBS | wgbs | 3 | 20 |
| EpiQC EM-seq | em-seq | 0 | 3 |
| GSE203292 | pbat | 10 | 10 |
| GSE76261 | pbat-mixed | 10 | 10 |

Use the [current workflow definitions](../compare.py). The manifest also records study-specific processing and calibration experiments. Do not apply those steps a second time. The optional analyses below may need separate inputs such as diagnostic journals, orthogonal assays, or single-end rescue alignments.

## Which placements contribute the final CpG calls?

For the PBAT split comparison, first generate an ordinary diagnostic run with the same input,
reference and trimming as the corresponding CITLALI arm. Use the developer-only
`citlali-bench-diag`, without injected loci or enlarged search limits. Then run:

```sh
python3 benchmarks/placement_bench/split_calls.py "$DIAGNOSTIC_RUN" --sites split-call-sites.tsv
```

This joins the final molecular CpG journal to the representative fragment's stage trace
by global ordinal, not by read name. It does not count BAM pieces, raw mate
observations, no-calls or duplicate reads. Calls are emitted after overlap resolution,
quality/confidence filtering, molecule grouping and final site suppression.
The representative is a placement label, not a proof of which source supplied the
base or of biological chimerism.

- **Single source:** the representative has one placement segment.
- **Observed split:** the representative has a split within the sequenced evidence.
- **Unobserved transition:** the representative has multiple segments but only
  transitions across unsequenced sequence. This is kept separate from an observed split.
- **Unclassified:** the journal cannot assign the call to a single owner (e.g. a
  collapsed partial), or the trace does not describe a supported placement.

The TSV gives M/U at the same strand-specific reference-base positions as
`methylation.cov.gz`, converted to zero-based coordinates. The script checks that the
sum of these four categories matches the two standard counts at **every** position before
writing the table. At a shared position both single-source and observed-split
placements contribute calls; at a split-only position **all** calls are from observed
splits. Positions with no shared comparison and an unobserved or unclassified
contribution are kept in `other`. Counts use all covered positions (depth at least
one), and shared-site agreement is an unweighted mean absolute difference in
methylated fractions. With no shared sites that difference is undefined.

This command does not score truth. For synthetic molecule correctness, use the
[#69 placement scorer](../README.md#placement-benchmark) with the truth and FASTQs
from the same generated panel, seed and run. Real-library agreement is not
truth, and split-only sites in a single run do not measure the gain caused by
split search. That requires matched split-search-on/off arms with the same
mapper revision and settings. This command does not run either arm or perform
the final held-out evaluation.

The journal and stage trace are streamed, and the site counts use a temporary
SQLite database. The diagnostic mapper still retains its full trace in memory;
use the command on appropriately sized runs, not as a replacement for the
standard production workflow.

## Reports

All reports are JSON on stdout.

```sh
# Strand-merged CpG calls against ONT, with a second tool and variant strata
evaluate.py sites --calls methylation.merged_CpG.cov.gz --comparator cpg.CpG_report.merged_CpG_evidence.cov.gz \
  --truth SAMPLE.wf_mods.*.bedmethyl.gz --vcf HG002.vcf.gz --confident-bed HG002.bed --contigs chr1 --fragments N
# Soft-clipped and split recovery over the Bismark rescue workflow (PBAT)
evaluate.py recovery --test alignments.bam --baseline swap=pair_pe.bam 1=single1.bam 2=single2.bam \
  --input-fastq raw_R1.fastq.gz raw_R2.fastq.gz --trimmed-fastq trimmed_R1.fastq.gz trimmed_R2.fastq.gz
evaluate.py gains --citlali alignments.bam --baseline swap=pair_pe.bam 1=single1.bam 2=single2.bam
# Bismark --non_directional pairs: give the unsorted output of Bismark
evaluate.py gains --citlali alignments.bam --baseline nondir=pair_pe.bam 1=single1.bam 2=single2.bam \
  --input-fastq raw_R1.fastq.gz raw_R2.fastq.gz --trimmed-fastq trimmed_R1.fastq.gz trimmed_R2.fastq.gz
evaluate.py polyg R1.fastq.gz R2.fastq.gz --sam alignments.bam
# The same as recovery, separately for pairs that reach the true 3′ end of their fragment
evaluate.py endpoints --test alignments.bam --baseline pair_pe.bam --input-fastq raw_R1.fastq.gz raw_R2.fastq.gz \
  --trimmed-fastq trimmed_R1.fastq.gz trimmed_R2.fastq.gz --adapter1 AGATCGGAAGAGC --adapter2 AGATCGGAAGAGC
# DNA placements of two mappers
evaluate.py dna --panel short_read_dna --citlali alignments.bam --baseline bowtie2.bam --baseline-name "Bowtie 2" \
  --input-fastq R1.fastq.gz R2.fastq.gz
```

- **Sites:** an additional or missing site is *concordant* with an orthogonal assay when the levels differ by at most `--tolerance`, *discordant* when they differ by more, and *no_truth* when the assay does not cover it. Concordance does not confirm a rescued placement. ONT 5mC and 5hmC are summed, because bisulfite and EM-seq cannot separate them.
- **Variant strata** (C/T, G/A, other SNP, indel, non-SNP) are for stratification only. Sites outside the confident regions are `not_assessed`.
- **Recovery:** a read with an `SA` tag or a supplementary record is split; any other read with clipped ends is soft-clipped. `Bismark --local` can only give the second.
- **Bases** are counted on the original read, over the primary and its supplementary records. A base aligned by any of them counts once as aligned, one in an insertion as inserted, and the rest as clipped. If `SA` lists a piece without a record in the file, its bases count as clipped and the report says how many reads are affected.
- **Several files:** the first file with a mapped primary is adopted for each read and mate, with the supplementary records of that file only.
- **Gains** use the primary record’s source MAPQ. The bins are `ambiguous` for MAPQ 0, `mapq_1_to_20` for MAPQ 1–20, `clear` for MAPQ 21–254 and `unavailable` for MAPQ 255. The BAM has no flag for a limited search. The JSON field `mapping_summary.counts.search_limited` counts fragments whose search reached a work limit, regardless of MAPQ.
- **Bismark PBAT pairs** flag R1 as the second mate. Give them as `swap=FILE`, and single-end files as `1=FILE` or `2=FILE`.
- **Bismark `--non_directional` pairs** mix both kinds, so give them as `nondir=FILE`. The file must be the unsorted output of Bismark, which writes R1 and then R2 of every pair. The mates come from this order, because the mate flags are exchanged in some of the pairs. Files sorted by coordinate or name are refused, and so are records without their mate next to them.
- **Bismark single-end strand:** with `--pbat` or `--non_directional`, the strand flag of a G>A converted read (`XR:Z:GA`) is the opposite of the strand the read aligns to. `endpoints` and `hairpin_proxy.py` correct the strand and the read offsets from `XR` and `XG`. CITLALI writes the same tags with the right flag, so its records do not change.
- **Poly-G:** with `--sam`, `mapped_fraction` counts every mapped read and `confident_mapped_fraction` only those whose primary record has MAPQ at least 20. Read them together: reads with a tail often map at MAPQ 0 only. In the first 500,000 pairs of SRR19268564 (GSE203292), 3.38% of the R2 reads (16,900) have a tail. CITLALI maps 99.40% of them, but only 0.67% confidently, against 67.69% of the reads without a tail.

### True 3′ ends

`endpoints` sorts the pairs of the untrimmed FASTQ by sequence alone. It uses no alignment and nothing from CITLALI. R1 and the reverse complement of R2 come from the same molecule, so they match where they overlap, also after bisulfite conversion.

| Class | Evidence |
| --- | --- |
| `true_3p_endpoint` | The overlap or an adapter shows a fragment no longer than the longer read |
| `non_read_through` | The overlap shows a fragment longer than both reads |
| `ambiguous` | Overlaps of different kinds fit, the adapters disagree with each other or with the overlap, there is no insert, a read has too few bases, or there is neither overlap nor adapter |

- `evidence` counts the reasons in each class. `no_overlap_or_adapter` is absence of evidence, so it is `ambiguous`: it holds long fragments whose mates do not overlap enough, fragments below `--min-overlap` without a recognised adapter, and pairs with mismatched or low-quality ends.
- `non_read_through` therefore holds only pairs with a positive overlap (`overlap_of_longer_fragment`). It is not a count of all long fragments.
- Give the adapters of the library protocol. Without them, fragments below `--min-overlap` (20) are not recognised and count as `ambiguous`. A wrong adapter shows up as many `overlap_adapter_conflict` pairs.
- The class belongs to the pair. With mates of unequal length, only one of them may reach the end.
- Raw reads that run into the adapter should be soft-clipped. `fragment_end` therefore splits the bases of the reads that reach the end into the insert and the part beyond it. Reads whose record is shorter than the raw read are counted but not assessed, because trimming may have moved the offsets.

### DNA placement

`dna` compares one paired BAM of each tool. **No aligner is the truth**, and agreement does not confirm a placement.

- **Reads** are full-length, soft-clipped, split, or unplaced for one of the reasons below. **Pairs** are properly paired, discordant (both mates mapped, without flag 0x2), single-mate mapped or neither mapped. Each tool sets 0x2 by its own rule.
- **Insert size** is the outer aligned span of properly paired mates, computed in the same way for both tools.
- **MAPQ** bins cover the primary records. The scales of the tools differ.
- **Agreement** is counted per read:

| Stratum | Meaning |
| --- | --- |
| `same_span` | Same contig and strand; start and end within `--tolerance` (5) |
| `one_end_agrees` | The aligned spans differ, but at least one end agrees within `--tolerance` after adding the clipped bases back. The rest of the read may be clipped, shifted by an indel or placed elsewhere by one tool |
| `only_another_piece_agrees` | The primary records disagree, but a supplementary piece agrees |
| `opposite_strand` | Overlapping places on opposite strands |
| `different_locus` | Any other place, including a larger shift |
| `only_citlali`, `only_baseline` | `other_tool_status` says why the other tool has no placement |
| `neither` | No placement in either |

The strata describe whole reads, and `one_end_agrees` can rest on a few bases: `10M90S` and `100M` with the same start agree on 10 of 100 bases. `bases` therefore compares every base of the reads that both tools map, and `bases_by_stratum` gives the same numbers for each stratum. Positions are offsets from the 5′ end of the original read, over the primary and supplementary records, without a tolerance. Each base is in exactly one class:

| Bases | Meaning |
| --- | --- |
| `same_coordinate` | Both tools give the same contig, strand and position |
| `different_coordinate` | Both tools align the base, but not to the same place |
| `only_citlali`, `only_baseline` | Only one tool aligns the base; the other clips or inserts it |
| `neither_aligned` | No tool aligns the base |

- **Use `bases` and `bases_by_stratum` only when both tools receive the exact same preprocessed FASTQ.** `evaluate.py` checks BAM read lengths only, so it cannot distinguish 5′-trimmed from 3′-trimmed reads of equal length. Do not report per-base coordinate agreement for tool-specific preprocessing arms unless the offsets are aligned back to the raw FASTQ.
- If overlapping records of one tool put a base at two places, it never counts as `same_coordinate`. It is `different_coordinate` when the other tool aligns it, and otherwise belongs to the tool that does.
- `assessed_both_mapped_reads` counts the reads compared. `uncomparable_length_reads` counts those whose records have different read lengths, for example trimmed against raw. Their offsets may not match, so none of their bases are counted.
- `same_coordinate_fraction_of_read_bases` divides by all bases of the assessed reads, and `same_coordinate_fraction_of_union_aligned` by the bases that at least one tool aligns. Both are `null` without such bases.

Read the disagreements together with `reads_with_mapq_at_least_20`: in a repeat, two tools can pick different copies at random.

### Insert size of both-mate-filtered pairs

`evaluate.py dna --min-mapq` controls the disagreement table. Its insert sizes include all proper pairs. To measure spans with both mates above a threshold, select primary proper pairs on one contig and compute the outer aligned span excluding clips. Replace `{bam}` and `{min_mapq}` in the command below.

```sh
samtools view -F 0x900 {bam} | python3 -c '
import re, sys
from collections import Counter
minimum, waiting, spans = int(sys.argv[1]), {}, Counter()
for line in sys.stdin:
    name, flag, contig, start, mapq, cigar = line.split("\t", 6)[:6]
    if int(flag) & 4 or not int(flag) & 2: continue
    start = int(start)
    end = start + sum(int(n) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar) if op in "MDN=X")
    if name not in waiting: waiting[name] = contig, start, end, int(mapq); continue
    other = waiting.pop(name)
    if other[0] == contig and min(other[3], int(mapq)) >= minimum: spans[max(other[2], end) - min(other[1], start)] += 1
pairs, seen = sum(spans.values()), 0
for span in sorted(spans):
    seen += spans[span]
    if 2 * seen >= pairs: break
print("pairs", pairs, "median", span, "at most 167 bp", sum(spans[s] for s in spans if s <= 167))
' {min_mapq}
```

### Denominator

`endpoints` and `dna` need `--input-fastq`; for `recovery` and `gains` it is optional. With `--input-fastq`, the denominator is every read of the untrimmed FASTQ. Reads without a placement are

- `removed_by_preprocessing`: absent from `--trimmed-fastq`;
- `missing_from_output`: given to the mapper but without a record. Without `--trimmed-fastq` this also holds the reads removed by preprocessing;
- `unmapped_by_mapper`: present with flag 0x4.

`--trimmed-fastq` applies to both tools. Use `--baseline-trimmed-fastq` if the baseline read another FASTQ, for example when CITLALI took the raw reads. Bismark writes its unmapped reads to FASTQ and not to BAM, so they appear as `missing_from_output`.

An output read that is not in the input FASTQ is an error, because its placement would otherwise count as lost. The usual cause is Bismark without `--icpc`. `polyg --sam` checks its FASTQ in the same way.

Without `--input-fastq`, names are not checked and the report says `sam_union_only`: reads absent from every BAM are not counted.

`recovery`, `gains`, `endpoints`, `dna` and `polyg --sam` keep the reads in memory. Use the same fixed subset for every tool on large libraries.

## Hairpin proxy

`reconstruct` removes the hairpin, combines both strands into the unconverted sequence, and writes the matching converted R1. Place the first with BWA-MEM2 and the second, as single-end reads, with the tested mapper. `score` selects the reads that BWA-MEM2 places full-length with a high MAPQ. This is an origin proxy, not independent ground truth.

Every aligned base of the selected place is in the denominator. The primary and supplementary records of the converted read are put on the original read coordinates, and each base counts once. If overlapping records disagree about a base, that base is wrong, whatever their order.

| Outcome | Correct bases | Wrong bases | Unplaced bases |
| --- | --- | --- | --- |
| `complete_correct` | all | 0 | 0 |
| `partial_correct` | some | 0 | some |
| `any_wrong` | any | at least 1 | any |
| `unplaced` | 0 | 0 | all |

One wrong base is enough for `any_wrong`, so a gap placed differently in a repeat also counts. Read the base counts together with the read counts. `confident` counts only the records with a sufficient MAPQ, of the reads that have one. `ZT:i:1` does not exclude a record, because it also marks a placed source whose fragment ties elsewhere.

This tests one strand of single-end reads. The selected reads are easier than the library, so do not pool the result with PE or PBAT, or quote it as a library-wide error rate.
