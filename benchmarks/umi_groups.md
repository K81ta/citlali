# Exact UMI grouping on fixed paired-end placements

This [#145](https://github.com/K81ta/citlali/issues/145) experiment uses 12
pairs from eight known molecules in two libraries of one sample. It complements the
[real-library comparison](https://github.com/K81ta/citlali/issues/145#issuecomment-8022876125),
whose quality-passing subset had no recurring UMI at the same endpoints.
No CITLALI UMI feature or archive field is needed.

## Reproduce

Build CITLALI from a separate checkout of `ccafc41` with
`cargo build --locked --bin citlali`.
Use Python 3.11+, `samtools` (tested with 1.25) on `PATH`, and the
[official Bismark 3.5.1 release](https://github.com/FelixKrueger/Bismark/releases/tag/bismark-rust-v3.5.1)
(`a4ed403`; Linux x86-64 archive SHA-256
`7440a9023aad49a304fe5dbcb3a13befe867fef4533d0523ed24690c5098985f`).

```sh
python3 benchmarks/umi_groups.py /path/to/citlali /path/to/bismark results/umi
```

CITLALI maps the panel without deduplication. `export --dedup` selects
coordinate representatives from those archives. Exact-tag selectors use
the same validated paired-end placements, and Bismark's
[`dedup --paired --barcode`](https://felixkrueger.github.io/Bismark/usage/deduplication/#deduplication-using-umis-or-barcodes)
gets the same alignments in fixture order. Its SAM parser requires an
`XM` tag, so these inputs use dots for every base. Only the retained read
names are taken from Bismark. Every CpG and PAT value below comes from the
same CITLALI caller, with deduplication disabled on the selected pairs.
The script checks that those pairs have identical alignments and that
each subset's direct run and re-export agree on BAM records, CpG and PAT.

## Results

The control takes one designated representative per true family. It yields
55 CpG calls and eight PAT counts. Differences count calls by library,
site and state, and PAT by library, chromosome, first CpG and pattern.
The last two columns are missing/extra counts relative to that control.

| Selection | Pairs kept | Families absent | Families with extra copies | CpG | PAT |
| --- | ---: | --- | --- | ---: | ---: |
| No deduplication | 12 | None | A, B, F | 0/28 | 0/4 |
| Coordinates | 4 | B, E, G, H | None | 28/0 | 4/0 |
| Coordinates and exact tag | 8 | G | A | 7/7 | 1/1 |
| Exact tag, Q20 minimum | 10 | None | A, F | 0/14 | 0/2 |
| Bismark exact tag, untagged carried through separately | 8 | G | A | 7/7 | 1/1 |

- **Coordinates and library both matter.** Exact tags separate A and B at
  the same endpoints and collapse their tagged PCR copies. C shares A's
  tag but has different endpoints. D shares A's tag and endpoints but
  comes from a different library. Bismark keeps D when run per library
  and drops it when both libraries are pooled into one SAM, even with
  separate read groups and library tags.
- **Missing is not a tag.** Bismark rejects the file containing a read without a
  barcode rather than passing those reads through. For the table, the
  script gives Bismark only the tagged pairs and carries untagged pairs
  through separately. In both exact-tag selectors, that saves distinct
  untagged molecules E and H but also leaves a missing-tag copy of A.
- **A tag base error can cause a merge.** At F's endpoints, G's different
  tag is misread as F's at Q19. Keeping low-confidence tags as separate
  observations rescues G but also leaves a true low-Q copy of F. Q20
  applies only to the external UMI qualities in this experiment, not the
  alignments' base qualities. Bismark receives the tags in names and does
  not see the external UMI qualities.
- **Representative selection changes methylation even with the same
  families.** Bismark keeps the first tagged copy of A; the trial picks
  the one with higher template base quality. At the overlapping CpG
  chr1:143 in library A, the trial gives 3 methylated and 2 unmethylated
  observations, Bismark's selection gives 2 and 3, and the control gives
  2 and 2. Both mates cover that CpG, but each retained pair contributes
  at most one call. One PAT at first CpG 6 changes from `CCCCCCC` to
  `CCCTCCC` when the first copy is used.

**Keep this an evaluation.** Exact tags resolve the intended coordinate
collision, but the apparent recovery of all eight molecules hides one
wrong merge and one extra copy. This demonstrates failure modes; it
does not estimate their prevalence, measure performance or storage, or
test replay of a UMI field. Next, compare these policies on an independent
library with repeated families and externally recorded tag qualities.
