# Review and export results

Open `citlali.html` for an overview. Keep `citlali.json` for comparisons across samples and the original `mapping.citlali-fragments` file for recounting. The [example report](../assets/examples/directional-wgbs.html) shows the layout for paired WGBS.

## Check the library before using the counts

### Mapping and strand balance

Compare the mapped fraction with the share of mapped fragments at MAPQ 20 or higher. A large difference means many fragments have a reported location with limited support. Check reference choice, contaminants, read quality and library orientation before interpreting an increase in mapped yield.

In **Bisulfite strands** (shown in `citlali.html` for `-d non-directional` runs), compare OT and OB for a directional library, or CTOT and CTOB for PBAT. Directional and PBAT runs record these counts in `citlali.json` under `mapping_summary.bisulfite_strands`. A mixed library can contribute to all four. The percentages use classified fragments. Split placements, ties and low-confidence placements remain unclassified. Inspect that count too. A run restricted to one orientation can only classify the allowed strands. If you suspect a mixed protocol, check a non-directional subset.

### Conversion and controls

Use the methylated (M) and unmethylated (U) counts in each context. The reported methylation percentage is 100 × M / (M + U). An unresolved call contributes to neither count.

- **Unmethylated lambda.** If you included the control [in the reference](map.md#include-controls-before-indexing), estimate conversion as 100 × U / (M + U) on that contig. Check the denominator and context before comparing batches.
- **Methylated pUC19.** For a CpG-methylated control, check the fraction of CpG calls retained as methylated. Confirm the expected state from your control preparation. Do not pool its CpGs with an unmethylated control.
- **Sample CHH.** H means A, C or T. In samples expected to have little non-CpG methylation, elevated CHH can flag incomplete conversion. Genuine non-CpG methylation can also raise this value. Use controls and comparable tissue samples to distinguish the two.

Small controls can fall outside the HTML table, which shows up to 40 contigs. Look them up by name in `execution_summary.per_contig.contigs` in the JSON. Compare control depth as well as rates. A missing control or zero calls gives no conversion estimate.

### Duplication and depth

The duplicate percentage uses fragments eligible for grouping. Check how many were eligible, how many groups remain and how many CpGs have sufficient molecular depth for your analysis. Deep read coverage can come from repeated sequencing of a small number of molecules. For assays with fixed boundaries, review the [RRBS guidance](map.md#rrbs) before interpreting apparent duplication.

### Physical length and end bias

Compare the length distribution with the library size selection, allowing for adapters in any laboratory size measurement. Check the fraction with a resolved physical length. A peak of short inserts predicts frequent read-through. Long inserts with an unsequenced middle can be underrepresented in the resolved subset.

In **M-bias**, compare each end with the interior of the same mate and context. Hover over points or open the table to inspect counts. A single noisy cycle with few observations is weak evidence for a cut. A sustained shift shared by the start of one mate and the far end of the other suggests a physical end effect. [Choose trim or ignore](read-ends.md) according to whether the bases affect placement.

## Export

Use `citlali export` with the original prepared reference and a fresh output directory. The fragment file preserves the mapping decisions, so you do not need the FASTQs for these changes.

| What needs to change? | Action |
| --- | --- |
| Exclude additional bases from counting | Export with `--ignore` or `--ignore-3p`. An explicit length replaces the saved value. Use zero to clear it. |
| Count the 3′ exclusion from a physical end | Export with `--end-3p fragment`. This affects the ignore window only. |
| Write different tables or regenerate a BAM | Export with `--emit` and the full list of desired products. |
| Compare grouping policies | Export with `--no-dedup` or restore coordinate grouping with `--dedup`. |
| Omit M-bias profiles | Export with `--no-mbias`. Omit that option to include profiles when computing methylation. |
| Correct sample or read-group metadata | Export with `--sample`, `--library`, `--rg` or `--platform`. |
| Change the reference, orientation, adapters or trim | Map the original FASTQs again. |

### Recount the tutorial sample

Try excluding four bases from the affected physical end in the [tutorial](../get-started.md). Request both strand-specific and merged coverage.

```sh
citlali export results/example/mapping.citlali-fragments -r refs/example \
  --ignore 0,4 --ignore-3p 4,0 --end-3p fragment \
  --emit coverage,merged-coverage -o results/recount
```

The mapped count stays at 7,995. CpG calls fall from 8,546 to 8,262, of which 5,753 are methylated. The fraction rises to 69.6% because the excluded observations were predominantly unmethylated. Inspect how many calls you lose when choosing an exclusion. The goal is to remove a documented artifact, regardless of which way the percentage moves.

### Decide what to keep

An explicit `--emit` list replaces the defaults. Include `bam` if you also need alignments. Request `fragment-length-methylation` during export to compare CpG counts across length bins. The [output reference](../reference/outputs.md) describes all formats.

The original run saves a fragment file even when you request only coverage. Use `--no-fragments` during mapping to save disk space once you have settled the settings. Without that file, a later recount requires remapping. An export does not create another archive, so retain the original alongside its reference and software version.
