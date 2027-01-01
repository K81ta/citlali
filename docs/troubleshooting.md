# Troubleshooting

Read the final error on standard error and keep the full command. Check `citlali --version` on the machine that ran the job. If the job finished but the counts look unexpected, start with the [QC checklist](guide/results.md#check-the-library-before-using-the-counts).

## Match an error to a fix

The first column gives searchable excerpts. Paths, record numbers and format versions vary by run.

| Error text | Likely cause | Fix |
| --- | --- | --- |
| `--filter-non-conversion` required | A threshold or context was supplied alone. | Enable the filter explicitly or remove all overrides for QC alone. |
| `requires a methylation library and at least one methylation output` | A DNA archive or BAM-only output was selected. | Use a methylation archive and include a product such as `coverage`. |
| `expected a positive decimal` or `rate is too precise` | The rate is out of range or cannot be represented exactly. | Use `0.5` or `50%` for one half. Bare `50` is out of range. |
| `expected a positive integer` | The retained count is zero, signed, fractional or too large. | Use digits only, for example `5`. |
| `output already exists` | The destination contains results or is a file. | Give `-o` a new or empty directory. Keep earlier results for comparison. |
| `unsupported prepared reference format` | The executable cannot read this generation of reference. | [Prepare a new directory](install.md#upgrade-a-prepared-reference) from the original FASTA. |
| `cannot read search index` | The selected mode's index is missing or inaccessible. | Check `-r`, permissions and the indicated file. Rebuild with `-i meth` or `-i dna` if omitted. |
| `FASTQ file counts differ` | The lane lists have different lengths. | Supply one R2 file for every R1 file in matching order. |
| `R1 and R2 read names differ at pair` | Mates are out of sync or drawn from different lanes. | Check the reported pair in both files. Restore synchronously filtered pairs or the original FASTQs. |
| `R1,R2 lengths require paired input` | A single-end run received two lengths. | Use a single integer or supply the missing mate. |
| `--ends requires --trim-range` | A calibration sweep has no range. | Add a range such as `--trim-range 0:12:2` or omit `--ends` for a profile. |
| `only bam can be written for a DNA library` | The requested output requires converted reads. | Use `--emit bam` for ordinary DNA. For converted DNA, check the original mapping mode. |
| `FragmentRecord artifact reference mismatch` | The saved mapping and reference disagree. | Find the original reference, including control sequences and contig order. |
| `this fragment file uses format` | The archive was written with an incompatible release. | Export with the producing release or remap the FASTQs. |

## Check unexpectedly low methylation coverage

Check **Evaluated** and **Excluded** under methylation. If all representatives were excluded, coverage and PAT can be empty even with a populated BAM and unchanged M-bias. The CpG report still lists reportable reference positions with zero counts. Re-export without any filter options to recover unfiltered methylation from the archive.

A large **<5 sites** count means many representatives have little callable evidence. Compare CH and CpY, read lengths, excluded ends and placement confidence. These molecules remain in the denominator of the fixed flagged shares. Inspect [matched exports](guide/results.md#interpret-molecule-retention) before adjusting thresholds.

## Size a cluster job

Start with the [measured memory and disk use](install.md#size-a-workstation-or-cluster-job). Reserve space for the prepared reference, final outputs and sorting files separately. For example, with eight allocated CPUs, 16 GiB of RAM and writable local scratch, requesting five mapping threads leaves room for one thread to order output and up to two to write temporary sort files.

```sh
mkdir -p "$PWD/scratch"
citlali run meth -r refs/genome -1 R1.fastq.gz -2 R2.fastq.gz \
  -d directional -t 5 -m 12GiB -T "$PWD/scratch" -o results/libA
```

- **Memory.** `-m` sets a working budget. Leave headroom for process overhead and other programs. Size suffixes use powers of 1024, and a bare integer specifies bytes. Use `-m 12000000000` to request a working budget of 12 decimal GB. CITLALI can reduce the requested budget when it detects a tighter limit. Reduce concurrency if several samples share a node.
- **Threads.** `-t` requests mapping threads. CITLALI caps the request at the number of available CPUs, which is also the default. After this cap, sorting can use up to one background writer for two requested threads and up to two writers for three or more. With one thread, sorting writes files synchronously. A tight memory budget can further reduce the number of mapping threads. When multiple mapping threads run, one extra thread orders output. Check both peak RSS and the memory charged to the job, including the file cache, before increasing parallelism.
- **Temporary storage.** `-T` must point to an existing writable directory. Substitute your scheduler's local scratch path when available. Without `-T`, temporary files go beside the output. If sorting runs out of space, check both scratch and the destination quota.

On Linux, CITLALI estimates the memory available at startup. When other jobs share a parent cgroup limit, it counts their current usage against that limit. It treats clean, inactive file pages as reclaimable when the kernel reports enough detail. Dirty pages, shared memory and anonymous allocations still count. Reserve extra room if those jobs can grow or if the scheduler protects their cache with `memory.min`. Give concurrent runs separate memory limits where possible.

## Recover a run

If mapping completed and you still have `mapping.citlali-fragments`, recreate missing products in a fresh directory.

```sh
citlali export results/libA/mapping.citlali-fragments -r refs/genome \
  --emit bam,coverage -o results/libA-restored
```

After some late failures, CITLALI prints `Recovered completed fragment archive` followed by a path next to the intended output directory. Substitute that exact path for the first argument above. Repeat any [export options](guide/results.md#export) needed to match the original products. Compare the new report with your run log before deleting any inputs.

An interrupted mapping job may leave no complete archive. If you used `--no-fragments` or lost the file, restart from the FASTQs. A BAM alone cannot serve as input to `citlali export`.

## Pin a pipeline version

For a v0.x workflow, pin an exact release tag and archive checksum, or a full source commit and locked build. Save the output of `citlali --version`, the FASTA checksum, lane order, commands and sample metadata. Keep the prepared reference with the compatible executable. Before changing versions, run the [bundled example](get-started.md) and compare a representative library's coverage and QC with the previous run.
