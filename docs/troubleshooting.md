# Troubleshooting

## My input pairs do not match

CITLALI reads R1 and R2 together; it does not repair or re-pair separate files. If it reports an identifier mismatch or one mate file ending first, check that the files are the two mates **from the same library in the same order**, not two runs of R1. If one file was sorted or filtered independently, start from the matched originals or regenerate both together. When the header declares `/1`, `/2`, or an Illumina read number, it must agree with `-1` or `-2`. Do not supply the same file twice: distinct paths can still refer to one file, for example through a symlink. For malformed FASTQ content, the error gives the path and the record number within that file.

## The run finished, but mapping or CpG coverage is unexpected

Open `citlali.html` and check the number of input and mapped **pairs** and the library direction. Compare the direction with the library protocol using the [orientation table](guide/run.md#library-settings). A wrong direction can still produce mapped reads. If it was wrong, rerun the FASTQs with the correct `-d` in a **new** output directory; exporting the old placement does not fix it. Do not choose a protocol solely by the highest mapping rate.

- **No coverage file:** check the mode and selected outputs. DNA and methylation BAM-only runs do not write coverage. [Export coverage](guide/results.md#export) from a saved methylation run if needed.
- **Coverage file exists but is empty or smaller than expected:** look at mapped fragments, molecule groups and callable CpGs. A mapped base may not be eligible after grouping, end exclusions, correspondence or confidence checks. See the [counting rules](reference/methylation.md#counting-rules).
- **An end looks biased:** check in the M-bias charts how many calls the biased positions have. The [calibration guide](guide/calibrate.md) explains how to compare alternative end settings and distinguish read-through 3′ ends.

## A job runs out of memory or temporary disk

If the error names memory, check the physical RAM, the allocation for this job/container, and any explicit `-m` limit. The **16 GB machine minimum** is distinct from the [application budget](guide/results.md#memory-budget). Do not set the budget equal to all installed RAM. Select only the required indexes at preparation (`-i meth` or `-i dna`); if necessary increase the job allocation or, for preparation or mapping, reduce worker concurrency with `-t`. The reference and required indexes still have to fit.

If a write fails for lack of disk space, check **both the output filesystem and scratch**. By default scratch is beside the output. For mapping or export, pass `-T` followed by an **existing writable directory** with enough free space to hold temporary sort files. The final BAM, saved fragments and reports still need space at `-o`. Moving scratch does not move final outputs. Correct the space or permissions, then retry. If the error names a [recovered fragment archive](reference/fragment-artifact.md), use `citlali export` to regenerate the outputs without remapping.

## The reference or output cannot be opened

| Symptom | What to do |
| --- | --- |
| Output path exists | The output path must be new or an existing empty directory; non-empty directories and existing files are refused. Reuse a completed reference with `-r`; for a new preparation, run, or export choose a new or empty output path. |
| Preparation stopped before completing | Rerun from the FASTA. On Unix (including Linux and macOS), Ctrl-C and SIGTERM clean up the unfinished reference. A forced stop such as SIGKILL can leave a temporary directory; it is not a completed reference. |
| Invalid FASTA name or sequence | Check for empty, duplicate or invalid SAM contig names and unsupported sequence characters, then prepare again. |
| Cannot read a prepared reference | Pass the directory created by `citlali prepare` to `--ref`, not the FASTA or an individual index file. If the error names a file inside the correct directory, check that the file exists and is readable. |
| Required index missing | Prepare the original FASTA in a new directory with `--indexes dna` for `run dna`, or `--indexes meth` for `run meth` and `calibrate meth`. Use the new directory with `--ref`. Export does not require search indexes. |
| Incompatible index | Rebuild the prepared reference from the original FASTA in a new directory. |
| Cannot read a FASTA or fragment file | Check the path and permissions of the file named in the error. For `export`, use the saved `.citlali-fragments` file, not the run directory. |
| Export rejects the reference or fragments | Use the matching prepared reference and an intact completed fragment file, not a similarly named assembly or a partial file. See [compatibility](reference/compatibility.md). |
| No saved fragments after a successful run | If you used `--no-fragments`, the placement was not saved. Rerun the FASTQs without it to enable later export. |
