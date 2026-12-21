# Reference Preparation

`citlali prepare` creates canonical reference data plus the coordinate indexes selected for DNA and/or methylation.

```mermaid
flowchart LR
    accTitle: Reference preparation
    accDescr: FASTA supplies canonical reference data and DNA/C2T/G2A coordinate indexes with one canonical identity.
    fasta["FASTA"] --> canonical["Canonical reference"]
    canonical --> indexes["DNA / C2T / G2A<br/>coordinate indexes"]
```

## Prepare a reference

| Command | Components |
| --- | --- |
| `citlali prepare reference.fa.gz -o ref/reference` | Canonical sequence and DNA, C2T, and G2A indexes for both workflows |
| `citlali prepare reference.fa.gz -o ref/reference --indexes dna` | Canonical + DNA only |
| `citlali prepare reference.fa.gz -o ref/reference --indexes meth` | Canonical + C2T/G2A only |

The FASTA path is positional. An explicit output directory is required through `-o` or `--out`. Use `-i` or `--indexes` to specify a comma-separated list. Omitting it builds `dna,meth`.

If mapping reports an incompatible search index, run `citlali prepare` with the original FASTA and a new output path. Pass the new directory to `citlali run` with `-r`. Keep the original reference and the executable that wrote any saved fragment artifacts until you have exported the results you need. See [artifact compatibility](../reference/compatibility.md#initial-010-versions).

## FASTA requirements

- Plain or gzip-compressed FASTA is accepted. CITLALI detects compression from file content.
- Contig identifiers must be non-empty, unique, and valid SAM reference names.
- Unsupported sequence bytes stop preparation.

## Resources

| Option | Controls |
| --- | --- |
| `--mem SIZE` | Construction memory budget, including the canonical reference, indexes being built together, and worker stacks |
| `--threads N` | CPU ceiling, subject to available CPUs and memory |

When `--mem` is omitted, preparation uses the same [automatic memory budget](results.md#memory-budget) as mapping and export.

Construction uses the largest selected index's worst-case size to determine its memory floor. If the budget is below that floor, preparation reports an error. When the budget and worker count allow it, construction builds multiple indexes together. The completed components and their checksums are independent of the memory budget and worker count.

## Construction and retry

```mermaid
flowchart TD
    accTitle: Fresh reference preparation
    accDescr: Each invocation builds a private temporary artifact, writes the final manifest after the requested search components finish, and publishes the directory atomically without replacing an existing target.
    start["prepare"] --> temp["Unique temporary artifact in output parent"]
    temp --> canonical["One FASTA stream -> canonical files"]
    canonical --> build["Build selected coordinate indexes within the resource budget"]
    build --> manifest["Write final manifest once"]
    manifest --> publish["Atomic no-replace publication"]
```

??? info "Retry rules"
    An unsuccessful invocation cleans up its temporary artifact. A retry starts again from the FASTA. Memory and thread settings may change on the retry.

    One preparation owns a target at a time. Later invocations use the same sibling lock file. A process killed during preparation can leave its private temporary directory behind.

!!! warning "Completed targets are immutable"
    Publication never replaces an existing file, directory, or symlink at the requested output path. For a different completed reference, choose another output path or remove an obsolete completed artifact explicitly.

Mapping opens the canonical reference and the indexes for the selected analysis mode. Export opens the canonical reference and checks its identity and contig dictionary against the saved fragment artifact. [Prepared reference format](../reference/reference-artifact.md)
