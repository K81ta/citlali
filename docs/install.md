# Install CITLALI

The release archive contains a standalone executable and a small example. You can run the analysis and open its report without installing Rust, Python or another aligner.

## Use a prebuilt archive

Choose a version on [GitHub Releases](https://github.com/K81ta/citlali/releases). Match the archive to the computer that will run the analysis. On a cluster, check the compute node architecture.

| System | Archive |
| --- | --- |
| Linux, Intel or AMD 64-bit | `citlali-linux-x86_64.tar.gz` |
| Linux, ARM64 | `citlali-linux-arm64.tar.gz` |
| macOS, Apple silicon | `citlali-macos-arm64.tar.gz` |
| macOS, Intel | `citlali-macos-x86_64.tar.gz` |
| Windows, x86-64 | `citlali-windows-x86_64.tar.gz` |

Extract the archive and enter the directory containing the executable and `example/`. Add this directory to your search path for the current terminal session. On Linux or macOS, use these commands.

```sh
export PATH="$PWD:$PATH"
citlali --version
```

On Windows, use PowerShell in the extracted directory.

```powershell
$env:Path = "$PWD;$env:Path"
citlali --version
```

Check the executable version and the two file format versions before [running the tutorial](get-started.md). If you move the executable to a permanent location, keep the example directory for testing future upgrades.

## Build from source

Use Rust 1.91 or newer with Cargo and a C compiler. From a checkout of the version you want to use, install the executable into Cargo's binary directory.

```sh
cargo install --locked --path . --bin citlali
```

For a local build that stays in the checkout, use the release profile. The following commands make that build available in a Unix shell.

```sh
cargo build --release --locked --bin citlali
export PATH="$PWD/target/release:$PATH"
citlali --version
```

Record the Git commit for a development build. Multiple commits can report the same package version.

## Size a workstation or cluster job

For a full human library, budget for disk space as well as memory. In a run of [HG002 WGBS SRR13051103](https://www.ebi.ac.uk/ena/browser/view/SRR13051103) with CITLALI 0.6.0, the original 57,642,732 pairs occupied 7.88 GB as compressed FASTQ. Preparing GRCh38 with both the methylation and ordinary DNA indexes took 8.61 GB on disk. Temporary files reached 17.00 GB at the largest sampled point. The final BAM, index, fragment archive, coverage tables and reports together took 17.61 GB. Temporary space varies with the library and the requested outputs. Allow room for the temporary and final files to overlap.

We tested that workload on a larger Linux host with a 13 GiB memory limit for the job, including the file cache, and swap disabled. That leaves about 2 GB for the system on a 16 GB PC. Reference preparation and mapping from raw FASTQ both completed after clearing the relevant files from cache. The static Linux build reached 5.03 GB peak resident memory while preparing the reference with 10 threads and 6.70 GB while processing the raw reads with 16 threads. Total memory charged to the job reached the limit as the cache filled. Use the scheduler's memory accounting as well as peak RSS to decide how many jobs to run together.

### Run several samples on one host

Use a separate invocation and output directory for each sample. Jobs using the same reference can read the same prepared directory. Start with one job and measure its memory and temporary space before running several at once. For overlapping runs, divide the CPUs and set [`--mem` per process](troubleshooting.md#size-a-cluster-job). Automatic detection cannot reserve capacity for a second process that has yet to start.

In one test, two jobs shared a 13 GiB limit. We assigned eight physical cores to each, set `-t 8 --mem 6656MiB` per job and used separate temporary directories. Each processed one million pairs. Both finished together in 33.26 seconds, compared with 35.99 seconds running them one after the other on all 16 cores. This test used small inputs. Full libraries can require substantially more space and time for sorting.

### Earlier measurements for individual indexes

The following measurements come from the [PR #370 benchmark](https://github.com/K81ta/citlali/pull/370) at commit `ac130e1` on an AMD Ryzen 9 9950X. Each row describes a reference prepared for one mode. Disk includes the prepared reference and index. Peak resident memory (RSS) and disk use decimal GB.

| Reference and mode | Disk | Prepare peak RSS | Prepare, 16 threads | 4 threads | 1 thread | Map peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| GRCh38 WGBS | 6.2 GB | 5.0 GB | 13.4 s | 25.3 s | 73.3 s | 6.2 GB |
| GRCh38 DNA | 3.9 GB | 5.1 GB | 9.6 s | 15.0 s | 36.4 s | 4.0 GB |
| GRCm38 WGBS | 5.6 GB | 4.5 GB | 11.9 s | 22.3 s | 64.8 s | 5.6–5.7 GB |
| GRCm38 DNA | 3.5 GB | 4.5 GB | 8.6 s | 13.4 s | 32.6 s | Unmeasured |

Preparation ran once per thread count. Mapping used 100,000 read pairs per library and a 12 GB memory budget. The human samples were WGBS and ordinary DNA. The mouse methylation runs used PBAT libraries with the same index used for WGBS.

## Upgrade a prepared reference

Run `citlali --version` to see the formats your executable reads. The reference version is also in `manifest.json` under the prepared directory.

| Reference | Compatibility with CITLALI 0.6 |
| --- | --- |
| Format 5, `meth` with `CTLMETH1` | Use for any supported methylation library. |
| Format 5, `dna` with `CTLDNA01` | Use for ordinary DNA. |
| Pre-0.5 references, including Format 4 | Rebuild from the original FASTA. |
| Older q-gram DNA indexes, including development builds marked Format 5 | Rebuild the DNA index even if the manifest version matches. |

Prepare a new directory and keep the old one while earlier jobs still depend on it. Omit `-i` to build both indexes.

```sh
citlali prepare genome.fa.gz -o refs/genome-v06
```

Saved mappings have a separate format, currently 9. Keep the producing executable and matching reference if you plan to [re-export older runs](troubleshooting.md#recover-a-run).
