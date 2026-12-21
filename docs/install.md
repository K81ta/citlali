# Install CITLALI

CITLALI is one native executable. The same program prepares the reference, maps reads, writes results, and screens methylation end settings.

Bioconda is not currently available. If there is no native release for your system, [build from source](#build-from-source).

## Install a native release

Visit [GitHub Releases](https://github.com/K81ta/citlali/releases) and choose the archive for your platform. Compare its SHA-256 digest with `SHA256SUMS`, then extract the archive.

| Archive | Platform |
| --- | --- |
| `citlali-linux-x86_64.tar.gz` | Linux on Intel or AMD |
| `citlali-linux-arm64.tar.gz` | Linux on ARM, including Linux containers on Apple silicon |
| `citlali-macos-arm64.tar.gz` | Mac with Apple silicon |
| `citlali-macos-x86_64.tar.gz` | Mac with an Intel processor |
| `citlali-windows-x86_64.tar.gz` | Windows on Intel or AMD |

From the extracted directory, run `./citlali --version` on Linux or macOS, or `.\citlali.exe --version` in Windows PowerShell. Use that executable or add its directory to `PATH` before following the examples. The archive contains the executable and license notices, not example data.

For analysis, use a computer with **at least 16 GB of installed RAM**. That is a machine requirement, not a request to give the entire machine to CITLALI. See [memory and scratch space](guide/results.md#memory-budget).

## Build from source

To build CITLALI, install Rust with rustup and a C compiler. The checkout pins the Rust toolchain in `rust-toolchain.toml`. Cargo builds the bundled Zstandard library; leave `ZSTD_SYS_USE_PKG_CONFIG` unset to use it. Clone the repository and install the executable:

```sh
git clone https://github.com/K81ta/citlali.git
cd citlali
cargo install --path . --locked
citlali --version
```

Use the installed executable on your `PATH` and follow the [WGBS workflow](get-started.md) from your analysis directory. Building the documentation or installing downstream tools is not required.
