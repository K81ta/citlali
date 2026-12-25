# Install CITLALI

CITLALI is one native executable. The same program prepares the reference, maps reads, writes results, and screens methylation end settings.

Bioconda is not currently available. If there is no native release for your system, [build from source](#build-from-source).

## Install a native release

This site documents the current source on `main`. If you installed a release, run `citlali --version` and use the `docs/` directory at the matching [release tag](https://github.com/K81ta/citlali/tags).

Visit [GitHub Releases](https://github.com/K81ta/citlali/releases) and choose the archive for your platform. Compare its SHA-256 digest with `SHA256SUMS`, then extract the archive. Extracting `citlali-<platform>.tar.gz` creates a `citlali-<version>-<platform>/` directory containing the executable, `LICENSE`, `THIRDPARTY.yml`, and `example/`.

| Archive | Platform |
| --- | --- |
| `citlali-linux-x86_64.tar.gz` | Linux on Intel or AMD |
| `citlali-linux-arm64.tar.gz` | Linux on ARM, including Linux containers on Apple silicon |
| `citlali-macos-arm64.tar.gz` | Mac with Apple silicon |
| `citlali-macos-x86_64.tar.gz` | Mac with an Intel processor |
| `citlali-windows-x86_64.tar.gz` | Windows on Intel or AMD |

From that directory, run `./citlali --version` on Linux or macOS, or `.\citlali.exe --version` in Windows PowerShell. Use that executable or add its directory to `PATH` before following the examples. The `example/` directory holds a small dataset for the [first run](get-started.md).

For analysis, use a computer with **at least 16 GB of installed RAM**. That is a machine requirement, not a request to give the entire machine to CITLALI. See [memory and scratch space](guide/results.md#memory-budget).

## Build from source

To build CITLALI, install Rust 1.91 or newer and a C compiler. Rustup is optional. Cargo builds the bundled Zstandard library; leave `ZSTD_SYS_USE_PKG_CONFIG` unset to use it. Check out a release tag and install the executable:

```sh
git clone --branch v0.4.0 --depth 1 https://github.com/K81ta/citlali.git
cd citlali
cargo install --path . --locked
citlali --version
```

Replace `v0.4.0` with the release tag you want to build. Older tags, including `v0.4.0`, pin a toolchain when using rustup. To select an already installed, supported toolchain for an older tag, use `cargo +<toolchain> install --path . --locked`.

The checkout contains the same `example/` as the release archives. Stay in it for the [first run](get-started.md). Building the documentation or installing downstream tools is not required.
