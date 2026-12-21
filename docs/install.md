# Install CITLALI

CITLALI is one native executable. The same program prepares the reference, maps reads, writes results, and screens methylation end settings.

CITLALI is currently available from source. No public binaries or Bioconda package are available yet.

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
