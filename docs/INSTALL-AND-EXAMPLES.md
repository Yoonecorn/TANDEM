# Install TANDEM on Apple Silicon

Open Terminal from Applications → Utilities. Run these checks before cloning.

```sh
uname -m
git --version
xcrun --sdk macosx --find clang
rustc --version
cargo --version
python3.11 --version
```

The first command should print `arm64`. The installer requires native Xcode Command Line Tools, Rust and Cargo 1.89 or newer, and native CPython 3.11 or 3.9. Prefer Python 3.11 for this guide. We validated the default install with Rust 1.100.0 and Python 3.11.18 on Apple Silicon M4 Pro running macOS 27.2.1 (26B131). Other macOS releases have no direct installation result in this package.

If the compiler lookup fails, install Apple's Command Line Tools through `xcode-select --install` and wait for macOS to finish. For Rust and Cargo, follow the [Rust installation guide](https://rust-lang.org/tools/install/) from a native Terminal. For Python 3.11, use a native Apple Silicon installation, such as the [Homebrew Python 3.11 formula](https://formulae.brew.sh/formula/python@3.11) if you already use Homebrew. Then open a new Terminal and repeat the checks.

Clone the public repository to a new directory.

```sh
git clone https://github.com/Yoonecorn/TANDEM.git tandem
cd tandem
./install.sh
```

The installer downloads ICU4C 78.1, a pinned Python wheel and Rust crates. It checks the ICU4C archive and Python wheel hashes and uses the locked Cargo dependencies. It keeps the build, environment and logs under `.tandem/aarch64-apple-darwin/`. If a download or build fails, use the log named in the error.

Run the included examples into a new folder and open the first report.

```sh
./run-examples.sh demo-results
open demo-results/01-observed/report/report.svg
```

The last terminal line starts with `Examples and verified reports:`. The optional output path must be a new folder whose parent already exists. Quoting paths with spaces keeps them together. Without an output argument, the runner uses a temporary directory. Continue with the [user manual](USER-MANUAL.md) to read the reports.

## Run the source tests

After installation, run the workspace tests with the same locked crates and ICU provider used by the installer.

```sh
state="$PWD/.tandem/aarch64-apple-darwin"
TANDEM_ICU_LIB_DIR="$state/icu-78.1/lib" CARGO_HOME="$state/cargo" CARGO_TARGET_DIR="$state/build" \
  cargo test --workspace --locked --offline --target aarch64-apple-darwin
"$state/venv/bin/python" -B -m unittest discover -s reporter/tests
```

The default tests use bundled synthetic fixtures. The separately documented GSE116198 workflow requires the external GEO deposits.

## Select another Python executable

Set `TANDEM_PYTHON` when the native Python executable has a different name or location. Replace the sample path with the absolute path to your installed interpreter.

```sh
TANDEM_PYTHON=/path/to/python3.11 ./install.sh
```

## Advanced offline installation

Provision the official ICU4C archive, a matching pinned ARM64 Python wheel and a complete Cargo cache on a connected Mac. Use absolute paths in the command below. All three resources are needed for a fresh offline install.

```sh
TANDEM_ICU_ARCHIVE=/path/to/icu4c-78.1-sources.tgz \
TANDEM_WHEELHOUSE=/path/to/wheels \
TANDEM_CARGO_HOME=/path/to/cargo-cache \
TANDEM_OFFLINE=1 ./install.sh
```
