# TANDEM

TANDEM helps researchers trace genetic-interaction results from dual-guide CRISPR screens back to the measured counts. It keeps the order of the two guides, the sample information, and the source records for each result.

- **GRAPE** fits an additive expectation for each ordered target pair and reports how the observed result differs from that expectation.
- **GEMINI** models gene effects and guide-related variation. It reports one canonical gene-pair identity for reciprocal target orders.
- **The TANDEM reporter** shows where each method's results came from and distinguishes observed zeros, missing counts, exclusions, and masked fields.

The methods produce separate scores and statistical outputs. The reporter supports observed-data summaries and endpoint interpretation. Biological accuracy, method agreement and temporal interaction estimates are outside this qualification.

## Quick start

Use a native Terminal on an Apple Silicon Mac. Install Git, the Xcode Command Line Tools, Rust and Cargo, and native Python 3.11 before starting. The [installation guide](docs/INSTALL-AND-EXAMPLES.md) lists exact requirements and how to check them.

```sh
git clone https://github.com/Yoonecorn/TANDEM.git tandem
cd tandem
./install.sh
./run-examples.sh demo-results
open demo-results/01-observed/report/report.svg
```

Use a new folder name for each run. Installation puts build files and the Python environment inside the checkout. The examples include an observed zero, a GRAPE removal, and separate GRAPE and GEMINI results from shared synthetic counts.

The tested native setup is Apple Silicon M4 Pro with macOS 27.2.1, Rust 1.100.0 and CPython 3.11.18. The installer requires Apple Silicon. The installation guide documents Python selection and the supported package inputs.

## Documentation and citation

- [User manual](docs/USER-MANUAL.md) for worked examples, input preparation, output interpretation, and troubleshooting.
- [Input contract](docs/INPUT-CONTRACT.md) for exact source bindings and native run mappings.
- [GSE116198 guide](docs/GSE116198.md) for the accession-specific workflow using separately obtained processed data.
- [Manuscript PDF](docs/TANDEM-Manuscript.pdf) for design, real-data qualification, benchmarks and upstream references.
- [Citation metadata](CITATION.cff) for citing the software and the exact Git commit used in your work.

The manuscript describes the frozen E10 scientific implementation. This repository packages that implementation with Apple Silicon installation instructions and the validated synthetic examples.

## License and attribution

First-party TANDEM code is available under [MIT](LICENSE-MIT) or [Apache-2.0](LICENSE-APACHE). GRAPE, GEMINI, ICU4C and the bundled Python sources retain their upstream license terms. See [copyright and attribution](COPYRIGHT), [third-party notices](notices/), and [Python vendor notices](reporter/SOURCE-NOTICES.txt).
