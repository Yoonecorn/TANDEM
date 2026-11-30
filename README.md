# TANDEM

Dual-guide CRISPR screens test how perturbing two genes together changes a cellular phenotype. A reported gene-pair result may summarize several guide constructs, and the analysis method determines how those constructs are grouped. TANDEM links GRAPE and GEMINI results back to the recorded guide positions, sample groups, and measured counts. Researchers can check what each result represents before interpreting it or choosing pairs for follow-up.

## Key features

- **Trace results to their source.** Follow a reported pair to its linked guide constructs, count records, and baseline or endpoint samples.
- **Read values and their states together.** Distinguish a measured zero, a missing observation, a removed GRAPE pair, and a masked GEMINI field.
- **Inspect reports in a browser or spreadsheet.** The bundled examples produce SVG plots, tab-separated tables, and JSON files with source and output checksums.

## How GRAPE, GEMINI, and TANDEM work together

Start with a count table, the identities and positions of both guides in each construct, and a sample map. GRAPE and GEMINI can use the same selected counts, with each method applying its own processing.

| Component | What it does |
| --- | --- |
| **GRAPE** | Fits an additive expectation and reports how the observed response differs from it. It retains target order when reporting a pair. |
| **GEMINI** | Models gene effects and guide-related variation. It uses one canonical gene-pair identity for both target orders. |
| **TANDEM reporter** | Links each method's results to the source observations and preserves its scores, statistical fields, and result states alongside its method name. It can also report observed counts alone. |

## Quick Start

Open a native Terminal on an Apple Silicon Mac. Before running these commands, check Git, Xcode Command Line Tools, Rust and Cargo, and native Python 3.11 using the [installation guide](docs/INSTALL-AND-EXAMPLES.md). For the private repository, you need read access and [GitHub HTTPS authentication](https://docs.github.com/en/authentication/keeping-your-account-and-data-secure/about-authentication-to-github#https).

```bash
git clone https://github.com/Yoonecorn/TANDEM.git tandem
cd tandem
./install.sh
./run-examples.sh demo-results
```

When you see `Examples and verified reports:`, open `demo-results/01-observed/report/report.svg` in your browser. The three synthetic examples show an observed zero, a native GRAPE removal, and separate GRAPE and GEMINI results from shared counts. Use a new output folder name if you run the examples again. The build files and Python environment stay inside the checkout.

## Validation on GSE116198

TANDEM was tested on deposited CRISPR interference data from K562 and Jurkat cells. The ledger retained 1,044,484 ordered constructs and all 20 measurement columns. In Jurkat, 44,747 constructs with missing selected counts remained traceable after exclusion from both method inputs. The results establish computational traceability and reproducibility for the tested profiles. The [GSE116198 guide](docs/GSE116198.md) describes the workflow and the two separately downloaded inputs.

## Platform and scientific scope

The installer requires native Apple Silicon. The online setup was tested on an M4 Pro with macOS 27.2.1, Rust 1.100.0, and CPython 3.11.18. See the [installation guide](docs/INSTALL-AND-EXAMPLES.md) for Python selection and offline installation.

Interpret each method's results under its own model. Biological accuracy, cross-method agreement, and temporal interaction estimates are outside this validation. See [claims and limitations](docs/CLAIMS-AND-LIMITATIONS.md).

## Documentation, citation, and licenses

- [User manual](docs/USER-MANUAL.md) for input preparation, worked examples, interpretation, and troubleshooting.
- [Input contract](docs/INPUT-CONTRACT.md) for the exact file formats and source mappings.
- [Manuscript PDF](docs/TANDEM-Manuscript.pdf) for the design, real-data validation, and upstream references.
- [Citation metadata](CITATION.cff) for citing TANDEM. Record the commit you used in your analysis.

TANDEM's first-party code is available under [MIT](LICENSE-MIT) or [Apache-2.0](LICENSE-APACHE). Upstream components retain their own license terms. See [copyright and attribution](COPYRIGHT), the [third-party notices](notices/), and the [Python vendor notices](reporter/SOURCE-NOTICES.txt).
