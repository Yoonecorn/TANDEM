# TANDEM user manual

TANDEM turns dual-guide count data and supported endpoint results into reports. An endpoint is the visit you compare with a baseline. A construct is the ordered pair of guides introduced together. A genetic-interaction score describes the joint perturbation under one method's model.

Start with three steps. Install the software, run the supplied examples, and open a report. The examples use synthetic data, so you can learn the formats before preparing your own counts.

## 1. Install and run examples

Follow the [Apple Silicon installation guide](INSTALL-AND-EXAMPLES.md). When the installer finishes, stay in the TANDEM directory and run:

```sh
./run-examples.sh demo-results
```

The runner creates a new folder and checks the files in each report against its manifest. Run it again with a different folder name if `demo-results` already exists.

Open the first report in your default viewer:

```sh
open demo-results/01-observed/report/report.svg
```

| Example | What to look for |
| --- | --- |
| [01 · Observed counts](../examples/01-observed/) | A measured zero stays `OBSERVED` with value 0. Start here to see how source counts and visits are displayed. |
| [02 · Native GRAPE removal](../examples/02-native-removal/) | Ordered pair `A_B` appears as `REMOVED`. Its numeric report fields are null because GRAPE excluded it from its final fit. |
| [03 · Both endpoint methods](../examples/03-both-methods/) | Three synthetic cultures have matched baseline, day 1 and day 2 counts. GRAPE fits each visit against baseline. GEMINI uses an early group and two late groups. The report preserves both methods' identities and fields. |

## 2. Read the results

Each example contains an `input.json` and a `report/` folder. Examples that run the native engines also keep the original engine outputs beside the manifest.

| File inside `report/` | What it contains |
| --- | --- |
| `report.svg` | A plot of observed counts and selected native fields against recorded sample time. |
| `report.txt` | A text view of the report. |
| `longitudinal_values.tsv` | A table with one row per reported method, field, identity and sample or pooled group. Import it with tabs as the separator. Keep IDs as text. |
| `states_and_warnings.tsv` | Status and scope messages that explain unavailable results and withheld summaries. |
| `report_manifest.json` and JSON sidecars | Source and output hashes, guide and sample mappings, native provenance, and summary decisions. |

Compare rows using the `method`, `field`, `state`, `value`, `unit` and `source` columns together. Start with `state` when a value is absent.

| State | Meaning |
| --- | --- |
| `OBSERVED` | A source count was measured, including a measured zero, or the method supplied an available result value. The row's `method` and `field` identify which. |
| `MISSING` | An observation is unavailable in its source. |
| `REMOVED` | GRAPE removed the ordered pair in its native analysis. |
| `MASKED` | GEMINI masked this field. Other fields for the same pair may be available. |
| `NOT_REQUESTED` | The workflow did not ask for this output. |
| `UNSUPPORTED_REPORTING_SCOPE` | The report preserves available records and withholds a complete-series summary for this input. |

Convergence and forced-result flags can accompany a numeric value. Read those flags before interpretation. Report manifests can include absolute paths. Review the provenance before sharing generated files.

### GRAPE and GEMINI answer different questions

GRAPE asks how far an ordered pair's observed response departs from its fitted additive expectation. It reports method-specific residuals and probabilities. Reciprocal groups such as `G01_G02` and `G02_G01` are distinct.

GEMINI fits gene effects together with factors for guides or guide pairs. The result uses a canonical pair ID such as `G01;G02` for the two orientations. The crosswalk retains ordered guide positions. The labels `ETP` and `LTP` group early and late samples. They do not supply elapsed time to the fit.

Keep the GRAPE `*.results.tsv` and `*.metadata.json` together. GEMINI's standard `gemini.json` includes its native scores, metadata and convergence. The reporter preserves fields and model-specific statistical meanings. Read GRAPE residuals and GEMINI scores on their own terms.

For GEMINI, `control` names the control target label. `nc_pairs` lists canonical pairs used to fit a significance null. Example 03 uses `NT` and nine synthetic null-fit pairs. Choose such controls and null pairs from your own study design. The GSE116198 workflow uses GEMINI scores without a significance fit.

## 3. Practice with a copied input

Copy the prepared observed-only example to a new folder. Keeping its manifest and table together lets the reporter resolve relative source paths.

```sh
mkdir practice-input
cp demo-results/01-observed/input.json demo-results/01-observed/counts.tsv practice-input/
python=.tandem/aarch64-apple-darwin/venv/bin/python
"$python" -B reporter/tandem_report.py practice-input/input.json practice-report
"$python" -B scripts/verify_report.py practice-report
```

Open `practice-report/report.svg` and compare it with the first example. This exercises the reporter directly with the same four observed measurements.

### Prepare your own study

Gather your source count table, the guide identities and positions for each construct, and a sample map. For endpoint reporting, also retain each method's original counts, settings and outputs. Work on a copy of the source files and keep their original identifiers.

1. Give each construct a unique ID. Record the two guide and target names in physical order.
2. Give each sample a unique name. Record the actual time in hours or days, the condition, culture, lineage, aliquot, reference and baseline sample ID. Use one time unit throughout. List any pooled sample members explicitly.
3. Make one count record per construct and sample in a JSON manifest. Each record binds a source TSV, its SHA-256 and the location of the measurement. In the copied fixture, `c0` at sample `T1_R1` uses data row 0, column `T1_R1`, identity column `gRNA` and `sample_column: null`. Row 0 is the first row after the header. The hash can be obtained with `shasum -a 256 practice-input/counts.tsv`.
4. Supply a nonnegative integer and state `OBSERVED` for a measured count. For an unavailable value in a generic report, use a null manifest value, a nonnumeric source token and the matching explicit `status` column in the source TSV row. Include that construct–sample record. A long TSV with one measurement per row can store a separate status for each measurement.
5. Keep the top-level fields from the [manifest example](../examples/01-observed/input-template.json). Use empty `runs`, `effects` or `reviews` arrays where appropriate. Read the [input contract](INPUT-CONTRACT.md) before building your manifest.

The generic reporter reads explicit manifests. It does not infer source bindings from row order. For method runs, use the [example runner](../scripts/run_example.py) and [combined example inputs](../examples/03-both-methods/) as command and format references. Choose control groups and visit comparisons appropriate to the experiment.

The separate [GSE116198 workflow](GSE116198.md) imports the exact two deposited gzip files, preserves the ordered source ledger, and produces compressed compact tables for each cell line.

## Common errors

| Problem | What to check |
| --- | --- |
| Missing tool or wrong architecture | Read the first failed check in the [installation guide](INSTALL-AND-EXAMPLES.md). Open a native Apple Silicon Terminal and use native Rust and Python. |
| Checksum or download failure | Retry the official download. Keep the integrity check enabled and confirm that your wheel or ICU4C archive matches the required version. |
| Python cannot import `rpds` | Use `.tandem/aarch64-apple-darwin/venv/bin/python` instead of a global interpreter. Review `.tandem/aarch64-apple-darwin/logs/python.log`. |
| `OrderingProvider` | Re-run the installer so it checks the pinned private ICU4C archives and rebuilds GEMINI. |
| Source hash or locator mismatch | Confirm the source file, exact sample name and data row. Update the manifest and mapping only when you have confirmed the intended source. |
| `NonConvergence` | Read the native diagnostics. Check the study design, selected samples and supported model settings. |
| Output folder already exists | Choose a fresh folder name. Partial output can contain diagnostics from a failed run. |
| Incompatible baseline or aggregation | Check the condition, culture, lineage, baseline and pooled members against the sample ledger. |

## Interpret within scope

TANDEM qualifies source-to-result traceability and deterministic replay under recorded conditions. The supplied examples validate software behavior using synthetic counts. The GSE116198 workflow checks computation on one deposited accession and two cell lines. Biological validation, cross-method concordance and calibrated temporal interaction estimates require other evidence.

Compare repeated reports at fixed source and output paths using the same checkout and interpreter. Moving files or changing the Git commit can change provenance hashes. The verifier checks report files against their manifest. See [reproducibility](REPRODUCIBILITY.md), [claims and limitations](CLAIMS-AND-LIMITATIONS.md) and the [manuscript](TANDEM-Manuscript.pdf) for the exact scientific scope.
