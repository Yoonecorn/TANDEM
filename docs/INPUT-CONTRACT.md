# Observed-report input contract

Schema identifier: tandem-observed-report-input-1. The exact executable validation contract is build() in reporter/tandem_report.py; there is no separate input.schema.json file. Unknown/missing keys and duplicate JSON keys are rejected. See the portable example input-template.json files for complete small inputs and explicit run mappings.

Top-level keys: schema, study, time_unit, constructs, samples, counts, runs, effects, reviews, provenance. time_unit is hour or day; actual sample times are finite and nonnegative.

Construct keys: id, guide_a, guide_b, target_a, target_b, aliases, provenance. Ordered guide positions and targets are explicit; aliases are globally unambiguous. Sample keys: id, time, unit, condition, culture, lineage, aliquot, reference, baseline, provenance. Baseline must exist, precede or equal visit time and match condition/culture/lineage.

Every construct/sample combination requires a count record with construct, sample, value, state, source, locator. A source has path and sha256 (resolved relative to input manifest); locator has zero-based row, column, identity_column, sample_column. Wide tables use sample_column=null and column exactly equal to sampleID. Observed counts must exactly match nonnegative integer source tokens. Nonobserved counts require value=null, a nonnumeric source token such as an empty cell or `NA`, and a matching status. Signed numbers, fractions, scientific notation, NaN and infinity cannot mark a count as missing. Absence is never implicitly zero.

Each native run has id, method, result, metadata, counts, sample_map, settings, groups, mapping, column_bindings, reference, provenance. GRAPE uses exact result/metadata/count bindings, ordered identities and endpoint sample groups; its unused sample_map/settings are null. GEMINI uses original counts/sample-map/settings and standard output; metadata is null because standard output carries metadata. Complete mapping and column bindings must reconcile original identities and actual samples. Validate against reporter/gemini-standard.schema.json, reporter/gemini_semantics.py and reporter/grape-metadata-keys.json. Do not synthesize native output metadata or REMOVED flags.

The effects and reviews keys are required. Both lists may be empty. Effects must be source-bound observed common-baseline levels in a supported scale; reviews must describe observed origins. Neither can introduce experimental estimator outputs or replace native method meanings. All supported field/state/eligibility guards remain enforced by the executable contract.

## Native baselines and sample order

The baseline IDs declared by the members of a reported endpoint group must match the controls used for that result. For GRAPE, use the control columns in the native metadata. For GEMINI, use the shared ETP pool when the early label differs from every late label. In a matched design each late group uses its own ETP columns. The reporter rejects conflicting baseline assignments.

The GEMINI sample map must follow the source columns in order. The engine places ETP columns first and preserves the order within each time group. The result axis follows the first occurrence of each LTP label. A single control label and a list containing that label have the same meaning.

From the installed checkout, check a native standard result with the bundled schema using the following command after running the examples.

```sh
.tandem/aarch64-apple-darwin/venv/bin/python -B reporter/gemini_semantics.py --cli demo-results/03-both-methods/gemini.json
```

The standalone check covers the native file. Run the reporter to check that file against source counts, sample groups and baselines. External qualification files require their own schema directory supplied with `--schema-dir`.
