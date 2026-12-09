# Rust test fixtures

These synthetic inputs and expected outputs come from the preserved TANDEM reference suites. The GRAPE suites preserve the numerical and ordering checkpoints. The GEMINI suites preserve the baseline comparisons, prior cases, and significance cases. Test runs read these files without regenerating them.

`gemini-b2-priors/cases.json` lists each test case and its expected acceptance or rejection. The per-case files retain the reference values used by the tests. No external study downloads are required for these fixtures.
