# Both endpoint methods on the same counts

This illustrative example uses 40 synthetic constructs, three cultures, a baseline, and two visits. Four visits were present in the source software fixture. The two included visits retain the original counts and guide identities. `grape.tsv` also serves as the wide observed count source for the manifest. `gemini.tsv` represents the same counts with GEMINI's ordered guide-pair keys.

GRAPE runs each visit against the common baseline. GEMINI uses the pooled baseline as `ETP` and the two pooled visits as `LTP`. The report preserves GRAPE's ordered target records separately from GEMINI's canonical pair values, masks and significance. The synthetic significance configuration illustrates file layout and should not be copied into a real screen without a study-specific design.

Run the command in [Install and examples](../../docs/INSTALL-AND-EXAMPLES.md). These synthetic counts demonstrate software behavior.
