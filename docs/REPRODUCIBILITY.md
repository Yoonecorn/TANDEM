# Reproducibility

This package preserves the E10 scientific implementation evaluated in the [manuscript](TANDEM-Manuscript.pdf). For GEMINI, the installer verifies ICU4C 78.1 and builds its root collation data into the executable. Provider details remain part of the native output metadata.

Record the Git commit, interpreter, method settings, source files, input manifest, and output paths when you run a study. A repeat on the same setup and paths can be checked byte for byte. Changed paths and build commits can change recorded provenance. Compare native scientific values and observation states using their original method identities.

The [included examples](INSTALL-AND-EXAMPLES.md) check report integrity with synthetic inputs. The [GSE116198 guide](GSE116198.md) describes the separate accession-specific workflow. Its observed-data claims are bounded to the processed deposits and tested profiles.
