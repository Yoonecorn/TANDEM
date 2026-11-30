# SPDX-License-Identifier: MIT OR Apache-2.0
"""Check report artifact hashes against the report manifest."""
import argparse
import hashlib
import json
from pathlib import Path

ARTIFACTS = {
    "descriptive_summaries.json", "identity_records.json", "longitudinal_values.tsv",
    "plot_records.json", "report.svg", "report.txt", "states_and_warnings.tsv",
    "time_records.json", "upstream_records.json",
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path, help="Folder containing report_manifest.json")
    args = parser.parse_args()
    try:
        manifest = json.loads((args.report / "report_manifest.json").read_text())
        outputs = manifest.get("outputs")
        if manifest.get("schema") != "tandem-report-1" or not isinstance(outputs, dict):
            raise ValueError("Expected a tandem-report-1 output manifest")
        if set(outputs) != ARTIFACTS:
            raise ValueError("Report manifest does not list the nine required artifacts")
        for name, expected in sorted(outputs.items()):
            with (args.report / name).open("rb") as stream:
                digest = hashlib.sha256()
                for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                    digest.update(chunk)
            if digest.hexdigest() != expected:
                raise ValueError(f"SHA-256 mismatch for {name}")
    except (OSError, ValueError, AttributeError) as error:
        parser.exit(1, f"Report verification failed: {error}\n")
    print(f"Verified {len(ARTIFACTS)} report artifacts in {args.report}")


if __name__ == "__main__":
    main()
