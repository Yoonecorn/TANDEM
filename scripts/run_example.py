# SPDX-License-Identifier: MIT OR Apache-2.0
"""Run a shipped illustrative workflow in a new output directory."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent.parent
EXAMPLES = ("01-observed", "02-native-removal", "03-both-methods")


def bind_sources(node, directory, generated):
    """Verify shipped inputs and bind the template to generated native files."""
    if isinstance(node, list):
        for item in node:
            bind_sources(item, directory, generated)
    elif isinstance(node, dict):
        if set(node) == {"path", "sha256"}:
            name = node["path"]
            if Path(name).name != name:
                raise ValueError(f"Example source must be a local filename: {name}")
            path = directory / name
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            if name not in generated and digest != node["sha256"]:
                raise ValueError(f"Shipped example input hash mismatch: {name}")
            node["sha256"] = digest
        else:
            for item in node.values():
                bind_sources(item, directory, generated)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("example", help="Shipped example directory under examples/")
    parser.add_argument("output", type=Path, help="A new directory with an existing parent")
    args = parser.parse_args()
    example = Path(args.example).resolve()
    if example.parent != ROOT / "examples" or example.name not in EXAMPLES:
        parser.error("Choose examples/" + ", examples/".join(EXAMPLES))

    target = Path(os.environ.get("TANDEM_BIN_DIR", str(ROOT / "target/release")))
    both = example.name == "03-both-methods"
    needs_grape = example.name != "01-observed"
    binaries = [target / "tandem"] if needs_grape else []
    if both:
        binaries.append(target / "tandem-gemini")
    for binary in binaries:
        if not binary.is_file():
            parser.error(f"Missing {binary.name}. Run CARGO_TARGET_DIR=target cargo build --release --locked.")

    sys.dont_write_bytecode = True
    sys.path.insert(0, str(ROOT / "reporter"))
    try:
        import tandem_report as reporter
    except ImportError as error:
        parser.exit(1, f"Reporter dependency unavailable. Install requirements.txt in your venv. {error}\n")

    out = args.output.resolve()
    try:
        manifest = json.loads((example / "input-template.json").read_text())
        out.mkdir()
        for source in sorted(example.iterdir()):
            if source.suffix in {".tsv", ".txt"} or source.name == "gemini-settings.json":
                shutil.copyfile(source, out / source.name)
        generated = set()
        if needs_grape:
            baseline = "R0T0,R1T0,R2T0" if both else "T0_R1"
            endpoints = (
                [("grape-v1", "R0T1,R1T1,R2T1"), ("grape-v2", "R0T2,R1T2,R2T2")]
                if both else [("native", "T1_R1")]
            )
            for prefix, visit in endpoints:
                subprocess.run(
                    [str(target / "tandem"), "analyze", "--method", "grape",
                     "--input", "grape.tsv" if both else "counts.tsv",
                     "--controls", baseline, "--treatments", visit,
                     "--reference-genes", "references.txt", "--output", prefix, "--variance", "global"],
                    cwd=out, check=True,
                )
                generated.update({prefix + ".results.tsv", prefix + ".metadata.json"})
        if both:
            subprocess.run(
                [str(target / "tandem-gemini"), "analyze", "--method", "gemini",
                 "gemini.tsv", "gemini-samples.tsv", "gemini-settings.json", "gemini.json",
                 "--output-mode", "standard"],
                cwd=out, check=True,
            )
            generated.add("gemini.json")
        bind_sources(manifest, out, generated)
        (out / "input.json").write_text(reporter.dumps(manifest))
        reporter.run(out / "input.json", out / "report")
    except FileExistsError:
        parser.exit(1, f"Output already exists. Choose a new directory: {out}\n")
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"Example could not finish: {error}\n")
    print(out / "report" / "report_manifest.json")


if __name__ == "__main__":
    main()
