#!/usr/bin/env python3
# SPDX-License-Identifier: MIT OR Apache-2.0
"""Project preregistered replicate and reporter-contract checks from verified pooled views."""
import argparse
import csv
import json
from pathlib import Path
import shutil

from prepare_gse116198 import check, sha, writer, write_json, CONTROL
from contextlib import ExitStack


def project(prepared, destination):
    receipt = json.loads((prepared / "PROJECTION-RECEIPT.json").read_text())
    for name, file in receipt["products"].items():
        check(sha(prepared / name) == file["sha256"], f"Prepared view hash mismatch: {name}")
    guides = json.loads((prepared / "guides.json").read_text())
    target_subset = set(sorted({x["target"] for x in guides.values()} - {CONTROL})[:16]) | {CONTROL}
    destination.mkdir()
    cases = {}
    for cell, cohort in receipt["native"].items():
        original = prepared / cell
        with ExitStack() as stack:
            def reader(name):
                return csv.reader(stack.enter_context((original / name).open()), delimiter="\t")

            grape, gemini = reader("grape.tsv"), reader("gemini.tsv")
            ghead, mhead = next(grape), next(gemini)
            check(ghead[2:] == mhead[5:] == cohort["sample_names"], f"View column mismatch: {cell}")
            writers = {}
            for case, indices in (("rep1", (0, 2)), ("rep2", (1, 3)), ("first16", tuple(range(4)))):
                name = f"{cell}-{case}"
                out = destination / name
                out.mkdir()
                for filename in ("references.txt", "gemini-settings.json"):
                    shutil.copyfile(original / filename, out / filename)
                columns = [ghead[i+2] for i in indices]
                with (out / "gemini-samples.tsv").open("x") as stream:
                    stream.write("column\tsample\ttp\n")
                    for i, column in zip(indices, columns):
                        stream.write(f"{column}\t" + ("BASE\tETP\n" if i < 2 else "END\tLTP\n"))
                wg = writer(stack, out / "grape.tsv")
                wm = writer(stack, out / "gemini.tsv")
                wg.writerow(ghead[:2] + columns)
                wm.writerow(mhead[:5] + columns)
                writers[case] = (wg, wm, indices)
                cases[name] = {"native_rows": 0, "columns": columns, "sums": [0]*len(columns)}
            observed_rows = 0
            for g, m in zip(grape, gemini):
                check(g[2:] == m[5:], "Two native views disagree on observed counts")
                observed_rows += 1
                for case, (wg, wm, indices) in writers.items():
                    if case == "first16" and not {m[3], m[4]} <= target_subset:
                        continue
                    values = [g[i+2] for i in indices]
                    wg.writerow(g[:2] + values)
                    wm.writerow(m[:5] + values)
                    record = cases[f"{cell}-{case}"]
                    record["native_rows"] += 1
                    for i, value in enumerate(values):
                        record["sums"][i] += int(value)
            check(observed_rows == cohort["rows"], f"View census mismatch for {cell}")
            for rep, indices in (("rep1", (0, 2)), ("rep2", (1, 3))):
                record = cases[f"{cell}-{rep}"]
                check(record["native_rows"] == cohort["rows"] and
                      record["sums"] == [cohort["sums"][i] for i in indices],
                      f"Replicate conservation failure: {cell}-{rep}")
    write_json(destination / "CASE-RECEIPT.json", {
        "status": "PASS", "pooled_receipt_sha256": sha(prepared / "PROJECTION-RECEIPT.json"),
        "preflight_subset": sorted(target_subset),
        "cases": cases,
        "products": {str(f.relative_to(destination)): sha(f)
                     for f in sorted(destination.rglob("*")) if f.is_file()},
    })


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prepared", type=Path)
    parser.add_argument("new_destination", type=Path)
    options = parser.parse_args()
    project(options.prepared, options.new_destination)
