#!/usr/bin/env python3
# SPDX-License-Identifier: MIT OR Apache-2.0
"""Preserve deposited GSE116198 counts and project matching native inputs."""
import argparse
from collections import Counter
from contextlib import ExitStack
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import re

ACCESSION = "GSE116198"
URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116198/suppl/"
MAP = "GSE116198_GImap_sgRNA_sequences_barcodes.txt.gz"
COUNTS = "GSE116198_sgRNA_pair_read_counts.txt.gz"
SOURCE_HASHES = {
    MAP: "84a785108a5bf830ce2ee569e14757fe5c31738ba6d88c95206f38a0b1bbc150",
    COUNTS: "398f44cc947ad5f695f2e74f510086778f5d6f625ffaeb0693ec096b7babed26",
}
CONTROL = "TandemReferenceControl0"
CELL_LINES = ("K562", "Jurkat")
GEO = {
    ("K562", "T0", "rep1"): "GSM3213834",
    ("K562", "T0", "rep2"): "GSM3213835",
    ("K562", "cyc", "rep1"): "GSM3213836",
    ("K562", "cyc", "rep2"): "GSM3213837",
    ("Jurkat", "T0", "rep1"): "GSM3213838",
    ("Jurkat", "T0", "rep2"): "GSM3213839",
    ("Jurkat", "cyc", "rep1"): "GSM3213840",
    ("Jurkat", "cyc", "rep2"): "GSM3213841",
}
EXPECTED_ROWS = {"K562": 1044484, "Jurkat": 999737}
EXPECTED_SUMS = {
    "K562": [438077705, 489135711, 527093397, 430138312],
    "Jurkat": [634558090, 538272796, 456747566, 473297933],
}
COUNT_TOKEN = re.compile(r"([0-9]+)(?:\.0+)?\Z", flags=re.ASCII)


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def check(condition, error):
    if not condition:
        raise ValueError(error)


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def guide_map(path):
    output = {}
    with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
        for number, fields in enumerate(csv.reader(stream, delimiter="\t"), 1):
            check(len(fields) == 9, f"Guide map row {number}: expected 9 fields")
            guide = fields[1]
            target, separator, _ = guide.partition("_")
            check(bool(separator) and guide not in output, f"Unexpected guide ID: {guide}")
            negative = target == "negative"
            check(negative or bool(re.fullmatch(r"[A-Za-z0-9.-]+", target)), f"Unexpected target: {target}")
            output[guide] = {
                "line": number, "target": CONTROL if negative else target,
                "negative": negative, "deposited_fields": fields,
            }
    check(len(output) == 1022, "Unexpected guide count")
    check(sum(g["negative"] for g in output.values()) == 18, "Unexpected negative-guide count")
    check(len({g["target"] for g in output.values()}) == 473, "Unexpected target census")
    return output


def writer(stack, path):
    return csv.writer(stack.enter_context(path.open("x", encoding="utf-8", newline="")),
                      delimiter="\t", lineterminator="\n")


def prepare(data, output):
    for name, expected in SOURCE_HASHES.items():
        check(sha(data / name) == expected, f"Source SHA-256 differs: {name}")
    guides = guide_map(data / MAP)
    output.mkdir()
    write_json(output / "guides.json", guides)
    labels = list(guides)
    offsets = {guide: offset for offset, guide in enumerate(labels)}
    seen = bytearray(len(labels) ** 2)
    classes = Counter()
    sources = {}
    with ExitStack() as stack:
        stream = stack.enter_context(gzip.open(data / COUNTS, "rt", encoding="utf-8", newline=""))
        reader = csv.reader(stream, delimiter="\t")
        headers = [next(reader) for _ in range(5)]
        check(all(len(row) == 21 for row in headers), "Expected five 21-field column headers")
        columns = list(zip(*headers[:4]))[1:]
        check(len(set(columns)) == 20, "Duplicate physical sample column")
        names = ["_".join(col) for col in columns]
        sample_rows = [
            {"physical_column": i, "name": name, "cell_line": cell, "modality": mod,
             "visit": time, "replicate": rep, "geo_sample": GEO[(cell, time, rep)]}
            for i, (name, (cell, mod, time, rep)) in enumerate(zip(names, columns), 2)
        ]
        write_json(output / "columns.json", {"header_rows": headers, "columns": sample_rows})
        ledger_path = stack.enter_context((output / "ordered-source-ledger.tsv.gz").open("xb"))
        ledger_gzip = stack.enter_context(gzip.GzipFile(filename="", fileobj=ledger_path, mode="wb", mtime=0))
        ledger_text = stack.enter_context(io.TextIOWrapper(ledger_gzip, encoding="utf-8", newline=""))
        ledger = csv.writer(ledger_text, delimiter="\t", lineterminator="\n")
        ledger.writerow(["id", "physical_line", "source_construct", "guide_a", "guide_b",
                         "target_a", "target_b", "map_line_a", "map_line_b", "class",
                         "K562_status", "Jurkat_status"] + names)
        for cell in CELL_LINES:
            phases = [(time, rep) for time in ("T0", "cyc") for rep in ("rep1", "rep2")]
            indices = [columns.index((cell, "barcode", time, rep)) for time, rep in phases]
            headers_out = [names[i] for i in indices]
            directory = output / cell
            directory.mkdir()
            grape = writer(stack, directory / "grape.tsv")
            gemini = writer(stack, directory / "gemini.tsv")
            grape.writerow(["gRNA", "GENE", *headers_out])
            gemini.writerow(["construct", "guide_a", "guide_b", "target_a", "target_b", *headers_out])
            # GRAPE stage uses pooled treatment columns for the line. GEMINI
            # uses one named early and late pool, with the identical inputs.
            sample_map = writer(stack, directory / "gemini-samples.tsv")
            sample_map.writerow(["column", "sample", "tp"])
            for name, (time, _) in zip(headers_out, phases):
                sample_map.writerow([name, "BASE" if time == "T0" else "END",
                                     "ETP" if time == "T0" else "LTP"])
            (directory / "references.txt").write_text(CONTROL + "\n")
            write_json(directory / "gemini-settings.json",
                       {"control": CONTROL, "normalize": True, "constant": 32.0,
                        "iterations": 20, "threshold": 0.001, "force": False})
            sources[cell] = {
                "index": indices, "sample_names": headers_out, "grape": grape, "gemini": gemini,
                "rows": 0, "missing_rows": 0, "sums": [0] * 4, "included_classes": Counter(),
            }

        sums = [0] * 20
        missing = [0] * 20
        for physical_line, row in enumerate(reader, 6):
            check(len(row) == 21, f"Source line {physical_line}: expected 21 fields")
            a, b = row[0].split("++")
            pair_key = offsets[a] * len(labels) + offsets[b]
            check(not seen[pair_key], f"Duplicate ordered construct at {physical_line}")
            seen[pair_key] = 1
            ga, gb = guides[a], guides[b]
            ta, tb = ga["target"], gb["target"]
            biological = list(dict.fromkeys(t for t in (ta, tb) if t != CONTROL))
            cls = ("REFERENCE" if not biological else "ORDERED_DUAL" if len(biological) == 2
                   else "SAME_TARGET" if ta == tb else "TARGET_AND_CONTROL")
            classes[cls] += 1
            exact = []
            for i, token in enumerate(row[1:]):
                if not token:
                    missing[i] += 1
                    exact.append(None)
                    continue
                match = COUNT_TOKEN.fullmatch(token)
                check(match is not None, f"Invalid exact count at source line {physical_line}, column {i + 2}")
                value = int(match[1])
                check(value <= 10**9, f"Count exceeds native input boundary at line {physical_line}")
                sums[i] += value
                exact.append(value)
            cid = f"r{physical_line:010d}"
            status = []
            for cell in CELL_LINES:
                x = sources[cell]
                counts = [exact[i] for i in x["index"]]
                if None in counts:
                    x["missing_rows"] += 1
                    status.append("EXCLUDED_MISSING_SELECTED_COUNT")
                    continue
                status.append("INCLUDED")
                x["rows"] += 1
                x["included_classes"][cls] += 1
                label = "_".join(biological) or CONTROL
                x["grape"].writerow([cid, label, *counts])
                x["gemini"].writerow([a + ";" + b, a, b, ta, tb, *counts])
                for i, count in enumerate(counts):
                    x["sums"][i] += count
            ledger.writerow([cid, physical_line, row[0], a, b, ta, tb, ga["line"], gb["line"],
                             cls, *status, *row[1:]])
        check(all(seen), "Deposited ordered grid is incomplete")
        for cell, x in sources.items():
            check(x["rows"] == EXPECTED_ROWS[cell] and x["sums"] == EXPECTED_SUMS[cell],
                  f"Native projection conservation failure: {cell}")
            for key in ("grape", "gemini"):
                del x[key]
            x["physical_columns"] = [i + 2 for i in x.pop("index")]
    result = {
        "status": "PASS_SOURCE_AND_POOLED_INPUT_PROJECTIONS", "accession": ACCESSION,
        "source": {n: {"source": URL + n, "sha256": expected, "bytes": (data / n).stat().st_size}
                   for n, expected in SOURCE_HASHES.items()},
        "ordered_constructs": sum(seen), "classes": classes,
        "raw_column_sums": dict(zip(names, sums)), "raw_column_missing": dict(zip(names, missing)),
        "native": sources, "isolated_method_control": CONTROL,
        "gemini_significance": "NOT_REQUESTED; no accepted null-pair set for this dataset",
        "projection": "Barcode only for matched baseline/endpoint in each cell line; all 20 original count tokens are preserved",
        "scientific_scope": "Observed-data interoperability, no inference about biological truth",
        "products": {p.relative_to(output).as_posix(): {"bytes": p.stat().st_size, "sha256": sha(p)}
                     for p in sorted(output.rglob("*")) if p.is_file()},
    }
    write_json(output / "PROJECTION-RECEIPT.json", result)
    print(f"Prepared {sum(seen):,} ordered source rows and 20 count columns in {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("deposits", type=Path)
    parser.add_argument("new_output_directory", type=Path)
    args = parser.parse_args()
    prepare(args.deposits, args.new_output_directory)
