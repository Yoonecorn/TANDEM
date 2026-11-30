#!/usr/bin/env python3
# SPDX-License-Identifier: MIT OR Apache-2.0
"""Validate full GSE116198 endpoint records and emit a compact lossless report."""
from collections import Counter
from contextlib import ExitStack
import argparse
import csv
import gzip
import io
import math
from pathlib import Path
import sys

from prepare_gse116198 import CONTROL, COUNT_TOKEN, SOURCE_HASHES, check, sha, write_json

REPORTER = Path(__file__).resolve().parents[1] / "reporter"
sys.path.insert(0, str(REPORTER))
import tandem_report as core


def csv_input(stack, path):
    return csv.reader(stack.enter_context(path.open(encoding="utf-8", newline="")), delimiter="\t")


def compressed_table(stack, path):
    raw = stack.enter_context(path.open("xb"))
    zipped = stack.enter_context(gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0))
    text = stack.enter_context(io.TextIOWrapper(zipped, encoding="utf-8", newline=""))
    return csv.writer(text, delimiter="\t", lineterminator="\n")


def validate_grape(metadata, result, counts, columns, counts_sha):
    native = core.load(metadata)
    core.keys(native, core.load(REPORTER / "grape-metadata-keys.json"))
    check(native["output_schema_version"] == "tandem-grape-1" and native["behavior"] == "safe" and
          native["tie_order_policy"] == "stable_source_order" and native["variance_mode"] == "global",
          "GRAPE profile mismatch")
    split = len(columns) // 2
    check(native["reference_genes"] == [CONTROL] and native["centering_mode"] == "reference",
          "GRAPE reference mismatch")
    check(native["control_samples"] == columns[:split] and native["treatment_samples"] == columns[split:],
          "GRAPE baseline or treatment binding mismatch")
    result_sha = sha(result)
    check(native["result_sha256"] == result_sha and native["input"]["sha256"] == counts_sha
          and native["input"]["bytes"] == counts.stat().st_size, "GRAPE source hash mismatch")
    for key in ("initial_regression", "final_regression"):
        fit = native[key]
        check(fit["solver_backend"] == "pure_rust_svd" and fit["solver_provider"] == "nalgebra scalar Rust SVD"
              and fit["solver_version"] == "0.35.0" and fit["status"] in {"FullRank", "RankDeficient"},
              "GRAPE solver profile")
    planned = {}
    bindings = {}
    prov = native["row_provenance"]
    for row in prov:
        label, targets = row["pair_or_single_id"], tuple(row["ordered_targets"])
        check(label == "_".join(targets) and label not in planned and 1 <= len(targets) <= 2,
              "GRAPE malformed or repeated target provenance")
        planned[label] = targets
        for cid in row["construct_ids"]:
            check(cid not in bindings, "GRAPE duplicate source construct")
            bindings[cid] = label
    removed = set(native["removed_pair_ids"])
    retained = set(native["retained_pair_ids"])
    check(not removed & retained and removed | retained == {k for k, v in planned.items() if len(v) == 2},
          "GRAPE result state partition mismatch")
    check(len(removed) == native["removed_pair_count"] and len(retained) == native["final_row_count"],
          "GRAPE reported state counts differ")
    for family in ("synthetic", "suppressor"):
        sig = native["significance_families"][family]
        check(sig["size"] == len(retained) and sig["correction"] == "BH", "GRAPE significance family mismatch")
    return native, bindings, planned, removed, retained, result_sha


def validate_gemini(source, files, columns, file_hashes, rank):
    result = core.load(source)
    core.Draft202012Validator(core.load(REPORTER / "gemini-standard.schema.json")).validate(result)
    core.gemini_semantics.standard(result, True)
    check(result["status"] == "success", "GEMINI did not produce a successful endpoint result")
    metadata = result["metadata"]
    check(metadata["ordering_provider"] == "bundled_ICU4C_78.1_root"
          and metadata["platform_scope"] == "private ICU4C 78.1 root data; see external validation record",
          "GEMINI collator provenance mismatch")
    check(metadata["prior_profile"] is None and metadata["settings"]["control"] == CONTROL
          and not metadata["settings"]["force"] and "significance" not in result
          and metadata["source_columns"] == columns and result["samples"] == ["END"],
          "GEMINI profile or group mismatch")
    for field, name in (("counts_input_sha256", "gemini.tsv"), ("sample_map_input_sha256", "gemini-samples.tsv"),
                        ("configuration_file_sha256", "gemini-settings.json")):
        check(metadata[field] == file_hashes[name], f"GEMINI source binding mismatch: {field}")
    with files.joinpath("gemini-samples.tsv").open() as stream:
        sample_rows = list(csv.reader(stream, delimiter="\t"))
    split = len(columns) // 2
    check(sample_rows == [["column","sample","tp"]] +
          [[c, "BASE", "ETP"] for c in columns[:split]] + [[c, "END", "LTP"] for c in columns[split:]],
          "GEMINI source group labels or columns differ")
    for pair in result["pairs"]:
        a, b = pair["genes"]
        check(rank[a] < rank[b], f"GEMINI canonical ordering differs: {pair['pair']}")
    return result


def scope_and_bindings(prepared, views, cohort):
    receipt_file = prepared / "PROJECTION-RECEIPT.json"
    receipt = core.load(receipt_file)
    check({name: entry["sha256"] for name, entry in receipt["source"].items()} == SOURCE_HASHES,
          "Unrecognized GEO source identity")
    source = receipt["native"][cohort]
    pooled = views == prepared / cohort
    if pooled:
        file_hashes = {name: receipt["products"][f"{cohort}/{name}"]["sha256"] for name in
                       ("grape.tsv", "gemini.tsv", "gemini-samples.tsv", "gemini-settings.json")}
        columns, count = source["sample_names"], source["rows"]
        selected_receipt = receipt_file
    else:
        check(views.name in (cohort+"-rep1", cohort+"-rep2"), "Only registered barcode cohorts are admitted")
        selected_receipt = views.parent / "CASE-RECEIPT.json"
        cases = core.load(selected_receipt)
        check(cases["pooled_receipt_sha256"] == sha(receipt_file), "Replicate receipt came from another projection")
        file_hashes = {name: cases["products"][f"{views.name}/{name}"] for name in
                       ("grape.tsv", "gemini.tsv", "gemini-samples.tsv", "gemini-settings.json")}
        selected = cases["cases"][views.name]
        columns, count = selected["columns"], selected["native_rows"]
    for name, h in file_hashes.items():
        check(sha(views / name) == h, f"Native input differs from projected source: {name}")
    ledger = prepared / "ordered-source-ledger.tsv.gz"
    check(sha(ledger) == receipt["products"][ledger.name]["sha256"], "Ordered source ledger hash mismatch")
    for p in (prepared / "columns.json", prepared / "guides.json"):
        check(sha(p) == receipt["products"][p.name]["sha256"], f"Source binding differs: {p.name}")
    return receipt, selected_receipt, columns, count, file_hashes, ledger


def report(prepared, views, cohort, grape_metadata, grape_results, gemini_path, ranking, output):
    receipt, selected_receipt, columns, eligible, file_hashes, ledger = scope_and_bindings(prepared, views, cohort)
    rank_record = core.load(ranking)
    check(rank_record["source_map_sha256"] == receipt["source"]["GSE116198_GImap_sgRNA_sequences_barcodes.txt.gz"]["sha256"]
          and rank_record["root_data_sha256"] == "22e8a8ae4b3291ead304290ca73c5facc4e8c330e21ebf5b2437dbe8b2fd93e0",
          "Wrong ranking authority")
    rank = {t: i for i, t in enumerate(rank_record["ranked_targets"])}
    guides = core.load(prepared / "guides.json")
    check(len(rank) == 473 and set(rank) == {g["target"] for g in guides.values()}, "Ranking census mismatch")
    grape, binding, planned, removed, retained, result_hash = validate_grape(
        grape_metadata, grape_results, views / "grape.tsv", columns, file_hashes["grape.tsv"])
    gemini = validate_gemini(gemini_path, views, columns, file_hashes, rank)
    output.mkdir()
    states = Counter()
    count_sums = [0] * len(columns)
    excluded = 0
    native_rows = 0
    gemini_expected = set()
    labels_seen = set()
    with ExitStack() as stack:
        source = csv.reader(stack.enter_context(gzip.open(ledger, "rt", encoding="utf-8", newline="")), delimiter="\t")
        left, right = csv_input(stack, views / "grape.tsv"), csv_input(stack, views / "gemini.tsv")
        header = next(source)
        li = [header.index(c) for c in columns]
        admission = header.index(cohort + "_status")
        check(next(left)[2:] == columns and next(right)[5:] == columns, "Native input column mismatch")
        out = compressed_table(stack, output / "observed-and-crosswalk.tsv.gz")
        out.writerow(["construct", "source_line", "deposited_construct", "guide_a", "guide_b",
                      "target_a", "target_b", "guide_map_line_a", "guide_map_line_b", "class", "admission",
                      "GRAPE_identity", "GRAPE_state", "GEMINI_identity", "GEMINI_role",
                      *columns, *[c + "_state" for c in columns]])
        for index, row in enumerate(source, 6):
            cid, physical, original, ga, gb, a, b, la, lb, cls = row[:10]
            check(int(physical) == index and cid == f"r{index:010d}" and original == ga+"++"+gb,
                  "Observed ordered locator mismatch")
            for guide, target, line in ((ga, a, la),(gb, b, lb)):
                item = guides[guide]
                check(item["target"] == target and item["line"] == int(line)
                      and item["negative"] == (target == CONTROL), "Guide-map source mismatch")
            unique = tuple(dict.fromkeys(t for t in (a,b) if t != CONTROL))
            expected_class = ("REFERENCE" if not unique else "ORDERED_DUAL" if len(unique) == 2
                              else "SAME_TARGET" if a == b else "TARGET_AND_CONTROL")
            check(cls == expected_class, "Construct class differs from verified guide positions")
            tokens = [row[i] for i in li]
            observed = [COUNT_TOKEN.fullmatch(x) if x else None for x in tokens]
            check(all(not x or m for x,m in zip(tokens,observed)), "Invalid deposited value token")
            count_states = ["OBSERVED" if m else "MISSING" for m in observed]
            states.update(count_states)
            # Missingness is projected from the prespecified full barcode cohort.
            # For these deposits the Jurkat blank pattern is complete across both replicate pairs.
            included = row[admission] == "INCLUDED"
            check(row[admission] in ("INCLUDED", "EXCLUDED_MISSING_SELECTED_COUNT")
                  and included == all(observed), "Admission conflicts with original selected count state")
            gid = mid = ""
            gstate = mstate = "MISSING_SOURCE_EXCLUDED"
            if included:
                native_rows += 1
                values = [m[1] for m in observed]
                # Decimal lexical forms differ only by optional .0 and insignificant leading zeros.
                exact = [str(int(x)) for x in values]
                for i, value in enumerate(exact):
                    count_sums[i] += int(value)
                gg, mm = next(left), next(right)
                effective = unique or (CONTROL,)
                gid = "_".join(effective)
                check(gg == [cid, gid, *exact] and planned[gid] == effective
                      and binding.pop(cid) == gid, "GRAPE ordered provenance or native count mismatch")
                labels_seen.add(gid)
                gstate = ("REMOVED" if gid in removed else "OBSERVED" if len(effective) == 2 else "NOT_REQUESTED")
                check(mm == [ga+";"+gb, ga, gb, a, b, *exact], "GEMINI ordered construct/count binding differs")
                if a == b:
                    mstate = "FILTERED"
                elif CONTROL in (a,b):
                    mstate = "NOT_REQUESTED"
                else:
                    mstate = "CANONICAL_PAIR"
                    mid = ";".join(sorted((a,b),key=rank.__getitem__))
                    gemini_expected.add(mid)
            else:
                excluded += 1
            states["GRAPE_construct_" + gstate] += 1
            states["GEMINI_construct_" + mstate] += 1
            out.writerow([*row[:10],row[admission],gid,gstate,mid,mstate,*tokens,*count_states])
        check(next(left,None) is None and next(right,None) is None and not binding and labels_seen == set(planned)
              and native_rows == eligible and native_rows + excluded == receipt["ordered_constructs"],
              "Incomplete source/native construct coverage")
        check(gemini["metadata"]["input_rows"] == native_rows
              and gemini["metadata"]["same_target_filtered"] == states["GEMINI_construct_FILTERED"]
              and gemini["metadata"]["prepared_rows"] == native_rows - states["GEMINI_construct_FILTERED"]
              and {x["pair"] for x in gemini["pairs"]} == gemini_expected,
              "GEMINI filtered or canonical identity census differs")
        gout = compressed_table(stack, output / "grape-endpoint.tsv.gz")
        native_table = csv_input(stack, grape_results)
        check(next(native_table) == core.GRAPE, "Unexpected GRAPE output fields")
        gout.writerow([*core.GRAPE,"state"])
        seen = []
        for row in native_table:
            pid, a, b = row[:3]
            check(pid in retained and planned[pid] == (a,b) and len(row) == len(core.GRAPE),
                  "GRAPE output pair provenance mismatch")
            for field, token in zip(core.GRAPE[3:],row[3:]):
                n = float(token)
                check(math.isfinite(n) and (field != "std" or n >= 0)
                      and (not field.startswith(("Pval","Padj")) or 0 <= n <= 1), "Invalid GRAPE value")
            seen.append(pid)
            gout.writerow([*row,"OBSERVED"])
        check(seen == grape["result_order"] and len(seen) == len(retained) and set(seen) == retained,
              "GRAPE output order or membership differs")
        for pid in grape["removed_pair_ids"]:
            gout.writerow([pid,*planned[pid],*(["null"]*(len(core.GRAPE)-3)),"REMOVED"])
        gout = compressed_table(stack, output / "gemini-endpoint.tsv.gz")
        gout.writerow(["identity","sample","field","value","state"])
        convergence = gemini["convergence"]
        active = "NONCONVERGED" if convergence["stopping_status"] in ("iteration_limit","not_iterated") else "OBSERVED"
        for row in gemini["genes"]:
            for key in ("effect_mean","effect_sd"):
                value = row[key][0]
                state = "MASKED" if value is None else active
                states["GEMINI_value_"+state] += 1
                gout.writerow([row["gene"],"END","gene_"+key,"null" if value is None else repr(value),state])
        for row in gemini["pairs"]:
            fields = {key:row[key] for key in ("effect_mean","effect_sd")}
            for field, series in {**fields, **row["scores"]}.items():
                value = series[0]
                state = "MASKED" if value is None else active
                states["GEMINI_value_"+state] += 1
                gout.writerow([row["pair"],"END",field,"null" if value is None else repr(value),state])
    states["GRAPE_results_OBSERVED"] = len(retained)
    states["GRAPE_results_REMOVED"] = len(removed)
    manifest = {
        "schema": "tandem-gse116198-report-1", "accession":"GSE116198", "cell_line":cohort, "case":views.name,
        "observed_columns":columns, "observed_sums":count_sums, "observed_constructs":native_rows+excluded,
        "native_eligible_constructs":native_rows, "missing_excluded_constructs":excluded, "states":states,
        "ordered_GRAPE_pairs":len(retained|removed), "canonical_GEMINI_pairs":len(gemini_expected),
        "GEMINI_convergence":gemini["convergence"], "GEMINI_significance":"NOT_REQUESTED",
        "temporal_estimator_used":False, "reporting_scope":"UNSUPPORTED_REPORTING_SCOPE",
        "source_links":{str(p):sha(p) for p in (
            prepared / "PROJECTION-RECEIPT.json", selected_receipt, ledger, ranking, grape_metadata, gemini_path)},
        "producer_sha256":{p.name:sha(p) for p in (
            Path(__file__), Path(__file__).with_name("prepare_gse116198.py"),
            REPORTER / "gemini-standard.schema.json", REPORTER / "gemini_semantics.py")},
        "native_GRAPE_tsv":{str(grape_results):result_hash}, "admitted_input_hashes":file_hashes,
        "output_sha256":{str(f.relative_to(output)):sha(f) for f in sorted(output.iterdir())},
    }
    (output / "REPORT.md").write_text(
        f"# GSE116198 observed barcode endpoints — {views.name}\n\n"
        f"The deposited ledger contains {native_rows+excluded:,} ordered constructs. "
        f"{native_rows:,} enter the native comparison and {excluded:,} are excluded for missing selected source counts.\n\n"
        f"GRAPE has {len(retained):,} observed ordered pair results and {len(removed):,} removed ordered pairs. "
        f"GEMINI has {len(gemini_expected):,} canonical pair results with "
        f"{states['GEMINI_value_MASKED']:,} masked values and no requested significance fit.\n\n"
        "The compressed tables retain source count tokens, states, and method-specific identity and endpoint values. "
        "The hash manifest binds original native outputs and the full deposited ledger. "
        "The assay supplies a baseline and endpoint. Complete-series summaries are withheld. "
        "This report does not estimate temporal rates or establish biological truth.\n"
    )
    # Add the summary text to the manifest after successful generation.
    manifest["output_sha256"]["REPORT.md"] = sha(output/"REPORT.md")
    write_json(output/"report-manifest.json",manifest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("prepared", "views", "grape_metadata", "grape_results", "gemini_path", "ranking", "output"):
        parser.add_argument(flag, type=Path)
    parser.add_argument("--cohort", choices=("K562","Jurkat"), required=True)
    a = parser.parse_args()
    report(a.prepared.resolve(),a.views.resolve(),a.cohort,a.grape_metadata.resolve(),a.grape_results.resolve(),
           a.gemini_path.resolve(),a.ranking.resolve(),a.output.resolve())
