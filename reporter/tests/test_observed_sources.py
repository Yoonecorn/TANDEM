# SPDX-License-Identifier: MIT OR Apache-2.0
import csv
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tandem_report import build


class ObservedSourceTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.directory = Path(temporary.name).resolve()
        fixture = Path(__file__).resolve().parents[2] / "examples" / "01-observed"
        self.manifest = json.loads((fixture / "input-template.json").read_text())
        with (fixture / "counts.tsv").open(newline="") as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            self.fields = reader.fieldnames
            self.rows = list(reader)
        self.source = self.directory / "counts.tsv"
        self.input = self.directory / "input.json"

    def write_source(self, token):
        count = self.manifest["counts"][0]
        locator = count["locator"]
        self.rows[locator["row"]][locator["column"]] = token
        self.rows[locator["row"]]["status"] = "MISSING"
        count.update(value=None, state="MISSING")
        with self.source.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=[*self.fields, "status"], delimiter="\t")
            writer.writeheader()
            writer.writerows(self.rows)
        checksum = hashlib.sha256(self.source.read_bytes()).hexdigest()
        for row in self.manifest["counts"]:
            row["source"]["sha256"] = checksum
        self.input.write_text(json.dumps(self.manifest))

    def test_rejects_numeric_tokens_as_missing(self):
        for token in ("1.5", "-1", "+1", "1e3", "1e99999999999999999999", "NaN", "Inf"):
            with self.subTest(token=token):
                self.write_source(token)
                with self.assertRaisesRegex(ValueError, "declared nonobserved count state"):
                    build(self.input)

    def test_preserves_missing_tokens_and_measured_zero(self):
        for token in ("", "NA"):
            with self.subTest(token=token):
                self.write_source(token)
                _, values, *_ = build(self.input)
                self.assertTrue(any(row["state"] == "MISSING" and row["value"] is None for row in values))
                self.assertTrue(any(row["state"] == "OBSERVED" and row["value"] == 0 for row in values))

    def test_reads_one_snapshot_and_validates_each_reference(self):
        self.write_source("NA")
        original = Path.read_bytes
        reads = []

        def read_bytes(path):
            if path == self.source:
                reads.append(path)
            return original(path)

        with patch.object(Path, "read_bytes", read_bytes):
            build(self.input)
        self.assertEqual(reads, [self.source])

        self.manifest["counts"][-1]["source"]["sha256"] = "0" * 64
        self.input.write_text(json.dumps(self.manifest))
        with self.assertRaisesRegex(ValueError, "source hash mismatch"):
            build(self.input)
