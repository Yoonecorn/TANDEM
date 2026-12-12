# SPDX-License-Identifier: MIT OR Apache-2.0
"""Exercise the same native binaries and sample maps as the bundled example."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'reporter'))
from tandem_report import build

BIN = Path(os.environ.get('TANDEM_BIN_DIR', ROOT / '.tandem/aarch64-apple-darwin/build/aarch64-apple-darwin/release'))


class NativeBindings(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.data = Path(tmp.name) / 'native'
        subprocess.run([sys.executable, '-B', ROOT / 'scripts/run_example.py',
                        ROOT / 'examples/03-both-methods', self.data],
                       env=dict(os.environ, TANDEM_BIN_DIR=str(BIN)), check=True,
                       stdout=subprocess.DEVNULL)
        self.path = self.data / 'input.json'
        self.manifest = json.loads(self.path.read_text())
        self.run_spec = next(r for r in self.manifest['runs'] if r['method'] == 'GEMINI')

    def read_report(self):
        self.path.write_text(json.dumps(self.manifest))
        return build(self.path)[1]

    def bind(self, key, path):
        self.run_spec[key] = {'path': path.name, 'sha256': hashlib.sha256(path.read_bytes()).hexdigest()}

    def test_wrong_baseline_rejected_for_each_method(self):
        # Preserve culture, lineage and time order. Only the native controls disagree.
        for sample in self.manifest['samples']:
            if sample['id'].endswith('T2'):
                sample['baseline'] = sample['id'][:-1] + '1'
        runs = self.manifest['runs']
        for method in ('GRAPE', 'GEMINI'):
            self.manifest['runs'] = [r for r in runs if r['method'] == method]
            with self.subTest(method=method), self.assertRaisesRegex(ValueError, method + ' baseline'):
                self.read_report()

    def test_reject_reordered_axes_even_with_updated_hash(self):
        path = self.data / 'gemini.json'
        original = path.read_text()
        for key in ('samples', 'source_columns', 'selected_column_indices'):
            result = json.loads(original)
            (result if key == 'samples' else result['metadata'])[key].reverse()
            path.write_text(json.dumps(result))
            self.bind('result', path)
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, 'GEMINI .*order'):
                self.read_report()

    def test_control_label_lists_keep_the_same_pair_values(self):
        def values():
            return [(r['field'], r['identity'], r['sample'], r['state'], r['value'])
                    for r in self.read_report() if r['method'] == 'GEMINI']

        expected = values()
        self.assertTrue(expected)
        settings = self.data / 'gemini-settings.json'
        config = json.loads(settings.read_text())
        for i, controls in enumerate((['NT'], ['unused', 'NT'])):
            config['control'] = controls
            settings.write_text(json.dumps(config))
            result = self.data / f'list-{i}.json'
            subprocess.run([BIN / 'tandem-gemini', 'analyze', '--method', 'gemini',
                            'gemini.tsv', 'gemini-samples.tsv', settings, result,
                            '--output-mode', 'standard'], cwd=self.data, check=True)
            self.bind('settings', settings)
            self.bind('result', result)
            self.assertEqual(values(), expected)

    def test_bundled_standard_schema_for_standalone_validator(self):
        subprocess.run([sys.executable, '-B', ROOT / 'reporter/gemini_semantics.py',
                        '--cli', self.data / 'gemini.json'], check=True, stdout=subprocess.DEVNULL)


class MatchedAxes(unittest.TestCase):
    def test_matched_baselines_keep_late_first_occurrence_order(self):
        from tandem_report import gemini_axes
        rows = [dict(column=c, sample=s, tp=t) for c, s, t in (
            ('b1', 'B', 'LTP'), ('a0', 'A', 'ETP'), ('a1', 'A', 'LTP'),
            ('b0', 'B', 'ETP'), ('b2', 'B', 'LTP'))]
        columns = [r['column'] for r in rows]
        metadata = dict(source_columns=columns, selected_column_indices=[1, 3, 0, 2, 4])
        bindings = {c: 'id-' + c for c in columns}
        pools = gemini_axes(rows, columns, metadata, bindings)
        self.assertEqual(list(pools.items()), [('B', {'id-b0'}), ('A', {'id-a0'})])
        rows[1]['sample'] = 'other'
        with self.assertRaisesRegex(ValueError, 'incomplete matched'):
            gemini_axes(rows, columns, metadata, bindings)
