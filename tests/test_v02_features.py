"""v0.2 adapter, comparison, offline HTML and CLI regression coverage."""

import contextlib
import copy
import csv
import hashlib
from html import escape
from html.parser import HTMLParser
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from drylab_compiler import precheck, triage
from drylab_compiler.adapters import ALIASES, import_nfcore_multiqc
from drylab_compiler.cli import main
from drylab_compiler.compiler import compile_manifest
from drylab_compiler.diff import diff_bundles, render_diff_markdown
from drylab_compiler.html_report import render_html_report

STAMP = '2026-12-10T00:00:00Z'
PAYLOAD = '<script>alert(1)</script>"\'&'


class V02Tests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.manifest = self.example('clean_pass')
        self.sheet = self.root / 'sheet.csv'
        self.stats = self.root / 'stats.tsv'
        self.tables()

    def example(self, name):
        return json.loads((ROOT / 'examples' / 'synthetic_rnaseq_cohort' /
                           (name + '.json')).read_text(encoding='utf-8'))

    def tables(self, delimiter='\t', aliases=False):
        with self.sheet.open('w', encoding='utf-8', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=list(self.manifest['design'][0]))
            writer.writeheader()
            writer.writerows(self.manifest['design'])
        keys = list(ALIASES)
        with self.stats.open('w', encoding='utf-8', newline='') as f:
            writer = csv.writer(f, delimiter=delimiter)
            writer.writerow(['Sample' if aliases else 'sample_id'] +
                            [ALIASES[k][-1] if aliases else k for k in keys])
            writer.writerows([[s['sample_id']] + [s[k] for k in keys]
                              for s in self.manifest['samples']])

    def load(self, **kwargs):
        return import_nfcore_multiqc(self.sheet, self.stats, 'SYN_TEST', **kwargs)

    def bundle(self, name='clean_pass', html=False, target='a'):
        path = self.root / target
        compile_manifest(self.example(name), path, fixed_timestamp=STAMP, emit_html=html)
        return path

    def reports(self):
        p = precheck.run(self.manifest)
        t = triage.run(p)
        p.update(samples=copy.deepcopy(self.manifest['samples']),
                 design=copy.deepcopy(self.manifest['design']))
        return p, t

    def render(self):
        return render_html_report(*self.reports(), STAMP)

    def call(self, args):
        with contextlib.redirect_stdout(io.StringIO()) as out:
            code = main(list(map(str, args)))
        return code, out.getvalue()

    def import_args(self):
        return ['import-csv', '--samplesheet', self.sheet, '--multiqc', self.stats,
                '--cohort-id', 'SYN_TEST', '--out', self.root / 'imported']

    def test_standard_csv(self):
        self.tables(',')
        self.assertEqual(self.load()['samples'][0]['rin'], self.manifest['samples'][0]['rin'])

    def test_standard_tsv(self):
        self.assertEqual(len(self.load()['samples']), len(self.manifest['samples']))

    def test_multiqc_aliases(self):
        self.tables(aliases=True)
        for key in ALIASES:
            self.assertEqual(self.load()['samples'][0][key], self.manifest['samples'][0][key])

    def test_missing_design_column(self):
        self.sheet.write_text('sample_id\nSYN_A\n', encoding='utf-8')
        with self.assertRaisesRegex(ValueError, 'condition'):
            self.load()

    def test_missing_metric_column(self):
        self.stats.write_text(self.stats.read_text().replace('rin', 'absent'), encoding='utf-8')
        with self.assertRaisesRegex(ValueError, 'rin'):
            self.load()

    def test_missing_sample(self):
        self.stats.write_text('\n'.join(self.stats.read_text().splitlines()[:-1]) + '\n', encoding='utf-8')
        with self.assertRaisesRegex(ValueError, 'mismatch'):
            self.load()

    def test_duplicate_design_sample(self):
        self.sheet.write_text(self.sheet.read_text() + self.sheet.read_text().splitlines()[1] + '\n', encoding='utf-8')
        with self.assertRaisesRegex(ValueError, 'unique'):
            self.load()

    def test_duplicate_qc_sample(self):
        self.stats.write_text(self.stats.read_text() + self.stats.read_text().splitlines()[1] + '\n', encoding='utf-8')
        with self.assertRaisesRegex(ValueError, 'unique'):
            self.load()

    def test_pii_csv_blocked(self):
        self.manifest['design'][0]['condition'] = 'person@example.org'
        self.tables()
        with self.assertRaisesRegex(ValueError, 'PRIVACY_BLOCKED: PII email'):
            self.load()

    def test_non_synthetic_blocked(self):
        with self.assertRaisesRegex(ValueError, 'PRIVACY_SYNTHETIC_REQUIRED'):
            self.load(synthetic=False)

    def test_diff_rin_warn(self):
        d = diff_bundles(self.bundle(), self.bundle('degraded_rin_warn', target='b'))
        self.assertEqual(d['status_change'], {'from': 'PASS', 'to': 'WARN', 'changed': True})
        self.assertIn('QC_RIN_WARN', d['added_reason_codes'])
        self.assertTrue(d['sample_deltas'])

    def test_diff_confounded(self):
        d = diff_bundles(self.bundle(), self.bundle('batch_confounded_fail', target='b'))
        self.assertEqual(d['status_change']['to'], 'FAIL')
        self.assertIn('BATCH_CONFOUNDED', d['added_reason_codes'])

    def test_diff_identical_empty(self):
        d = diff_bundles(self.bundle(), self.bundle(target='b'))
        for key in ('added_reason_codes', 'removed_reason_codes', 'sample_deltas', 'file_checksum_changes'):
            self.assertFalse(d[key])
        self.assertFalse(d['status_change']['changed'])

    def test_diff_markdown(self):
        body = render_diff_markdown(diff_bundles(self.bundle(), self.bundle('degraded_rin_warn', target='b')))
        for text in ('# Bundle comparison', 'PASS → WARN', 'QC_RIN_WARN', '## Sample findings', '## File checksum changes'):
            self.assertIn(text, body)

    def test_diff_missing_directory(self):
        with self.assertRaisesRegex(ValueError, 'missing or non-regular bundle file'):
            diff_bundles(self.root / 'absent', self.bundle())

    def test_html_document(self):
        body = self.render()
        self.assertTrue(body.startswith('<!DOCTYPE html>'))
        self.assertTrue(body.endswith('</html>\n'))
        HTMLParser().feed(body)
        self.assertIn('<meta charset="utf-8">', body)

    def test_html_four_svg_charts(self):
        body = self.render()
        self.assertEqual(body.count('<svg '), 4)
        for key in ('rin', 'mapping_rate_pct', 'rrna_pct', 'duplication_pct'):
            self.assertIn('<figcaption>' + key, body)

    def test_html_no_external_resources(self):
        body = self.render().lower()
        for text in ('<script', '<link', '<iframe', 'src=', 'url(', '@import'):
            self.assertNotIn(text, body)
        self.assertIn('<style>', body)

    def test_html_thresholds(self):
        body = self.render()
        self.assertEqual(body.count('<line class="warn"'), 4)
        self.assertEqual(body.count('<line class="fail"'), 4)
        self.assertIn('WARN threshold 7; FAIL threshold 5', body)

    def test_html_contingency(self):
        p, t = self.reports()
        body = render_html_report(p, t, STAMP)
        for row in p['design']:
            self.assertIn(escape(row['batch']), body)
            self.assertIn(escape(row['condition']), body)
        for key in ('chi2', 'dof', 'p_value'):
            self.assertIn(key + ': ' + str(p['checks']['batch_condition_confounding'][key]), body)

    def test_html_evidence_four_columns(self):
        body = self.render().split('<h2>Triage Evidence</h2>')[1]
        self.assertEqual(body.count('<th>'), 4)
        for finding in self.reports()[1]['findings']:
            for value in finding.values():
                self.assertIn(escape(value, quote=True), body)

    def test_html_xss_summary(self):
        p, t = self.reports()
        p.update(cohort_id=PAYLOAD, status=PAYLOAD, reason_codes=[PAYLOAD])
        body = render_html_report(p, t, PAYLOAD)
        self.assertNotIn('<script', body)
        self.assertGreaterEqual(body.count(escape(PAYLOAD, quote=True)), 4)

    def test_html_xss_sample_design(self):
        p, t = self.reports()
        p['samples'][0]['sample_id'] = PAYLOAD
        p['samples'][0]['rin'] = PAYLOAD
        p['design'][0].update(sample_id=PAYLOAD, condition=PAYLOAD, batch=PAYLOAD)
        body = render_html_report(p, t, STAMP)
        self.assertNotIn('<script', body)
        self.assertIn(escape(PAYLOAD, quote=True), body)

    def test_html_xss_findings(self):
        p, t = self.reports()
        p['per_sample_findings'] = [dict(sample_id=PAYLOAD, findings=[PAYLOAD], reason_codes=[PAYLOAD])]
        t['findings'] = [dict.fromkeys(('fact', 'inference', 'risk', 'evidence_id', 'action_recommendation'), PAYLOAD)]
        body = render_html_report(p, t, STAMP)
        self.assertNotIn('<script', body)
        self.assertEqual(body.count(escape(PAYLOAD, quote=True)), 8)

    def test_html_legacy_report(self):
        p = precheck.run(self.manifest)
        body = render_html_report(p, triage.run(p), STAMP)
        self.assertIn('Raw QC metrics unavailable', body)
        self.assertIn('Design rows unavailable', body)

    def test_html_deterministic_bundles(self):
        a, b = self.bundle(html=True), self.bundle(html=True, target='b')
        for path in a.iterdir():
            self.assertEqual(path.read_bytes(), (b / path.name).read_bytes())

    def test_html_bundle_hash(self):
        a = self.bundle(html=True)
        digest = hashlib.sha256((a / 'report.html').read_bytes()).hexdigest()
        self.assertEqual(json.loads((a / 'bundle.json').read_text())['files']['report.html'], digest)

    def test_html_checksum(self):
        a = self.bundle(html=True)
        digest = hashlib.sha256((a / 'report.html').read_bytes()).hexdigest()
        self.assertIn(digest + '  report.html\n', (a / 'checksums.sha256').read_text())

    def test_html_utf8_lf(self):
        body = (self.bundle(html=True) / 'report.html').read_bytes()
        self.assertNotIn(b'\r', body)
        self.assertIn('Batch × Condition', body.decode('utf-8'))

    def test_default_five_files(self):
        self.assertEqual({p.name for p in self.bundle().iterdir()},
                         {'precheck.json', 'triage.json', 'report.md', 'bundle.json', 'checksums.sha256'})

    def test_html_preserves_existing_reports(self):
        a, b = self.bundle(), self.bundle(html=True, target='b')
        for name in ('precheck.json', 'triage.json', 'report.md'):
            self.assertEqual((a / name).read_bytes(), (b / name).read_bytes())

    def test_cli_import(self):
        code, body = self.call(self.import_args())
        self.assertEqual(code, 0)
        self.assertTrue(json.loads(body)['valid'])
        self.assertTrue((self.root / 'imported' / 'manifest.json').is_file())

    def test_cli_import_html(self):
        code, body = self.call(self.import_args() + ['--compile-out', self.root / 'compiled', '--html', '--no-kb'])
        self.assertEqual(code, 0)
        self.assertIn('report.html', json.loads(body)['files'])
        self.assertTrue((self.root / 'compiled' / 'report.html').is_file())

    def test_cli_diff_json(self):
        a, b = self.bundle(), self.bundle('degraded_rin_warn', target='b')
        code, body = self.call(['diff', a, b, '--format', 'json'])
        self.assertEqual(code, 0)
        self.assertEqual(json.loads(body), diff_bundles(a, b))

    def test_cli_diff_markdown(self):
        a, b = self.bundle(), self.bundle('degraded_rin_warn', target='b')
        code, body = self.call(['diff', a, b, '--format', 'md'])
        self.assertEqual(code, 0)
        self.assertEqual(body, render_diff_markdown(diff_bundles(a, b)))

    def test_cli_run_html(self):
        manifest = self.root / 'manifest.json'
        manifest.write_text(json.dumps(self.manifest), encoding='utf-8')
        code, body = self.call(['run', manifest, '--out', self.root / 'run', '--html', '--no-kb', '--fixed-timestamp', STAMP])
        self.assertEqual(code, 0)
        self.assertEqual(json.loads(body)['generated_at'], STAMP)
        self.assertTrue((self.root / 'run' / 'report.html').is_file())

    def test_cli_ascii_stdout_subprocess(self):
        a, b = self.bundle(), self.bundle('degraded_rin_warn', target='b')
        env = dict(os.environ, PYTHONIOENCODING='ascii', PYTHONPATH=str(ROOT / 'src'))
        result = subprocess.run([sys.executable, '-m', 'drylab_compiler', 'diff', str(a), str(b), '--format', 'md'],
                                env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        self.assertEqual(result.returncode, 0, result.stderr.decode('utf-8'))
        self.assertIn('PASS → WARN', result.stdout.decode('utf-8'))


if __name__ == '__main__':
    unittest.main()
