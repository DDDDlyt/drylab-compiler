"""Regression coverage for adversarial JSON and HTTP boundaries."""
import io
import threading
import unittest
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from unittest.mock import patch

from tests import manifest
from drylab_compiler import precheck, privacy_lint, schema, triage
from drylab_compiler.compiler import compile_manifest


class InputHardeningTests(unittest.TestCase):
    def test_empty_cohorts_rejected_before_precheck(self):
        for sections in (("design",), ("samples",), ("design", "samples")):
            m = manifest()
            for section in sections:
                m[section] = []
                self.assertIn(f"{section} must be non-empty list", schema.validate(m))
            with patch.object(precheck, "run") as run:
                with self.assertRaises(ValueError):
                    compile_manifest(m, "unused")
                run.assert_not_called()

    def test_invalid_labels(self):
        for section, key in (("design", "condition"), ("design", "batch"),
                             ("samples", "strandedness")):
            for value in ("", " \t", None, 1, [], {}):
                m = manifest()
                m[section][0][key] = value
                self.assertIn(f"{section}[0].{key} must be non-empty string",
                              schema.validate(m))

    def test_cohort_validation_consistent(self):
        for value in ("a/b", "a\\b", "a:b", "a..b", ".a", "a.", "a\0b"):
            m = manifest()
            m["cohort_id"] = value
            self.assertTrue(schema.validate(m), value)
            with patch.object(precheck, "run") as run:
                with self.assertRaisesRegex(ValueError, "cohort_id"):
                    compile_manifest(m, "unused")
                run.assert_not_called()

    def test_unicode_nested_privacy(self):
        for value, label in (("ＰａＴｉＥｎＴ＿ＮａＭｅ", "patient label"),
                             ("ａ＠ｅｘａｍｐｌｅ．ｃｏｍ", "email"),
                             ("１３８００１３８０００", "phone"),
                             ("１１０１０１１９９００１０１１２３４", "ID number"),
                             ("Ho\u200bSpItAl", "hospital marker")):
            for nested in ([[{"note": value}]], [{value: ["synthetic"]}]):
                m = manifest()
                m["nested"] = nested
                self.assertIn("PRIVACY_BLOCKED: PII " + label, privacy_lint.lint(m))

    def test_zero_margins_do_not_change_statistics(self):
        expected = precheck._chi([[4, 0], [0, 4]])
        self.assertEqual(precheck._chi([[4, 0, 0], [0, 4, 0], [0, 0, 0]]), expected)
        for rows in ([], [[0, 0], [0, 0]], [[1, 0], [2, 0]], [[0, 0], [1, 2]]):
            self.assertEqual(precheck._chi(rows),
                             dict(status="PASS", chi2=0.0, dof=0, p_value=1.0))

    def test_malformed_reason_codes(self):
        for codes in (None, "QC_RIN_FAIL", {}, [None], [[]], [1, "QC"], [""], [" "]):
            report = precheck.run(manifest())
            report["reason_codes"] = codes
            with self.assertRaisesRegex(ValueError, "reason_codes"):
                triage.run(report)


class HTTPHardeningTests(unittest.TestCase):
    def test_redirect_is_not_followed(self):
        paths = []

        class Handler(BaseHTTPRequestHandler):
            def do_GET(self):
                paths.append(self.path)
                self.send_response(302)
                self.send_header("Location", "/unexpected")
                self.end_headers()

            def log_message(self, *args):
                pass

        server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        thread = threading.Thread(target=server.serve_forever,
                                  kwargs={"poll_interval": .01}, daemon=True)
        thread.start()
        try:
            result = triage.KBClient(f"http://127.0.0.1:{server.server_port}").search("QC")
            self.assertEqual(result, dict(status="degraded", error="HTTPError"))
            self.assertEqual(len(paths), 1)
        finally:
            server.shutdown()
            server.server_close()
            thread.join(timeout=3)

    def test_bounded_read_and_utf8(self):
        limit = triage.KBClient.MAX_RESPONSE_BYTES
        for body, error in ((b" " * (limit + 2), "response_too_large"),
                            (b"\xff", "UnicodeDecodeError"),
                            ('{"ok": true}'.encode("utf-16"), "UnicodeDecodeError")):
            response = io.BytesIO(body)
            response.status = 200
            with patch.object(response, "read", wraps=response.read) as read:
                with patch.object(triage.urllib.request, "build_opener") as opener:
                    opener.return_value.open.return_value = response
                    self.assertEqual(triage.KBClient().search("QC"),
                                     dict(status="degraded", error=error))
                read.assert_called_once_with(limit + 1)

    def test_non_http_url_rejected_without_io(self):
        with patch.object(triage.urllib.request, "build_opener") as opener:
            self.assertEqual(triage.KBClient("file:///unused").search("QC"),
                             dict(status="degraded", error="invalid_url"))
            opener.assert_not_called()
