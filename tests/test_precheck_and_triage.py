"""QC boundaries, statistical checks, triage, and loopback HTTP integration."""
import json
import math
import socket
import threading
import unittest
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, urlsplit
from tests import manifest
from drylab_compiler import precheck, triage


class PrecheckTests(unittest.TestCase):
    def test_balanced_table(self):
        result = precheck.run(manifest())
        self.assertEqual(result["status"], "PASS")
        check = result["checks"]["batch_condition_confounding"]
        self.assertEqual(check["status"], "PASS")
        self.assertEqual(check["dof"], 1)
        self.assertAlmostEqual(check["p_value"], 1)

    def test_confounded_table(self):
        m = manifest()
        for row in m["design"]:
            row["batch"] = row["condition"]
        result = precheck.run(m)
        self.assertEqual(result["status"], "FAIL")
        self.assertIn("BATCH_CONFOUNDED", result["reason_codes"])
        check = result["checks"]["batch_condition_confounding"]
        self.assertEqual(check["status"], "FAIL")
        self.assertLess(check["p_value"], .05)
        self.assertAlmostEqual(check["chi2"], 8)

    def test_degenerate_tables(self):
        # The API represents not-applicable tables as PASS with zero dof.
        for key in ("batch", "condition"):
            m = manifest()
            for row in m["design"]:
                row[key] = "one"
            self.assertEqual(precheck.run(m)["checks"]["batch_condition_confounding"],
                             dict(status="PASS", chi2=0.0, dof=0, p_value=1.0))

    def test_gamma_nonpositive(self):
        for x in (-10, 0):
            self.assertEqual(precheck._gammaincc(.5, x), 1.0)

    def test_gamma_small(self):
        for x in (.001, .5, 1):
            self.assertAlmostEqual(precheck._gammaincc(1, x), math.exp(-x), places=12)
            self.assertAlmostEqual(precheck._gammaincc(.5, x), math.erfc(math.sqrt(x)), places=12)

    def test_gamma_large(self):
        for x in (5, 20, 100):
            self.assertAlmostEqual(precheck._gammaincc(1, x) / math.exp(-x), 1, places=12)

    def test_insufficient_replicates(self):
        r = precheck.run(manifest((1, 1)))
        self.assertEqual(r["status"], "FAIL")
        self.assertIn("INSUFFICIENT_REPLICATES", r["reason_codes"])

    def test_two_replicates(self):
        r = precheck.run(manifest((2, 2)))
        self.assertEqual(r["status"], "WARN")
        self.assertEqual(r["reason_codes"], ["LOW_REPLICATE_COUNT"])

    def test_imbalanced_groups(self):
        r = precheck.run(manifest((4, 6)))
        self.assertEqual(r["status"], "WARN")
        self.assertEqual(r["reason_codes"], ["IMBALANCED_GROUPS"])

    def check_boundary(self, key, code, fail, warn, direction):
        step = 1 if key == "total_reads" else .01
        for value, status in ((warn, "PASS"), (warn - direction * step, "PASS"),
                              (warn + direction * step, "WARN"), (fail, "WARN"),
                              (fail - direction * step, "WARN"), (fail + direction * step, "FAIL")):
            with self.subTest(key=key, value=value):
                m = manifest()
                m["samples"][0][key] = value
                r = precheck.run(m)
                self.assertEqual(r["status"], status)
                if status == "PASS":
                    self.assertEqual(r["reason_codes"], [])
                    self.assertEqual(r["per_sample_findings"], [])
                else:
                    reason = f"QC_{code}_{status}"
                    self.assertEqual(r["reason_codes"], [reason])
                    self.assertEqual(r["per_sample_findings"], [dict(
                        sample_id=m["samples"][0]["sample_id"],
                        findings=[key + ":" + status], reason_codes=[reason])])

    def test_rin_boundaries(self):
        self.check_boundary("rin", "RIN", 5, 7, -1)

    def test_reads_boundaries(self):
        self.check_boundary("total_reads", "READS", 10000000, 20000000, -1)

    def test_q30_boundaries(self):
        self.check_boundary("q30_pct", "Q30", 75, 85, -1)

    def test_mapping_boundaries(self):
        self.check_boundary("mapping_rate_pct", "MAPPING", 50, 75, -1)

    def test_rrna_boundaries(self):
        self.check_boundary("rrna_pct", "RRNA", 30, 15, 1)

    def test_duplication_boundaries(self):
        self.check_boundary("duplication_pct", "DUPLICATION", 75, 55, 1)

    def test_mixed_strandedness(self):
        m = manifest()
        m["samples"][0]["strandedness"] = "forward"
        r = precheck.run(m)
        self.assertEqual(r["status"], "FAIL")
        self.assertEqual(r["reason_codes"], ["MIXED_STRANDEDNESS"])


class TriageTests(unittest.TestCase):
    def test_finding_fields(self):
        m = manifest()
        m["samples"][0]["rin"] = 4
        r = triage.run(precheck.run(m))
        self.assertEqual(len(r["findings"]), 2)
        for finding in r["findings"]:
            self.assertEqual(set(finding), {"fact", "inference", "risk", "evidence_id", "action_recommendation"})
            self.assertTrue(all(isinstance(v, str) and v for v in finding.values()))

    def test_ordering(self):
        m = manifest()
        m["samples"][0]["rin"] = 4
        m["samples"][-1]["q30_pct"] = 70
        p = precheck.run(m)
        first = triage.run(p)
        p["reason_codes"] = list(reversed(p["reason_codes"])) * 2
        p["per_sample_findings"].reverse()
        self.assertEqual(first, triage.run(p))
        keys = [(f["evidence_id"], f["fact"]) for f in first["findings"]]
        self.assertEqual(keys, sorted(keys))

    def test_pass_summary(self):
        r = triage.run(precheck.run(manifest()))
        self.assertEqual(r["status"], "PASS")
        self.assertEqual(len(r["findings"]), 1)
        self.assertEqual(r["findings"][0]["fact"], "PASS")
        self.assertEqual(r["findings"][0]["evidence_id"], "precheck:summary")

    def test_disabled_kb(self):
        self.assertEqual(triage.run(precheck.run(manifest()), kb=None)["kb"], {"status": "disabled"})


class KBHTTPTests(unittest.TestCase):
    def request(self, status, body):
        paths = []

        class Handler(BaseHTTPRequestHandler):
            def do_GET(self):
                paths.append(self.path)
                self.send_response(status)
                self.end_headers()
                self.wfile.write(body)

            def log_message(self, *args):
                pass

        server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        thread = threading.Thread(target=server.serve_forever, kwargs={"poll_interval": .01}, daemon=True)
        thread.start()
        try:
            client = triage.KBClient(f"http://127.0.0.1:{server.server_port}", timeout=2)
            result = client.search("RNA seq & QC", k=2)
            self.assertEqual(urlsplit(paths[0]).path, "/search")
            self.assertEqual(parse_qs(urlsplit(paths[0]).query), {"q": ["RNA seq & QC"], "k": ["2"]})
            return result
        finally:
            server.shutdown()
            server.server_close()
            thread.join(timeout=3)
            self.assertFalse(thread.is_alive())

    def test_valid_json(self):
        for payload in ({"hits": ["QC"]}, ["QC"]):
            self.assertEqual(self.request(200, json.dumps(payload).encode()), dict(status="ok", results=payload))

    def test_http_500(self):
        self.assertEqual(self.request(500, b"unavailable"), dict(status="degraded", error="HTTPError"))

    def test_malformed_json(self):
        self.assertEqual(self.request(200, b"{broken"), dict(status="degraded", error="JSONDecodeError"))

    def test_scalar_json(self):
        self.assertEqual(self.request(200, b"42"), dict(status="degraded", error="invalid_results"))

    def test_connection_refused(self):
        with socket.socket() as sock:
            sock.bind(("127.0.0.1", 0))
            port = sock.getsockname()[1]
        result = triage.KBClient(f"http://127.0.0.1:{port}", timeout=.5).search("QC")
        self.assertEqual(result, dict(status="degraded", error="URLError"))
