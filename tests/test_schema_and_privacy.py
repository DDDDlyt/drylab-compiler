"""Schema type/range constraints and recursive privacy screening."""
import unittest
from tests import manifest
from drylab_compiler import schema, privacy_lint


class SchemaTests(unittest.TestCase):
    def test_valid(self):
        self.assertEqual(schema.validate(manifest()), [])

    def test_non_dict(self):
        for value in (None, [], "manifest", 1):
            with self.subTest(value=value):
                self.assertEqual(schema.validate(value), ["manifest must be object"])

    def test_missing_top_level(self):
        for key in manifest():
            with self.subTest(key=key):
                m = manifest()
                del m[key]
                self.assertTrue(any(key in e for e in schema.validate(m)))

    def test_empty_cohort(self):
        for value in ("", "  ", None):
            m = manifest()
            m["cohort_id"] = value
            self.assertIn("cohort_id must be non-empty string", schema.validate(m))

    def test_synthetic_required(self):
        for value in (False, None, 1, "true"):
            m = manifest()
            m["synthetic"] = value
            self.assertIn("synthetic must be true", schema.validate(m))

    def test_bool_replicate(self):
        m = manifest()
        m["design"][0]["replicate"] = True
        self.assertIn("design[0].replicate must be int >=1", schema.validate(m))

    def test_bool_metrics(self):
        for key in ("rin", "total_reads", "q30_pct", "mapping_rate_pct", "rrna_pct", "duplication_pct"):
            for value in (True, False):
                with self.subTest(key=key, value=value):
                    m = manifest()
                    m["samples"][0][key] = value
                    self.assertIn(f"samples[0].{key} must be numeric, not bool", schema.validate(m))

    def test_nonfinite_and_negative_metrics(self):
        for key in ("rin", "total_reads", "q30_pct", "mapping_rate_pct", "rrna_pct", "duplication_pct"):
            for value in (float("nan"), float("inf"), -float("inf"), -1):
                with self.subTest(key=key, value=value):
                    m = manifest()
                    m["samples"][0][key] = value
                    self.assertIn(f"samples[0].{key} must be finite non-negative", schema.validate(m))

    def test_upper_limits(self):
        for key, limit in (("rin", 10), ("q30_pct", 100), ("mapping_rate_pct", 100), ("rrna_pct", 100), ("duplication_pct", 100)):
            with self.subTest(key=key):
                m = manifest()
                m["samples"][0][key] = limit
                self.assertEqual(schema.validate(m), [])
                m["samples"][0][key] += .01
                self.assertIn(f"samples[0].{key} must be <={limit}", schema.validate(m))

    def test_replicate_range_and_type(self):
        for value in (0, -1, 1.5, "1"):
            m = manifest()
            m["design"][0]["replicate"] = value
            self.assertIn("design[0].replicate must be int >=1", schema.validate(m))

    def test_duplicate_ids(self):
        for section in ("design", "samples"):
            m = manifest()
            m[section].append(dict(m[section][0]))
            self.assertIn(f"{section} sample_id values must be unique", schema.validate(m))

    def test_mismatched_ids(self):
        m = manifest()
        m["samples"][0]["sample_id"] = "different"
        self.assertIn("design and samples sample_id mismatch", schema.validate(m))

    def test_invalid_rows(self):
        for section in ("design", "samples"):
            m = manifest()
            m[section][0] = None
            self.assertIn(f"{section}[0] must be object", schema.validate(m))


class PrivacyTests(unittest.TestCase):
    def test_patient_keys(self):
        for key in ("patient_name", "patient_id", "患者", "姓名"):
            with self.subTest(key=key):
                m = manifest()
                m["nested"] = [{key: "synthetic"}]
                self.assertIn("PRIVACY_BLOCKED: PII patient label", privacy_lint.lint(m))

    def test_contact_and_id_text(self):
        for value, label in (("a@example.com", "email"), ("13800138000", "phone"), ("110101199001011234", "ID number")):
            with self.subTest(value=value):
                m = manifest()
                m["nested"] = [{"note": value}]
                self.assertIn("PRIVACY_BLOCKED: PII " + label, privacy_lint.lint(m))

    def test_hospital_markers(self):
        for value in ("医院", "Hospital", "clinic", "medical center"):
            m = manifest()
            m["note"] = value
            self.assertIn("PRIVACY_BLOCKED: PII hospital marker", privacy_lint.lint(m))

    def test_large_numeric_reads_allowed(self):
        for value in (25000000, 45000000, 13800138000):
            with self.subTest(value=value):
                m = manifest()
                m["samples"][0]["total_reads"] = value
                self.assertEqual(schema.validate(m), [])
                self.assertEqual(privacy_lint.lint(m), [])

    def test_invalid_manifest(self):
        self.assertEqual(privacy_lint.lint([]), ["PRIVACY_INVALID_MANIFEST: manifest must be object"])

    def test_synthetic_required(self):
        m = manifest()
        del m["synthetic"]
        self.assertEqual(privacy_lint.lint(m), ["PRIVACY_SYNTHETIC_REQUIRED: synthetic must be true"])

    def test_deterministic_deduplicated_errors(self):
        m = manifest()
        m["notes"] = ["hospital", "hospital", "a@example.com"]
        errors = privacy_lint.lint(m)
        self.assertEqual(errors, sorted(set(errors)))
        self.assertEqual(len(errors), 2)
