"""Verify synthetic cohort statuses, output hashes, and reproducibility."""

import hashlib
import json
from pathlib import Path
import sys
import tempfile


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from drylab_compiler.compiler import compile_manifest


FILES = ("precheck.json", "triage.json", "report.md", "bundle.json")
TIMESTAMP = "2026-12-10T00:00:00Z"


def check(condition, label):
    if not condition:
        raise AssertionError(label)
    print(f"[PASS] {label}")


def main():
    examples = REPO_ROOT / "examples" / "synthetic_rnaseq_cohort"
    cases = (
        ("clean_pass.json", "PASS"),
        ("batch_confounded_fail.json", "FAIL"),
        ("degraded_rin_warn.json", "WARN"),
    )
    with tempfile.TemporaryDirectory(prefix="drylab-verify-") as temporary:
        for filename, expected in cases:
            manifest = json.loads((examples / filename).read_text(encoding="utf-8"))
            runs = []
            for run in (1, 2):
                destination = Path(temporary) / Path(filename).stem / f"run_{run}"
                bundle = compile_manifest(
                    manifest, destination, kb_client=None,
                    fixed_timestamp=TIMESTAMP,
                )
                contents = {
                    name: (destination / name).read_bytes()
                    for name in (*FILES, "checksums.sha256")
                }
                precheck = json.loads(contents["precheck.json"])
                label = f"{filename} run {run}"
                check(bundle["status"] == expected
                      and precheck["status"] == expected
                      and json.loads(contents["bundle.json"])["status"] == expected,
                      f"{label}: status {expected}")
                if expected == "FAIL":
                    check("BATCH_CONFOUNDED" in precheck["reason_codes"],
                          f"{label}: BATCH_CONFOUNDED")
                entries = [line.split("  ", 1) for line in
                           contents["checksums.sha256"].decode("utf-8").splitlines()]
                check(len(entries) == len(FILES)
                      and {name for digest, name in entries} == set(FILES),
                      f"{label}: checksum file list")
                for digest, name in entries:
                    check(hashlib.sha256(contents[name]).hexdigest() == digest,
                          f"{label}: SHA-256 {name}")
                runs.append(contents)
            for name in (*FILES, "checksums.sha256"):
                check(runs[0][name] == runs[1][name],
                      f"{filename}: identical bytes {name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
