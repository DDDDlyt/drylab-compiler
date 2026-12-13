"""Verify an existing output directory offline without rebuilding or modifying it.

Usage: python scripts/check_bundle.py DIR [--expect SHA256] [--json]
Pass a previously trusted SHA-256 of checksums.sha256 to detect a replacement
of the whole bundle. Without it this checks internal consistency only.
Use a dedicated output directory: extra files, links and subdirectories fail.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import stat
import sys

MANIFEST = "checksums.sha256"
REQUIRED = {"report.md", "precheck.json", "triage.json", "bundle.json"}
OPTIONAL = {"report.html"}


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def unique_pairs(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError("duplicate JSON key in bundle.json")
        result[key] = value
    return result


def verify(directory, expect=None):
    root = Path(directory)
    if root.is_symlink() or not root.is_dir():
        raise ValueError("expected a regular directory")
    files = set()
    for entry in root.iterdir():
        if not stat.S_ISREG(entry.lstat().st_mode):
            raise ValueError("unexpected link, directory or special file")
        files.add(entry.name)
    if MANIFEST not in files:
        raise ValueError("missing checksums.sha256")
    if (root / MANIFEST).stat().st_size > 8192:
        raise ValueError("oversized checksum manifest")
    raw = (root / MANIFEST).read_bytes()
    fingerprint = hashlib.sha256(raw).hexdigest()
    if expect is not None and fingerprint != expect.lower():
        raise ValueError("manifest differs from trusted fingerprint")
    claims = {}
    for line in raw.decode("ascii").splitlines():
        match = re.fullmatch(r"([a-f0-9]{64})  ([a-z.]+)", line)
        if not match or match[2] not in REQUIRED | OPTIONAL:
            raise ValueError("malformed or unexpected checksum entry")
        if match[2] in claims:
            raise ValueError("duplicate checksum entry")
        claims[match[2]] = match[1]
    if not REQUIRED.issubset(claims) or set(claims) != files - {MANIFEST}:
        raise ValueError("missing or extra files (check for stale report.html)")
    for name, expected in claims.items():
        if digest(root / name) != expected:
            raise ValueError(f"digest mismatch: {name}")
    metadata = root / "bundle.json"
    if metadata.stat().st_size > 1024 * 1024:
        raise ValueError("oversized bundle.json")
    data = json.loads(metadata.read_text(encoding="utf-8"), object_pairs_hook=unique_pairs)
    payload = {k: v for k, v in claims.items() if k != "bundle.json"}
    if not isinstance(data, dict) or data.get("files") != payload:
        raise ValueError("bundle.json file map disagrees with checksums.sha256")
    return {"ok": True, "count": len(claims), "manifest_sha256": fingerprint,
            "pinned": expect is not None}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory")
    parser.add_argument("--expect")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    try:
        result = verify(args.directory, args.expect)
    except (OSError, ValueError, RecursionError) as exc:
        result = {"ok": False, "error": str(exc)}
    if args.json:
        print(json.dumps(result, sort_keys=True))
    elif result["ok"]:
        mode = "pinned" if result["pinned"] else "consistency only"
        print(f"OK ({mode}): {result['count']} files; manifest SHA-256 {result['manifest_sha256']}")
    else:
        print("FAIL:", result["error"], file=sys.stderr)
    return 0 if result["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
