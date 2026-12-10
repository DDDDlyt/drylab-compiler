"""Deterministic comparisons of compiled bundle reports."""

import hashlib
import json
from pathlib import Path
import re

from .compiler import _cell


def _strings(value):
    return isinstance(value, list) and all(isinstance(v, str) and v for v in value)


def _load(directory):
    root = Path(directory)
    bodies, reports = {}, {}
    try:
        for name in ("precheck.json", "triage.json", "bundle.json", "checksums.sha256"):
            path = root / name
            if path.is_symlink() or not path.is_file():
                raise ValueError(f"missing or non-regular bundle file: {name}")
            bodies[name] = path.read_bytes()
            if name.endswith(".json"):
                reports[name] = json.loads(bodies[name].decode("utf-8"))
        hashes = {}
        for line in bodies["checksums.sha256"].decode("utf-8").splitlines():
            match = re.fullmatch(r"([0-9a-fA-F]{64})  ([A-Za-z0-9_][A-Za-z0-9_.-]*)", line)
            if not match or ".." in match[2] or match[2] in hashes:
                raise ValueError("invalid or duplicate checksum entry")
            hashes[match[2]] = match[1].lower()
        for name in ("precheck.json", "triage.json", "bundle.json", "report.md"):
            if name not in hashes:
                raise ValueError(f"missing checksum: {name}")
            if name in bodies and hashlib.sha256(bodies[name]).hexdigest() != hashes[name]:
                raise ValueError(f"checksum mismatch: {name}")
        p, t, b = (reports[n] for n in ("precheck.json", "triage.json", "bundle.json"))
        for report in (p, t, b):
            if (not isinstance(report, dict)
                    or not isinstance(report.get("cohort_id"), str)
                    or not report["cohort_id"].strip()
                    or report.get("status") not in ("PASS", "WARN", "FAIL")):
                raise ValueError("invalid bundle cohort or status")
        if any(r["cohort_id"] != p["cohort_id"] or r["status"] != p["status"] for r in (t, b)):
            raise ValueError("inconsistent bundle cohort or status")
        if not isinstance(b.get("files"), dict) or any(
                b["files"].get(n) != hashes[n] for n in ("precheck.json", "triage.json", "report.md")):
            raise ValueError("inconsistent bundle file checksums")
        if not _strings(p.get("reason_codes")) or not isinstance(p.get("checks"), dict):
            raise ValueError("invalid precheck reasons or checks")
        if not isinstance(t.get("findings"), list) or not isinstance(t.get("kb"), dict):
            raise ValueError("invalid triage report")
        for finding in t["findings"]:
            if not isinstance(finding, dict) or any(not isinstance(finding.get(k), str) for k in (
                    "fact", "inference", "risk", "evidence_id", "action_recommendation")):
                raise ValueError("invalid triage finding")
        samples = {}
        if not isinstance(p.get("per_sample_findings"), list):
            raise ValueError("invalid per_sample_findings")
        for row in p["per_sample_findings"]:
            if (not isinstance(row, dict) or not isinstance(row.get("sample_id"), str)
                    or not row["sample_id"] or row["sample_id"] in samples
                    or not _strings(row.get("findings")) or not _strings(row.get("reason_codes"))):
                raise ValueError("invalid sample findings")
            samples[row["sample_id"]] = set(row["findings"])
        return p, samples, hashes
    except (OSError, UnicodeError, ValueError) as error:
        raise ValueError(f"invalid bundle {root.name}: {error}") from error


def diff_bundles(dir_a: str | Path, dir_b: str | Path) -> dict:
    """Compare QC findings and declared checksums; omit unchanged entries."""
    a, sa, ha = _load(dir_a)
    b, sb, hb = _load(dir_b)
    sample_deltas = {}
    for sid in sorted(sa.keys() | sb.keys()):
        added = sorted(sb.get(sid, set()) - sa.get(sid, set()))
        removed = sorted(sa.get(sid, set()) - sb.get(sid, set()))
        if added or removed:
            sample_deltas[sid] = {"added": added, "removed": removed}
    changes = {}
    for name in sorted(ha.keys() | hb.keys()):
        if ha.get(name) != hb.get(name):
            changes[name] = {"from": ha.get(name), "to": hb.get(name),
                             "change": "added" if name not in ha else (
                                 "removed" if name not in hb else "changed")}
    return {"cohort_a": a["cohort_id"], "cohort_b": b["cohort_id"],
            "status_change": {"from": a["status"], "to": b["status"],
                              "changed": a["status"] != b["status"]},
            "added_reason_codes": sorted(set(b["reason_codes"]) - set(a["reason_codes"])),
            "removed_reason_codes": sorted(set(a["reason_codes"]) - set(b["reason_codes"])),
            "sample_deltas": sample_deltas, "file_checksum_changes": changes}


def render_diff_markdown(diff_obj: dict) -> str:
    """Render all comparison categories in stable order."""
    d = diff_obj
    status = d["status_change"]
    lines = ["# Bundle comparison", "", f"Cohort: {_cell(d['cohort_a'])} → {_cell(d['cohort_b'])}",
             f"Status: {_cell(status['from'])} → {_cell(status['to'])}", ""]
    for label, key in (("Added reasons", "added_reason_codes"), ("Removed reasons", "removed_reason_codes")):
        lines.append(f"{label}: " + (", ".join(map(_cell, sorted(d[key]))) or "none"))
    lines.extend(["", "## Sample findings", ""])
    for sid, delta in sorted(d["sample_deltas"].items()):
        lines.append(f"- {_cell(sid)}: added {', '.join(map(_cell, delta['added'])) or 'none'}; "
                     f"removed {', '.join(map(_cell, delta['removed'])) or 'none'}")
    if not d["sample_deltas"]:
        lines.append("None.")
    lines.extend(["", "## File checksum changes", ""])
    for name, change in sorted(d["file_checksum_changes"].items()):
        lines.append(f"- {_cell(name)}: {_cell(change['change'])}")
    if not d["file_checksum_changes"]:
        lines.append("None.")
    return "\n".join(lines) + "\n"
