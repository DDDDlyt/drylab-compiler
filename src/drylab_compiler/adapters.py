"""Import synthetic nf-core sample sheets and MultiQC / STAR statistics."""

import csv
import json
from pathlib import Path

from . import privacy_lint, schema


ALIASES = {
    "rin": ("rin",),
    "total_reads": ("total_reads", "FastQC_mqc-generalstats-fastqc-total_sequences"),
    "q30_pct": ("q30_pct",),
    "mapping_rate_pct": ("mapping_rate_pct", "STAR_mqc-generalstats-star-uniquely_mapped_percent"),
    "rrna_pct": ("rrna_pct", "RSeQC_mqc-generalstats-rseqc-rrna_pct"),
    "duplication_pct": ("duplication_pct", "FastQC_mqc-generalstats-fastqc-percent_duplicates"),
}


def _read_table(path, auto=False):
    try:
        with Path(path).open(encoding="utf-8-sig", newline="") as stream:
            header = stream.readline()
            stream.seek(0)
            delimiter = "\t" if auto and "\t" in header else ","
            reader = csv.DictReader(stream, delimiter=delimiter, strict=True)
            fields = reader.fieldnames
            if not fields or any(not f.strip() for f in fields) or len(set(fields)) != len(fields):
                raise ValueError("missing, empty, or duplicate headers")
            rows = list(reader)
            if not rows:
                raise ValueError("table must contain samples")
            for index, row in enumerate(rows, 2):
                if None in row or any(value is None for value in row.values()):
                    raise ValueError(f"row {index}: field count does not match header")
            return fields, rows
    except (OSError, UnicodeError, csv.Error, ValueError) as error:
        raise ValueError(f"invalid table {Path(path).name}: {error}") from error


def _column(fields, names):
    matches = [name for name in names if name in fields]
    if len(matches) != 1:
        raise ValueError("expected exactly one column: " + " / ".join(names))
    return matches[0]


def import_nfcore_multiqc(samplesheet_csv: str | Path, multiqc_tsv: str | Path,
                         cohort_id: str, organism: str = "Homo sapiens (synthetic)",
                         assay: str = "RNA-seq", synthetic: bool = True) -> dict:
    """Validate and import tables; absent optional columns get safe defaults.

    Batch defaults to batch_1, strandedness to auto, and replicate to the
    one-based row count within each condition. Explicit blank values fail.
    """
    fields, rows = _read_table(samplesheet_csv)
    id_column = _column(fields, ("sample_id", "sample"))
    _column(fields, ("condition",))
    design, strandedness, counts = [], {}, {}
    for row in rows:
        sid, condition = row[id_column].strip(), row["condition"].strip()
        if not sid or sid in strandedness or not condition:
            raise ValueError("samplesheet requires unique non-empty sample IDs and conditions")
        counts[condition] = counts.get(condition, 0) + 1
        try:
            replicate = int(row.get("replicate", str(counts[condition])))
        except ValueError as error:
            raise ValueError(f"sample {sid}: replicate must be an integer") from error
        design.append({"sample_id": sid, "condition": condition,
                       "batch": row.get("batch", "batch_1").strip(),
                       "replicate": replicate})
        strandedness[sid] = row.get("strandedness", "auto").strip()
    fields, rows = _read_table(multiqc_tsv, auto=True)
    id_column = _column(fields, ("sample_id", "Sample"))
    columns = {key: _column(fields, names) for key, names in ALIASES.items()}
    samples = {}
    for row in rows:
        sid = row[id_column].strip()
        if not sid or sid in samples or sid not in strandedness:
            raise ValueError("MultiQC requires unique sample IDs matching the samplesheet")
        sample = {"sample_id": sid, "strandedness": strandedness[sid]}
        for key, column in columns.items():
            try:
                sample[key] = float(row[column])
            except ValueError as error:
                raise ValueError(f"sample {sid}: {key} must be numeric") from error
        samples[sid] = sample
    if set(samples) != set(strandedness):
        raise ValueError("samplesheet and MultiQC sample IDs mismatch")
    manifest = {"cohort_id": cohort_id, "organism": organism, "assay": assay,
                "synthetic": synthetic, "design": design,
                "samples": [samples[row["sample_id"]] for row in design]}
    errors = privacy_lint.lint(manifest) + schema.validate(manifest)
    if errors:
        raise ValueError("; ".join(sorted(set(errors))))
    return manifest


def _parse_star_log(path: Path) -> dict[str, float]:
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"missing STAR Log.final.out: {path.name}")
    parsed: dict[str, float] = {}
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        if "|" not in line:
            continue
        key, raw_val = line.split("|", 1)
        label = key.strip()
        val_str = raw_val.strip().rstrip("%").strip()
        if label == "Number of input reads":
            try:
                parsed["total_reads"] = float(val_str)
            except ValueError as error:
                raise ValueError(f"{path.name}: invalid Number of input reads") from error
        elif label == "Uniquely mapped reads %":
            try:
                parsed["mapping_rate_pct"] = float(val_str)
            except ValueError as error:
                raise ValueError(f"{path.name}: invalid Uniquely mapped reads %") from error
    if "total_reads" not in parsed or "mapping_rate_pct" not in parsed:
        raise ValueError(f"{path.name}: missing required STAR metrics")
    return parsed


def import_star_fastqc_dir(
    samplesheet_csv: str | Path,
    metrics_dir: str | Path,
    cohort_id: str,
    organism: str = "Homo sapiens (synthetic)",
    assay: str = "RNA-seq",
    synthetic: bool = True,
) -> dict:
    """Import samplesheet CSV + per-sample STAR Log.final.out and optional .qc.json."""
    fields, rows = _read_table(samplesheet_csv)
    id_column = _column(fields, ("sample_id", "sample"))
    _column(fields, ("condition",))
    metrics_root = Path(metrics_dir)
    if not metrics_root.is_dir():
        raise ValueError("metrics_dir must be an existing directory")

    design, samples, seen, counts = [], [], set(), {}
    for row in rows:
        sid = row[id_column].strip()
        condition = row["condition"].strip()
        if not sid or sid in seen or not condition:
            raise ValueError("samplesheet requires unique non-empty sample IDs and conditions")
        if ".." in sid or any(ch in sid for ch in "/\\:\0"):
            raise ValueError(f"invalid sample_id path characters: {sid}")
        seen.add(sid)
        counts[condition] = counts.get(condition, 0) + 1
        try:
            replicate = int(row.get("replicate", str(counts[condition])))
        except ValueError as error:
            raise ValueError(f"sample {sid}: replicate must be an integer") from error
        design.append({
            "sample_id": sid,
            "condition": condition,
            "batch": row.get("batch", "batch_1").strip(),
            "replicate": replicate,
        })

        star_metrics = _parse_star_log(metrics_root / f"{sid}.Log.final.out")
        qc_json_path = metrics_root / f"{sid}.qc.json"
        qc_data: dict = {}
        if qc_json_path.exists():
            if qc_json_path.is_symlink() or not qc_json_path.is_file():
                raise ValueError(f"invalid qc.json for {sid}")
            try:
                loaded = json.loads(qc_json_path.read_text(encoding="utf-8"))
            except (OSError, UnicodeError, json.JSONDecodeError) as error:
                raise ValueError(f"invalid JSON in {qc_json_path.name}: {error}") from error
            if not isinstance(loaded, dict):
                raise ValueError(f"{qc_json_path.name} must be a JSON object")
            qc_data = loaded

        sample = {
            "sample_id": sid,
            "strandedness": row.get("strandedness", "auto").strip(),
            "total_reads": star_metrics["total_reads"],
            "mapping_rate_pct": star_metrics["mapping_rate_pct"],
        }
        for key in ("rin", "q30_pct", "rrna_pct", "duplication_pct"):
            raw = qc_data[key] if key in qc_data else row.get(key)
            if raw is None or (isinstance(raw, str) and not raw.strip()):
                raise ValueError(f"sample {sid}: missing required metric {key}")
            if isinstance(raw, bool):
                raise ValueError(f"sample {sid}: {key} must be numeric")
            try:
                sample[key] = float(raw)
            except (TypeError, ValueError) as error:
                raise ValueError(f"sample {sid}: {key} must be numeric") from error
        samples.append(sample)

    manifest = {
        "cohort_id": cohort_id,
        "organism": organism,
        "assay": assay,
        "synthetic": synthetic,
        "design": design,
        "samples": samples,
    }
    errors = privacy_lint.lint(manifest) + schema.validate(manifest)
    if errors:
        raise ValueError("; ".join(sorted(set(errors))))
    return manifest
