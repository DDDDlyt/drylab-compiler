"""Import synthetic nf-core sample sheets and MultiQC general statistics."""

import csv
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
