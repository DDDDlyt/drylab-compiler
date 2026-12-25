"""Import public non-human GEO Series Matrix and raw count tables."""

import csv
import gzip
import json
import math
from pathlib import Path
import re

from . import privacy_lint, schema


GEO_ACCESSION_RE = re.compile(r"^GSE[0-9]{3,10}$")
GENE_ID_COLUMN = "gene_id"
QC_NUMERIC_KEYS = (
    "rin",
    "q30_pct",
    "mapping_rate_pct",
    "rrna_pct",
    "duplication_pct",
)
QC_BASELINE = {
    "rin": 8.0,
    "q30_pct": 90.0,
    "mapping_rate_pct": 85.0,
    "rrna_pct": 5.0,
    "duplication_pct": 15.0,
    "strandedness": "unknown",
}
CONDITION_KEYS = ("treatment", "condition", "strain", "genotype")


def _require_regular_file(path: Path, label: str) -> None:
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"{label} must be an existing regular file: {path.name}")


def _open_text(path: Path):
    """Open plain or gzip text deterministically with UTF-8 BOM handling."""
    if path.name.lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8-sig", newline="")
    return path.open(encoding="utf-8-sig", newline="")


def _unquote(text: str) -> str:
    text = text.strip()
    if len(text) >= 2 and text[0] == '"' and text[-1] == '"':
        text = text[1:-1].replace('""', '"')
    return text.strip()


def _parse_characteristic(text: str) -> tuple[str, str] | None:
    text = _unquote(text)
    if ":" not in text:
        return None
    key, value = text.split(":", 1)
    key = key.strip().lower()
    value = value.strip()
    if not key or not value:
        return None
    return key, value


def parse_series_matrix(path: str | Path) -> dict:
    """Parse key metadata fields from a GEO Series Matrix .txt or .txt.gz file."""
    matrix_path = Path(path)
    _require_regular_file(matrix_path, "series matrix")
    geo_accession = None
    accessions: list[str] = []
    titles: list[str] = []
    organisms: list[str] = []
    characteristic_rows: list[list[str]] = []
    try:
        with _open_text(matrix_path) as stream:
            for raw_line in stream:
                line = raw_line.rstrip("\r\n")
                if not line.startswith("!"):
                    continue
                parts = line.split("\t")
                field = parts[0].strip()
                values = [_unquote(part) for part in parts[1:]]
                if field == "!Series_geo_accession":
                    if values and values[0]:
                        geo_accession = values[0]
                elif field == "!Sample_geo_accession":
                    accessions = values
                elif field == "!Sample_title":
                    titles = values
                elif field == "!Sample_organism_ch1":
                    organisms = values
                elif field == "!Sample_characteristics_ch1":
                    characteristic_rows.append(values)
    except (OSError, UnicodeError, EOFError) as error:
        raise ValueError(f"invalid series matrix {matrix_path.name}: {error}") from error

    sample_count = max(len(accessions), len(titles), len(organisms))
    characteristics: list[dict[str, str]] = []
    for index in range(sample_count):
        sample_char: dict[str, str] = {}
        for row in characteristic_rows:
            if index >= len(row):
                continue
            parsed = _parse_characteristic(row[index])
            if parsed is not None:
                sample_char[parsed[0]] = parsed[1]
        characteristics.append(sample_char)

    return {
        "geo_accession": geo_accession,
        "series_geo_accession": geo_accession,
        "sample_geo_accession": accessions,
        "sample_accessions": accessions,
        "sample_title": titles,
        "sample_titles": titles,
        "sample_organism_ch1": organisms,
        "organisms": organisms,
        "characteristics": characteristics,
    }


def _replicate_number_from_title(title: str) -> int | None:
    match = re.search(r"(?i)(?<![a-z])rep\s*[_-]?\s*(\d+)", title)
    if match:
        return int(match.group(1))
    numbers = re.findall(r"\d+", title)
    if numbers:
        return int(numbers[-1])
    return None


def _compact_matches(title: str, column: str) -> bool:
    """Match a compact count column such as EGFP1 / 306_1 to a sample title."""
    title_cf = title.strip().casefold()
    column_cf = column.strip().casefold()
    if not title_cf or not column_cf:
        return False
    title_number = _replicate_number_from_title(title)
    match = re.search(r"(\d+)$", column_cf)
    if (
        (match is not None or title_number is None)
        and re.search(r"(?<![a-z0-9_])" + re.escape(column_cf) + r"(?![a-z0-9_])", title_cf)
    ):
        return True
    if not match:
        return False
    column_number = int(match.group(1))
    column_prefix = column_cf[:match.start()].rstrip(" _-")
    prefix_tokens = re.findall(r"[a-z0-9]+", column_prefix)
    if not prefix_tokens:
        return False
    if title_number is None or title_number != column_number:
        return False
    title_tokens = re.findall(r"[a-z0-9]+", title_cf)
    width = len(prefix_tokens)
    return any(
        title_tokens[index:index + width] == prefix_tokens
        for index in range(len(title_tokens) - width + 1)
    )


def _match_samples(
    accessions: list[str],
    titles: list[str],
    columns: list[str],
) -> dict[int, int]:
    """Map each series sample index to exactly one count-table column index."""
    mapping: dict[int, int] = {}
    used_columns: dict[int, int] = {}
    remaining = set(range(len(accessions)))

    for sample_index in sorted(remaining):
        accession = accessions[sample_index].strip()
        exact = [index for index, column in enumerate(columns) if column == accession]
        if exact:
            column_index = exact[0]
            if column_index in used_columns:
                raise ValueError(
                    f"ambiguous count column match for sample {accession}: {columns[column_index]}"
                )
            mapping[sample_index] = column_index
            used_columns[column_index] = sample_index
    remaining -= set(mapping)

    for sample_index in sorted(remaining):
        title = titles[sample_index].strip()
        if not title:
            continue
        exact = [index for index, column in enumerate(columns) if column == title]
        if exact:
            column_index = exact[0]
            if column_index in used_columns:
                raise ValueError(
                    f"ambiguous count column match for sample {accessions[sample_index]}: "
                    f"{columns[column_index]}"
                )
            mapping[sample_index] = column_index
            used_columns[column_index] = sample_index
    remaining -= set(mapping)

    candidates: dict[int, int] = {}
    for sample_index in sorted(remaining):
        title = titles[sample_index].strip()
        accession = accessions[sample_index].strip()
        matches = [
            column_index
            for column_index, column in enumerate(columns)
            if column_index not in used_columns and _compact_matches(title, column)
        ]
        if not matches:
            raise ValueError(
                f"unable to match sample {accession} ({title!r}) to a count column"
            )
        if len(matches) > 1:
            names = ", ".join(columns[index] for index in matches)
            raise ValueError(
                f"ambiguous count column match for sample {accession} ({title!r}): {names}"
            )
        candidates[sample_index] = matches[0]

    owners: dict[int, int] = {}
    for sample_index, column_index in candidates.items():
        if column_index in owners:
            other = owners[column_index]
            raise ValueError(
                f"ambiguous count column {columns[column_index]} matched multiple samples: "
                f"{accessions[other]}, {accessions[sample_index]}"
            )
        owners[column_index] = sample_index
        mapping[sample_index] = column_index
        used_columns[column_index] = sample_index

    if len(mapping) != len(accessions):
        raise ValueError("not all samples could be matched to count columns")
    return mapping


def _strip_replicate_suffix(title: str) -> str:
    text = title.strip()
    stripped = re.sub(r"(?i)(?:[\s,;_-]*rep\s*\d+)\s*$", "", text)
    if stripped == text:
        stripped = re.sub(r"[_-]?\d+\s*$", "", text)
    stripped = stripped.strip(" \t,;_-")
    return stripped or text


def _condition_for_sample(
    sample_id: str,
    characteristics: dict[str, str],
    title: str,
    condition_key: str | None,
) -> str:
    if condition_key is not None:
        key = condition_key.strip().lower()
        value = characteristics.get(key)
        if not value:
            raise ValueError(
                f"sample {sample_id}: missing condition_key {condition_key!r}"
            )
        return value
    for key in CONDITION_KEYS:
        value = characteristics.get(key)
        if value:
            return value
    return _strip_replicate_suffix(title)


def _batch_for_sample(
    characteristics: dict[str, str],
    batch_key: str,
) -> str:
    key = batch_key.strip().lower()
    value = characteristics.get(key)
    if value:
        return re.sub(r"\s+", "_", value.strip())
    return "batch_1"


def _read_counts(
    counts_path: Path,
    accessions: list[str],
    titles: list[str],
) -> tuple[list[str], list[list[int]], list[int]]:
    _require_regular_file(counts_path, "count matrix")
    try:
        with _open_text(counts_path) as stream:
            header_line = stream.readline()
            if not header_line:
                raise ValueError("count matrix is empty")
            stream.seek(0)
            delimiter = "\t" if "\t" in header_line else ","
            reader = csv.reader(stream, delimiter=delimiter, strict=True)
            raw_header = next(reader, None)
            if raw_header is None:
                raise ValueError("count matrix is empty")
            header = [field.strip() for field in raw_header]
            if not header or any(not field for field in header) or len(set(header)) != len(header):
                raise ValueError("count matrix has missing, empty, or duplicate headers")
            if header[0] != GENE_ID_COLUMN:
                raise ValueError("count matrix first column must be gene_id")
            columns = header[1:]
            if not columns:
                raise ValueError("count matrix has no sample columns")

            column_for_sample = _match_samples(accessions, titles, columns)
            sample_order_columns = [column_for_sample[index] for index in range(len(accessions))]
            totals = [0] * len(accessions)
            gene_ids: list[str] = []
            seen_genes: set[str] = set()
            matrix_rows: list[list[int]] = []

            for row_index, row in enumerate(reader, start=2):
                if not row:
                    continue
                if len(row) != len(header):
                    raise ValueError(f"row {row_index}: field count does not match header")
                gene_id = row[0].strip()
                if not gene_id or gene_id in seen_genes:
                    raise ValueError(f"row {row_index}: blank or duplicate gene_id")
                seen_genes.add(gene_id)
                gene_ids.append(gene_id)
                values: list[int] = []
                for sample_index, column_index in enumerate(sample_order_columns):
                    raw = row[column_index + 1].strip()
                    if not re.fullmatch(r"[0-9]+", raw):
                        raise ValueError(
                            f"NON_INTEGER_COUNTS: row {row_index}, sample "
                            f"{accessions[sample_index]} ({columns[column_index]}): "
                            f"{raw!r} is not a non-negative integer"
                        )
                    value = int(raw)
                    values.append(value)
                    totals[sample_index] += value
                matrix_rows.append(values)
    except ValueError:
        raise
    except (OSError, UnicodeError, csv.Error, EOFError) as error:
        raise ValueError(f"invalid count matrix {counts_path.name}: {error}") from error

    if not gene_ids:
        raise ValueError("count matrix must contain at least one gene row")
    return gene_ids, matrix_rows, totals


def _apply_qc_table(qc_path: str | Path, samples: list[dict]) -> None:
    path = Path(qc_path)
    _require_regular_file(path, "QC table")
    by_sample = {sample["sample_id"]: sample for sample in samples}
    seen: set[str] = set()

    try:
        with _open_text(path) as stream:
            header_line = stream.readline()
            if not header_line:
                raise ValueError("QC table is empty")
            stream.seek(0)
            delimiter = "\t" if "\t" in header_line else ","
            reader = csv.reader(stream, delimiter=delimiter, strict=True)
            raw_header = next(reader, None)
            if raw_header is None:
                raise ValueError("QC table is empty")
            header = [field.strip() for field in raw_header]
            if not header or any(not field for field in header) or len(set(header)) != len(header):
                raise ValueError("QC table has missing, empty, or duplicate headers")
            id_column = next(
                (name for name in ("sample_id", "Sample", "sample") if name in header),
                header[0],
            )
            id_index = header.index(id_column)
            indexes = {
                key: header.index(key)
                for key in (*QC_NUMERIC_KEYS, "strandedness")
                if key in header
            }
            for row_index, row in enumerate(reader, start=2):
                if not row:
                    continue
                if len(row) != len(header):
                    raise ValueError(f"QC table row {row_index}: field count does not match header")
                sample_id = row[id_index].strip()
                if not sample_id:
                    raise ValueError(f"QC table row {row_index}: blank sample_id")
                if sample_id in seen:
                    raise ValueError(f"QC table duplicate sample_id: {sample_id}")
                if sample_id not in by_sample:
                    raise ValueError(f"QC table unknown sample_id: {sample_id}")
                seen.add(sample_id)
                target = by_sample[sample_id]
                for key in QC_NUMERIC_KEYS:
                    if key not in indexes:
                        continue
                    raw = row[indexes[key]].strip()
                    if not raw:
                        raise ValueError(f"QC table {sample_id}.{key}: missing value")
                    try:
                        value = float(raw)
                    except ValueError as error:
                        raise ValueError(f"QC table {sample_id}.{key}: expected numeric value") from error
                    if not math.isfinite(value) or value < 0.0:
                        raise ValueError(f"QC table {sample_id}.{key}: must be finite non-negative")
                    target[key] = value
                if "strandedness" in indexes:
                    strandedness = row[indexes["strandedness"]].strip()
                    if strandedness:
                        target["strandedness"] = strandedness
    except ValueError:
        raise
    except (OSError, UnicodeError, csv.Error, EOFError) as error:
        raise ValueError(f"invalid QC table {path.name}: {error}") from error

    missing = [sample_id for sample_id in by_sample if sample_id not in seen]
    if missing:
        raise ValueError("QC table missing sample_id values: " + ", ".join(missing))


def import_geo_cohort(
    series_matrix_path: str | Path,
    counts_path: str | Path,
    out_dir: str | Path,
    *,
    cohort_id: str | None = None,
    condition_key: str | None = None,
    batch_key: str = "batch",
    qc_tsv: str | Path | None = None,
) -> tuple[dict, Path]:
    """Build, validate, and write a public non-human GEO cohort manifest + clean counts."""
    parsed = parse_series_matrix(series_matrix_path)
    geo_accession = parsed["geo_accession"]
    accessions = [value.strip() for value in parsed["sample_geo_accession"]]
    titles = [value.strip() for value in parsed["sample_title"]]
    organisms = [value.strip() for value in parsed["sample_organism_ch1"]]
    characteristics = parsed["characteristics"]
    sample_count = len(accessions)
    if sample_count == 0:
        raise ValueError("series matrix contains no samples")
    if len(titles) != sample_count or len(organisms) != sample_count:
        raise ValueError("series matrix sample metadata lengths do not match")
    if len(characteristics) != sample_count:
        raise ValueError("series matrix characteristics count does not match samples")
    if any(not accession for accession in accessions) or len(set(accessions)) != sample_count:
        raise ValueError("series matrix sample geo accessions must be unique non-empty values")
    unique_organisms = set(organisms)
    if len(unique_organisms) != 1:
        raise ValueError(
            "series matrix must contain exactly one organism: "
            + ", ".join(sorted(unique_organisms))
        )
    organism = organisms[0]

    design: list[dict] = []
    replicate_counts: dict[str, int] = {}
    for index, sample_id in enumerate(accessions):
        sample_char = characteristics[index]
        condition = _condition_for_sample(
            sample_id, sample_char, titles[index], condition_key
        )
        batch = _batch_for_sample(sample_char, batch_key)
        replicate_counts[condition] = replicate_counts.get(condition, 0) + 1
        design.append({
            "sample_id": sample_id,
            "condition": condition,
            "batch": batch,
            "replicate": replicate_counts[condition],
        })

    gene_ids, matrix_rows, totals = _read_counts(
        Path(counts_path), accessions, titles
    )

    samples: list[dict] = []
    for index, sample_id in enumerate(accessions):
        sample = {"sample_id": sample_id, "total_reads": totals[index]}
        sample.update(QC_BASELINE)
        samples.append(sample)
    if qc_tsv is not None:
        _apply_qc_table(qc_tsv, samples)
        qc_source = "measured_qc_table"
    else:
        qc_source = "derived_from_public_count_matrix"

    manifest = {
        "cohort_id": geo_accession if cohort_id is None else cohort_id,
        "organism": organism,
        "assay": "RNA-seq",
        "synthetic": False,
        "governance": "public_non_human_geo",
        "geo_accession": geo_accession,
        "qc_source": qc_source,
        "design": design,
        "samples": samples,
    }

    privacy_probe = dict(manifest)
    privacy_probe["source_metadata"] = parsed
    errors = sorted(set(
        privacy_lint.lint(privacy_probe) + schema.validate(manifest)
    ))
    if errors:
        raise ValueError("; ".join(errors))

    destination = Path(out_dir)
    if destination.is_symlink() or (destination.exists() and not destination.is_dir()):
        raise ValueError("out_dir must be an existing or new directory path")
    destination.mkdir(parents=True, exist_ok=True)
    manifest_path = destination / "manifest.json"
    clean_counts_path = destination / "counts.clean.tsv"
    for target in (manifest_path, clean_counts_path):
        if target.is_symlink() or (target.exists() and not target.is_file()):
            raise ValueError(f"output target must be a regular file: {target.name}")

    with manifest_path.open("w", encoding="utf-8", newline="\n") as stream:
        stream.write(json.dumps(manifest, sort_keys=True, indent=2, ensure_ascii=False) + "\n")
    with clean_counts_path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow([GENE_ID_COLUMN] + accessions)
        for gene_id, values in zip(gene_ids, matrix_rows):
            writer.writerow([gene_id] + values)

    return manifest, clean_counts_path
