# drylab-compiler

[![CI](https://github.com/DDDDlyt/drylab-compiler/actions/workflows/ci.yml/badge.svg)](https://github.com/DDDDlyt/drylab-compiler/actions/workflows/ci.yml)
![Python](https://img.shields.io/badge/python-3.10%20%7C%203.11%20%7C%203.12-blue)
![Dependencies](https://img.shields.io/badge/dependencies-zero%20(stdlib%20only)-brightgreen)
![Release](https://img.shields.io/badge/release-v0.8.0-orange)
[![Live Demo](https://img.shields.io/badge/demo-GitHub%20Pages-0f766e)](https://ddddlyt.github.io/drylab-compiler/)

Deterministic, zero-dependency Python 3 standard-library compiler for synthetic and public non-human GEO RNA-seq cohort prechecks, design-confounding audits, and evidence-contract triage bundles.

> **Safety & Privacy First**: Synthetic manifests require `"synthetic": true`. Public non-human GEO imports must use `"synthetic": false` with `"governance": "public_non_human_geo"`, a valid `GSE` accession, and an organism from the fixed non-human model-organism allowlist. A dedicated privacy linter blocks patient/PII fields and human/clinical markers, and all bundled examples are 100% synthetic.

## Pipeline Architecture

```mermaid
flowchart LR
  A["Inputs (Manifest / MultiQC / STAR / Public Non-Human GEO)"] --> B["schema & privacy_lint"]
  B --> C["precheck (QC, Balance, Batch x Condition)"]
  C --> D["triage (Fact / Inference / Risk / Recommendation)"]
  D --> E["compiler (JSON / MD / SHA-256 / Offline HTML+SVG)"]
```

Auxiliary matrix and differential-expression auditors (`audit-counts`, `audit-de`) share the same privacy gate and emit deterministic JSON, Markdown, or zero-JS inline SVG HTML reports.

## Quick Start

### Zero-Install (direct from source)

PowerShell:
```powershell
$env:PYTHONPATH = "src"
python -m drylab_compiler validate examples/synthetic_rnaseq_cohort/clean_pass.json
python -m drylab_compiler run examples/synthetic_rnaseq_cohort/clean_pass.json --out dist --no-kb --html --fixed-timestamp 2026-01-01T00:00:00Z
```

POSIX / Bash:
```bash
PYTHONPATH=src python3 -m drylab_compiler validate examples/synthetic_rnaseq_cohort/clean_pass.json
PYTHONPATH=src python3 -m drylab_compiler demo --out dist --no-kb --fixed-timestamp 2026-01-01T00:00:00Z
```

### Editable Install

```bash
pip install --no-build-isolation -e .
drylab-compiler --help
```

## CLI Subcommands

- `validate <manifest>`: Validate schema and privacy rules.
- `run <manifest> --out <dir> [--kb-url URL | --no-kb] [--fixed-timestamp ISO8601] [--html]`: Run the 4-stage pipeline and emit a reproducible bundle (`precheck.json`, `triage.json`, `report.md`, `bundle.json`, `checksums.sha256`, plus `report.html` when `--html` is set).
- `demo --out <dir> [--no-kb] [--fixed-timestamp ISO8601] [--html]`: Compile the built-in clean synthetic demo cohort.
- `import-csv --samplesheet <csv> --multiqc <csv|tsv> --cohort-id <id> --out <dir> [--compile-out <dir>] [--no-kb] [--fixed-timestamp ISO8601] [--html]`: Import synthetic nf-core samplesheet and MultiQC stats (supports FastQC/STAR/RSeQC column aliases).
- `import-geo --series-matrix <txt|txt.gz> --counts <tsv|csv|.gz> --out <dir> [--cohort-id <id>] [--condition-key <key>] [--qc-tsv <tsv|csv>] [--compile-out <dir>] [--kb-url URL | --no-kb] [--fixed-timestamp ISO8601] [--html]`: Import a public non-human GEO Series Matrix plus raw integer count matrix. Infers conditions from `treatment`/`condition`/`strain`/`genotype` or sample titles, normalizes batches, strips annotation columns, rejects non-integer counts (`NON_INTEGER_COUNTS`), and emits a validated `public_non_human_geo` manifest with `counts.clean.tsv`.
- `diff <bundle_a> <bundle_b> [--format json|md] [--out <file>]`: Compare statuses, reason codes, per-sample findings, and SHA-256 digests between two bundles.
- `audit-counts <manifest> --matrix <tsv|csv[.gz]> [--format json|md|html] [--out <file>]`: Audit a synthetic or public non-human GEO gene × sample count matrix for library size, zero inflation, top-10 gene dominance, and within-condition `log2(CPM+1)` Pearson correlation outliers (with optional offline SVG HTML report).
- `audit-de <manifest> --de-table <tsv|csv[.gz]> [--lfc 1.0] [--padj 0.05] [--format json|md|html] [--out <file>]`: Audit a synthetic or public non-human GEO DESeq2 or edgeR differential-expression table (`NA padj` rate, extreme LFC outliers, directional skew, 10-bin p-value histogram) and optionally render an offline zero-JS SVG Volcano Plot (`--format html`).
- `run-de <manifest> --matrix <tsv|csv[.gz]> --out <dir> [--control <cond>] [--treated <cond>] [--lfc 1.0] [--padj 0.05] [--min-basemean 5.0] [--html]`: Run a deterministic pure-stdlib differential-expression engine (DESeq2-style median-of-ratios size factors + empirical-Bayes variance-shrunk two-sample t-test + exact Student-t p-values + independent-filtered BH FDR), emitting `de_results.tsv`, `de_summary.json`, and optional offline `de_report.html` (Volcano + MA-plot + 10-bin p-value histogram).
- `import-star --samplesheet <csv> --metrics-dir <dir> --cohort-id <id> --out <dir> [--compile-out <dir>] [--no-kb] [--fixed-timestamp ISO8601] [--html]`: Import per-sample STAR `Log.final.out` and optional `.qc.json` metrics into a validated manifest.
- `generate-fixture --preset <clean|degraded|confounded|outlier> --seed <int> --out <dir> [--num-genes 120]`: Deterministically generate synthetic `manifest.json`, `counts.tsv`, and `de_results.tsv` fixtures.
- `batch --in-dir <dir> --out <dir> [--no-kb] [--fixed-timestamp ISO8601] [--html]`: Compile all `*.json` synthetic cohorts in a directory and emit `batch_summary.json`, `batch_summary.md`, and optional `batch_summary.html`.

### Exit Codes

- `0`: Valid / `PASS` / `WARN`
- `1`: QC `FAIL`
- `2`: Input validation, I/O, or privacy-lint rejection

## Guarantees

- **Zero runtime dependencies**: Pure Python 3.10+ standard library.
- **Deterministic outputs**: Given identical inputs, KB responses, and `--fixed-timestamp`, every generated byte (including `report.html` and `checksums.sha256`) is bit-for-bit reproducible.
- **Offline HTML/SVG report (`--html`)**: Single self-contained HTML5 report with inline SVG QC bars, batch × condition contingency table, and 4-column evidence table — zero scripts or external network calls.
- **Read-only HTTP KB interface**: `KBClient` defaults to `http://127.0.0.1:8781` (`GET /search`) and degrades gracefully when offline or `--no-kb` is passed.
- **v0.8.0 pure-stdlib DE engine & live showcase**: added `de_engine.py` + `run-de` CLI (median-of-ratios + empirical-Bayes moderated t-test + exact incomplete-beta Student-t p-values + independent-filtered BH FDR) and a 100% synthetic zero-JS GitHub Pages demo (`docs/`): https://ddddlyt.github.io/drylab-compiler/.
- **v0.7.0 diagnostic plots (pure stdlib, zero JS)**: `audit-counts` now computes deterministic 2D PCA (Jacobi eigendecomposition over top-500 variable `log2(CPM+1)` genes) and symmetric pairwise Pearson correlation matrices, rendering inline **PCA scatter** and **sample correlation heatmap** SVGs; `audit-de` now emits `ma_points` and an inline **MA-plot** SVG whenever `baseMean`/`logCPM` is present.
- **v0.6.0 QC & governance upgrades**: exact two-sided Fisher p-value & `small_expected_warning` metadata for 2×2 batch-confounding checks, human genome build (`hg19`/`hg38`/`GRCh37`/`GRCh38`) privacy screening propagated into matrix/DE audits, `between_condition_corr` / `MATRIX_POSSIBLE_SAMPLE_SWAP` detection, and DESeq2 `NA` `pvalue`/`log2FoldChange` + `DE_PVALUE_RIGHT_SKEW` diagnostics.

## Real Public GEO Validation Case (`GSE278402`, *Bombyx mori*)

Validated end-to-end against public NCBI GEO dataset **`GSE278402`** (*Bombyx mori* `BmE` cell line, `Relact` vs `EGFP`, 3 vs 3 biological replicates; `18,050` genes × `6` samples) using the `public_non_human_geo` governance track:

- **Pipeline exercised**: `import-geo` → `run --no-kb --html` → `audit-counts` → `audit-de`
- **What the audit caught**: Direct ingestion of the authors' published 527-row DE table emptied the `[0.1, 1.0]` p-value histogram bins because all 527 rows satisfy raw `pvalue < 0.05` (including 221 negative-LFC rows; max `pvalue = 0.0499972`) — a pre-filter artifact rather than a missing-downregulation error.
- **Genome-wide cross-check**: Full reanalysis over all `18,050` genes (`12,607` tested at `baseMean >= 5`; `5,443` independent-filtered `padj = NA`, `30.16%`) agreed closely on effect sizes across all 527 shared genes (`log2FoldChange` Pearson **`r = 0.9904`**) and confirmed **`0` significantly down-regulated genes** (`|LFC| >= 1, padj < 0.05`), separating true unidirectional activation from pre-filter histogram distortion.

## Verification

```bash
python -m unittest discover -s tests
python scripts/verify.py
```

See [SPEC.md](SPEC.md) for the stage-by-stage JSON contracts.
