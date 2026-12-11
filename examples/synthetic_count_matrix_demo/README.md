# Synthetic Count Matrix Demo

100% synthetic 6-sample RNA-seq cohort (`control_1..3`, `treated_1..3`) and 120-gene `counts.tsv` generated deterministically with `generate_synthetic_fixture(preset="clean", seed=42)`.

Run locally:

```powershell
$env:PYTHONPATH = "src"
python -m drylab_compiler audit-counts examples/synthetic_count_matrix_demo/manifest.json --matrix examples/synthetic_count_matrix_demo/counts.tsv --format md
```
