"""Shared synthetic fixtures and local source import setup."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))


def manifest(sizes=(4, 4)):
    """Return independent, balanced synthetic data with clean QC."""
    design, samples = [], []
    for group, size in enumerate(sizes):
        for index in range(size):
            sample_id = f"g{group}_s{index}"
            design.append(dict(sample_id=sample_id, condition=f"group{group}",
                               batch=f"batch{index % 2}", replicate=index + 1))
            samples.append(dict(sample_id=sample_id, rin=8, total_reads=25000000,
                                q30_pct=92, mapping_rate_pct=90, rrna_pct=5,
                                duplication_pct=20, strandedness="reverse"))
    return dict(cohort_id="synthetic_test", synthetic=True, organism="human",
                assay="RNA-seq", design=design, samples=samples)
