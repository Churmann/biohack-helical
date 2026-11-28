"""Shared paths, cell groupings and thresholds for the IBDverse focus-cell analysis."""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ATLAS = ROOT / "data" / "IBDverse_TI_atlas_300k_cells.h5ad"
PSEUDOBULK = ROOT / "data" / "pseudobulk_focus_by_donor_label.h5ad"
RESULTS = ROOT / "results"

CONDITIONS = ["Healthy", "CD_uninflamed", "CD_inflamed"]
COHORTS = ["Discovery", "Replication"]

FOCUS_LABELS = [
    "Fibroblasts",
    "Macrophages CD163-lo",
    "Macrophages CD163-hi",
    "Macrophages ITGA4+",
    "Macrophages CCL3/4+ CXCL9/10+",
    "Monocytes S100A8/9+",
    "Monocytes SOD2+",
]

# Groups tested for Healthy vs CD differential expression (one label each).
DE_GROUPS = {
    "Fibroblasts": ["Fibroblasts"],
    "Macrophages CD163-lo": ["Macrophages CD163-lo"],
    "Macrophages CD163-hi": ["Macrophages CD163-hi"],
    "Macrophages ITGA4+": ["Macrophages ITGA4+"],
}

# Merged groups for the within-donor contrast and the abundance analysis.
INFLAMMATORY_MYELOID = ["Monocytes S100A8/9+", "Monocytes SOD2+", "Macrophages CCL3/4+ CXCL9/10+"]
RESIDENT_MACROPHAGES = ["Macrophages CD163-lo", "Macrophages CD163-hi"]
# Every macrophage and monocyte was kept in full by the subsampling, so this is a
# valid denominator for abundance; total cells per donor is not.
ALL_FOCUS_MYELOID = [l for l in FOCUS_LABELS if l != "Fibroblasts"]

# Healthy vs CD contrasts: (name, numerator, denominator).
CONTRASTS = [
    ("CD_inflamed_vs_Healthy", "CD_inflamed", "Healthy"),
    ("CD_uninflamed_vs_Healthy", "CD_uninflamed", "Healthy"),
    ("CD_inflamed_vs_CD_uninflamed", "CD_inflamed", "CD_uninflamed"),
]

MIN_CELLS = 20      # cells per donor per group for a pseudobulk sample
MIN_DONORS = 5      # donors per condition needed to fit a contrast
ALPHA = 0.05
