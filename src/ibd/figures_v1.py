"""Figures for the first submission, written to results/figures/.

a  Volcano plots, CD_inflamed vs Healthy (Discovery statistics), CD163-hi macrophages and fibroblasts:
   replicated hits coloured by direction, top100_v1 genes among them labelled.
b  Composition of top100_v1 by evidence type, and genes per pathway.
c  PDE4B per donor in CD163-hi macrophages (log2 CPM of the pseudobulk), by condition and cohort.
Usage: python src/ibd/figures_v1.py
"""

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.patheffects as pe  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from config import CONDITIONS, COHORTS, MIN_CELLS, PSEUDOBULK, RESULTS  # noqa: E402

OUT = RESULTS / "figures"
# Reference palette (light mode). Slots 1-3 validate for all pairs; diverging pair blue <-> red.
BLUE, ORANGE, AQUA, RED = "#257de0", "#f47230", "#00b894", "#ec4647"
INK, INK2, GRID, AXIS, MUTED = "#191919", "#666666", "#e7e7e7", "#c2c2c2", "#c9c9c9"
COND_COLOR = {"Healthy": BLUE, "CD_uninflamed": ORANGE, "CD_inflamed": AQUA}
COND_LABEL = {"Healthy": "Healthy", "CD_uninflamed": "CD\nuninflamed", "CD_inflamed": "CD\ninflamed"}

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Segoe UI", "DejaVu Sans", "Arial"],
    "font.size": 9, "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "xtick.color": INK2,
    "ytick.color": INK2, "axes.titlecolor": INK, "axes.titlesize": 10, "axes.titleweight": "bold",
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "axes.axisbelow": True, "legend.frameon": False, "savefig.dpi": 300,
    "savefig.bbox": "tight", "figure.facecolor": "white",
})


def place_labels(ax, xs, ys, texts, fontsize=7):
    """Greedy label placement: try offsets around each point, keep the first that overlaps nothing."""
    fig = ax.figure
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    taken = []
    pts = ax.transData.transform(np.c_[xs, ys])
    offsets = [(d * np.cos(a), d * np.sin(a)) for d in (8, 14, 22, 32) for a in np.deg2rad(range(30, 390, 45))]
    for (px, py), (x, y), t in sorted(zip(pts, zip(xs, ys), texts), key=lambda z: -z[0][1]):
        for dx, dy in offsets:
            ha = "left" if dx >= 0 else "right"
            ann = ax.annotate(t, (x, y), xytext=(dx, dy), textcoords="offset points", ha=ha, va="center",
                              fontsize=fontsize, color=INK,
                              path_effects=[pe.withStroke(linewidth=2.2, foreground="white")],
                              arrowprops=dict(arrowstyle="-", color=INK2, lw=0.4, shrinkA=0, shrinkB=2))
            bb = ann.get_window_extent(r).expanded(1.05, 1.15)
            inside = ax.get_window_extent(r).contains(bb.x0, bb.y0) and ax.get_window_extent(r).contains(bb.x1, bb.y1)
            if inside and not any(bb.overlaps(o) for o in taken):
                taken.append(bb)
                break
            ann.remove()


def fig_volcano(top: pd.DataFrame, hits: pd.DataFrame):
    groups = [("Macrophages_CD163_hi", "Macrophages CD163-hi"), ("Fibroblasts", "Fibroblasts")]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.6))
    contrast = "CD_inflamed_vs_Healthy"
    for ax, (key, title) in zip(axes, groups):
        d = pd.read_csv(RESULTS / "de" / f"main__{key}__Discovery__{contrast}.csv.gz", index_col=0).dropna(subset=["padj"])
        d["y"] = -np.log10(d.padj.clip(lower=1e-300))
        h = hits[(hits.analysis == "main") & (hits.group == key) & (hits.contrast == contrast) & ~hits.excluded]
        rep = d.index.isin(h.gene)
        ax.scatter(d.loc[~rep, "log2FoldChange"], d.loc[~rep, "y"], s=4, color=MUTED, lw=0, rasterized=True,
                   label="not replicated")
        up = rep & (d.log2FoldChange > 0)
        dn = rep & (d.log2FoldChange < 0)
        ax.scatter(d.loc[up, "log2FoldChange"], d.loc[up, "y"], s=9, color=RED, lw=0.4, edgecolor="white",
                   label=f"replicated, up ({up.sum()})")
        ax.scatter(d.loc[dn, "log2FoldChange"], d.loc[dn, "y"], s=9, color=BLUE, lw=0.4, edgecolor="white",
                   label=f"replicated, down ({dn.sum()})")
        lab = [g for g in d.index[rep] if g in top.index]
        ax.scatter(d.loc[lab, "log2FoldChange"], d.loc[lab, "y"], s=22, facecolor="none", edgecolor=INK, lw=0.8,
                   label="in top100_v1")
        ax.axhline(-np.log10(0.05), color=AXIS, lw=0.8, ls="--")
        ax.axvline(0, color=AXIS, lw=0.8)
        ax.set_title(f"{title}: CD inflamed vs healthy", loc="left")
        ax.set_xlabel("log2 fold change (Discovery)")
        ax.set_ylabel("-log10 adjusted p (Discovery)")
        place_labels(ax, d.loc[lab, "log2FoldChange"].values, d.loc[lab, "y"].values, lab)
        ax.legend(loc="upper left", fontsize=7, handletextpad=0.3, borderaxespad=0.2)
    fig.text(0, -0.03, "Replicated: Discovery FDR < 0.05 and same direction with FDR < 0.05 in the Replication cohort. "
             "Dashed line: adjusted p = 0.05.", color=INK2, fontsize=7.5)
    fig.tight_layout()
    fig.savefig(OUT / "fig_a_volcano_cd163hi_fibroblasts.png")
    plt.close(fig)


def evidence_type(r) -> str:
    if r.kind == "genetic_risk":
        return "IBD genetic risk gene"
    if r.kind == "disease_DE":
        return "Replicated disease DE\n(not a drug target)"
    if r.tier == 0 or r.tier == 1:
        return "Approved: core IBD mechanism"
    if r.tier == 2:
        return "Approved: 5-ASA / immunosuppressant"
    has_de = isinstance(r.best_primary, str) or isinstance(r.paired_hit, str)
    return "Clinical (Phase 1-3) with\nreplicated DE" if has_de else "Clinical (Phase 1-3),\nno replicated DE"


def fig_composition(top: pd.DataFrame, cov: pd.DataFrame):
    order = ["Approved: core IBD mechanism", "Approved: 5-ASA / immunosuppressant", "Clinical (Phase 1-3) with\nreplicated DE",
             "Clinical (Phase 1-3),\nno replicated DE", "Replicated disease DE\n(not a drug target)", "IBD genetic risk gene"]
    counts = top.apply(evidence_type, axis=1).value_counts().reindex(order).fillna(0).astype(int)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 3.8), gridspec_kw=dict(width_ratios=[1, 1], wspace=0.6))
    y = np.arange(len(order))[::-1]
    a1.barh(y, counts.values, color=BLUE, height=0.62)
    for yi, v in zip(y, counts.values):
        a1.text(v + 0.8, yi, str(v), va="center", fontsize=8, color=INK)
    a1.set_yticks(y, order, fontsize=8)
    a1.set_xlabel("genes in top100_v1")
    a1.set_title("Evidence type", loc="left")
    a1.grid(axis="y", visible=False)
    a1.set_xlim(0, counts.max() * 1.18)

    c = cov.set_index("pathway").n_in_top100
    y2 = np.arange(len(c))[::-1]
    a2.barh(y2, c.values, color=BLUE, height=0.62)
    for yi, v, g in zip(y2, c.values, cov.genes_in_top100):
        a2.text(v + 0.15, yi, str(v), va="center", fontsize=8, color=INK)
    a2.set_yticks(y2, c.index, fontsize=8)
    a2.set_xlabel("genes in top100_v1")
    a2.set_title("Pathway coverage", loc="left")
    a2.grid(axis="y", visible=False)
    a2.set_xlim(0, c.max() * 1.15)
    fig.savefig(OUT / "fig_b_composition_pathways.png")
    plt.close(fig)


def fig_pde4b():
    pb = ad.read_h5ad(PSEUDOBULK)
    lib = np.asarray(pb.X.sum(1)).ravel()
    obs = pb.obs.assign(log2cpm=np.log2(np.asarray(pb[:, "PDE4B"].X.todense()).ravel() / lib * 1e6 + 1))
    # Same donors as the DE: >= MIN_CELLS cells and a recorded chip version.
    obs = obs[(obs.label == "Macrophages CD163-hi") & (obs.n_cells >= MIN_CELLS) & (obs.chip_version != "NA")]
    rng = np.random.default_rng(1)
    fig, axes = plt.subplots(1, 2, figsize=(7.5, 3.8), sharey=True)
    for ax, coh in zip(axes, COHORTS):
        d = obs[obs.cohort == coh]
        for i, c in enumerate(CONDITIONS):
            v = d.loc[d.condition == c, "log2cpm"].values
            ax.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=14, color=COND_COLOR[c], lw=0.5, edgecolor="white",
                       zorder=3)
            ax.plot([i - 0.28, i + 0.28], [np.median(v)] * 2, color=INK, lw=2, solid_capstyle="round", zorder=4)
        res = pd.read_csv(RESULTS / "de" / f"main__Macrophages_CD163_hi__{coh}__CD_inflamed_vs_Healthy.csv.gz",
                          index_col=0).loc["PDE4B"]
        ax.set_title(f"{coh}", loc="left")
        ax.text(0.02, 0.97, f"inflamed vs healthy: log2FC {res.log2FoldChange:.2f}, adj. p {res.padj:.1g}",
                transform=ax.transAxes, va="top", fontsize=7.5, color=INK2)
        ax.set_xticks(range(3), [COND_LABEL[c] + f"\nn={(d.condition == c).sum()}" for c in CONDITIONS])
        ax.grid(axis="x", visible=False)
        ax.set_xlim(-0.6, 2.6)
    axes[0].set_ylabel("PDE4B, log2 CPM (per donor)")
    fig.suptitle("PDE4B in CD163-hi macrophages, one point per donor (≥20 cells); bar = median",
                 x=0.01, ha="left", fontsize=9, color=INK)
    fig.tight_layout()
    fig.savefig(OUT / "fig_c_pde4b_by_donor.png")
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    top = pd.read_csv(RESULTS / "top100_v1_details.csv", index_col=0)
    scored = pd.read_csv(RESULTS / "clinical_targets_scored.csv", index_col=0)
    top["tier"] = [next((i for i, grp in enumerate(__import__("submission_v1").APPROVED_ORDER) if g in grp), 9)
                   for g in top.index]
    hits = pd.read_csv(RESULTS / "replicated_hits.csv")
    cov = pd.read_csv(RESULTS / "pathway_coverage_v1.csv")
    fig_volcano(top, hits)
    fig_composition(top, cov)
    fig_pde4b()
    print("wrote", sorted(p.name for p in OUT.iterdir()))


if __name__ == "__main__":
    main()
