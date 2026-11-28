"""Fig e: in-silico knockout shift against detection-matched nulls, Geneformer vs scGPT, per cell type.

Each panel: x = detection-rate bin (quintile of the share of control cells expressing the gene),
y = donor-level mean shift towards the Healthy centroid. Grey = null knockouts (20 per bin);
black tick = the bin's 90th null percentile; blue = tested genes; orange ring + label = convergent
hits (>= 90th binned null percentile in both models, the screen's convergent_hit).
Reads results/perturbation_scores.csv and results/perturbation_null_scores.csv (read only).
Writes results/figures/fig_e_perturbation_vs_nulls.png.
Usage: python src/ibd/figure_perturbation.py
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.patheffects as pe  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from config import RESULTS  # noqa: E402

CELL_TYPES = ["Macrophages CD163-hi", "Macrophages CD163-lo", "Fibroblasts"]
MODELS = [("Geneformer", ""), ("scGPT", "_scgpt")]
BLUE, ORANGE, INK, INK2, NULL = "#257de0", "#f47230", "#191919", "#666666", "#b5b5b5"
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Segoe UI", "DejaVu Sans", "Arial"], "font.size": 8,
    "axes.edgecolor": "#c2c2c2", "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e7e7e7",
    "grid.linewidth": 0.6, "axes.axisbelow": True,
})


def main():
    s = pd.read_csv(RESULTS / "perturbation_scores.csv")
    n = pd.read_csv(RESULTS / "perturbation_null_scores.csv")
    n = n[n.is_null]
    rng = np.random.default_rng(3)
    fig, axes = plt.subplots(len(CELL_TYPES), 2, figsize=(9, 9.5), sharex=True)
    for i, ct in enumerate(CELL_TYPES):
        g, nu = s[s.cell_type == ct], n[n.cell_type == ct]
        for j, (mname, sx) in enumerate(MODELS):
            ax = axes[i, j]
            y = f"mean_shift{sx}"
            ax.scatter(nu.det_bin - 0.18 + rng.uniform(-0.08, 0.08, len(nu)), nu[y], s=9, color=NULL, lw=0,
                       label="null knockouts (20 per bin)")
            q = nu.groupby("det_bin")[y].quantile(0.9)
            for b, v in q.items():
                ax.plot([b - 0.38, b + 0.38], [v, v], color=INK, lw=1.2, solid_capstyle="round",
                        label="90th null percentile" if b == q.index[0] else None)
            hit = g.convergent_hit
            xg = g.det_bin + 0.18 + rng.uniform(-0.1, 0.1, len(g))
            ax.scatter(xg[~hit], g.loc[~hit, y], s=11, color=BLUE, lw=0.3, edgecolor="white", alpha=0.85,
                       label="tested genes")
            ax.scatter(xg[hit], g.loc[hit, y], s=30, color=ORANGE, lw=0.9, edgecolor=INK, zorder=4,
                       label="convergent hit (both models)")
            placed = []
            for xv, yv, name in sorted(zip(xg[hit], g.loc[hit, y], g.loc[hit, "gene"]), key=lambda t: -t[1]):
                ty = yv
                while any(abs(ty - p) < (ax.get_ylim()[1] - ax.get_ylim()[0]) * 0.05 and abs(xv - px) < 0.9
                          for px, p in placed):
                    ty -= (ax.get_ylim()[1] - ax.get_ylim()[0]) * 0.05
                placed.append((xv, ty))
                ax.annotate(name, (xv, yv), xytext=(xv + 0.25, ty), textcoords="data", fontsize=7.5, color=INK,
                            va="center", path_effects=[pe.withStroke(linewidth=2.2, foreground="white")],
                            arrowprops=dict(arrowstyle="-", color=INK2, lw=0.4, shrinkA=0, shrinkB=3))
            ax.axhline(0, color="#c2c2c2", lw=0.8)
            if i == 0:
                ax.set_title(mname, fontsize=10, fontweight="bold", color=INK)
            if j == 0:
                ax.set_ylabel(f"{ct}\nshift towards Healthy", fontsize=8)
            if i == len(CELL_TYPES) - 1:
                ax.set_xlabel("detection-rate bin (low → high)")
            ax.set_xticks(range(5))
            ax.set_xlim(-0.6, 4.9)
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=4, frameon=False, fontsize=8, bbox_to_anchor=(0.5, 1.0))
    n_tests, n_hits = len(s), int(s.convergent_hit.sum())
    exp = n_tests * (3 / 21) ** 2
    fig.text(0.01, -0.005,
             f"{n_hits} convergent gene x cell-type hits out of {n_tests} tests; about {exp:.0f} expected by chance "
             "(P(>= 90th of 20 nulls) = 3/21 per model, models independent).\nShift = donor-level change in cosine "
             "distance to the Healthy centroid after knockout, as a fraction of the control distance.",
             fontsize=7.5, color=INK2, va="top")
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    (RESULTS / "figures").mkdir(exist_ok=True)
    fig.savefig(RESULTS / "figures" / "fig_e_perturbation_vs_nulls.png", dpi=300, bbox_inches="tight",
                facecolor="white")
    print(f"hits {n_hits}/{n_tests}, expected by chance {exp:.1f}")


if __name__ == "__main__":
    main()
