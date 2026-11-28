"""Over-representation of Reactome and GO biological-process terms in top100_v1.

Background: genes expressed in the atlas, i.e. detected in >= BG_MIN_PCT % of cells of at least one of
the 57 cell types (data/atlas_expression_by_label.h5ad). Gene sets are restricted to the background
and kept if they then have MIN_SET..MAX_SET genes. One-sided hypergeometric test, BH FDR per library.

Gene-set libraries (plain GMT, from Enrichr's library download) in data/genesets/:
    Reactome_2022.gmt, GO_Biological_Process_2023.gmt
Note: most of top100_v1 was chosen for known drug mechanisms, so enrichment shows how the list covers
known IBD biology; it is not an independent discovery test.

Writes results/enrichment_v1.csv and results/figures/fig_d_enrichment_top15.png.
Usage: python src/ibd/enrichment_v1.py
"""

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import hypergeom  # noqa: E402
from statsmodels.stats.multitest import multipletests  # noqa: E402

from config import RESULTS, ROOT  # noqa: E402

GENESETS = ROOT / "data" / "genesets"
LIBRARIES = {"Reactome": "Reactome_2022.gmt", "GO_BP": "GO_Biological_Process_2023.gmt"}
BG_MIN_PCT = 1.0
MIN_SET, MAX_SET = 10, 500
N_FIG = 15


def read_gmt(path):
    sets = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        parts = line.split("\t")
        if len(parts) > 2:
            sets[parts[0]] = {g.split(",")[0] for g in parts[2:] if g}
    return sets


def background() -> set[str]:
    e = ad.read_h5ad(ROOT / "data" / "atlas_expression_by_label.h5ad")
    pct = e.layers["pct_expressing"].max(axis=0)
    return set(e.var_names[pct >= BG_MIN_PCT])


def main():
    bg = background()
    genes = pd.read_csv(RESULTS / "top100_v1.csv").gene.tolist()
    query = set(genes) & bg
    print(f"background: {len(bg)} genes; top100 genes in background: {len(query)}/{len(genes)}"
          f" (missing: {sorted(set(genes) - bg)})")
    rows = []
    for lib, fn in LIBRARIES.items():
        sets = read_gmt(GENESETS / fn)
        lib_rows = []
        for term, members in sets.items():
            m = members & bg
            if not (MIN_SET <= len(m) <= MAX_SET):
                continue
            hit = sorted(m & query)
            k, M, n, N = len(hit), len(bg), len(m), len(query)
            p = hypergeom.sf(k - 1, M, n, N) if k else 1.0
            lib_rows.append(dict(library=lib, term=term, set_size=n, overlap=k,
                                 fold_enrichment=(k / N) / (n / M), p=p, genes=";".join(hit)))
        t = pd.DataFrame(lib_rows)
        t["fdr"] = multipletests(t.p, method="fdr_bh")[1]
        print(f"{lib}: {len(t)} sets tested, {(t.fdr < 0.05).sum()} at FDR < 0.05")
        rows.append(t)
    res = pd.concat(rows).sort_values("p")
    res = res[res.overlap > 0]
    res.to_csv(RESULTS / "enrichment_v1.csv", index=False, float_format="%.4g")
    fig_top(res)
    pd.set_option("display.width", 220); pd.set_option("display.max_colwidth", 70)
    print(res.head(25)[["library", "term", "overlap", "set_size", "fold_enrichment", "fdr"]].to_string(index=False))


def short(term: str) -> str:
    t = term.split(" R-HSA-")[0].split(" (GO:")[0]  # IDs are in the CSV
    return t if len(t) <= 58 else t[:56] + "…"


def fig_top(res: pd.DataFrame):
    top = res.sort_values("fdr").head(N_FIG).iloc[::-1]
    INK, INK2, BLUE, AQUA = "#191919", "#666666", "#257de0", "#00b894"
    color = {"Reactome": BLUE, "GO_BP": AQUA}
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Segoe UI", "DejaVu Sans", "Arial"]})
    fig, ax = plt.subplots(figsize=(8.5, 5.2))
    y = np.arange(len(top))
    x = -np.log10(top.fdr.clip(lower=1e-300))
    ax.barh(y, x, color=[color[l] for l in top.library], height=0.66)
    for yi, xi, r in zip(y, x, top.itertuples()):
        ax.text(xi + x.max() * 0.01, yi, f"{r.overlap}/{r.set_size}", va="center", fontsize=7.5, color=INK)
    ax.set_yticks(y, [f"{short(t)}  [{'R' if l == 'Reactome' else 'GO'}]" for t, l in zip(top.term, top.library)],
                  fontsize=7.5, color=INK)
    ax.set_xlabel("-log10 FDR", color=INK2)
    ax.set_xlim(0, x.max() * 1.12)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.spines["left"].set_color("#c2c2c2"); ax.spines["bottom"].set_color("#c2c2c2")
    ax.tick_params(colors=INK2)
    ax.grid(axis="x", color="#e7e7e7", lw=0.6); ax.set_axisbelow(True)
    ax.set_title("Top 15 enriched terms in top100_v1 (background: genes expressed in the atlas)",
                 loc="left", fontsize=9.5, fontweight="bold", color=INK)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in color.values()]
    ax.legend(handles, ["Reactome [R]", "GO biological process [GO]"], loc="lower right", frameon=False, fontsize=7.5)
    fig.text(0.0, -0.02, "Bar label: top100 genes in term / term size in background. Most of the list was chosen "
             "for known drug mechanisms, so this measures coverage of IBD biology, not discovery.",
             fontsize=7, color=INK2)
    (RESULTS / "figures").mkdir(exist_ok=True)
    fig.savefig(RESULTS / "figures" / "fig_d_enrichment_top15.png", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
