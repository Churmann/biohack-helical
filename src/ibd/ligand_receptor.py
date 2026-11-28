"""Ligand-receptor analysis with LIANA (consensus rank aggregate), per donor, inflamed CD vs Healthy.

For secreted targets the in-silico knockout cannot test (a ligand acts on other cells).

Cells: CD_inflamed and Healthy donors, both cohorts. Groups: Inflammatory myeloid (both monocyte labels +
CCL3/4+ CXCL9/10+ macrophages), Macrophages CD163-hi / CD163-lo / ITGA4+, Fibroblasts. At most CAP cells per
donor per group (seeded), a group counts in a donor only with >= MIN_CELLS cells. Counts are log-normalised.
Per donor: li.mt.rank_aggregate.by_sample (consensus resource; CellPhoneDB, Connectome, log2FC, NATMI,
SingleCellSignalR, aggregated into magnitude_rank / specificity_rank).
Senders: inflammatory myeloid and the macrophage subsets. Receivers: fibroblasts and the macrophage subsets.

Per interaction (source, target, ligand, receptor), using donors where both groups are present:
- presence: LIANA returns the pair (ligand and receptor detected in >= EXPR_PROP of cells); absent -> lr_means 0;
- inflamed vs healthy, per cohort: Mann-Whitney on lr_means, BH FDR over interactions (Discovery);
- inflamed-specific (replicated): Discovery FDR < 0.05 and higher in inflamed; Replication p < 0.05, same sign
  (BH over the Discovery hits), and present in >= MIN_PRESENT of inflamed donors.
Interactions whose sender is in fewer than MIN_DONORS healthy donors per cohort cannot be tested against Healthy;
they are reported as `inflamed_only_sender` with their inflamed-donor support only.

Writes results/ligand_receptor.csv (one row per interaction), results/ligand_receptor_per_donor.csv.gz and
results/figures/fig_f_ligand_receptor.png.
Usage: python src/ibd/ligand_receptor.py [--donors N] [--from-saved]   (N: quick test; --from-saved reuses the per-donor LIANA output)
"""

import argparse
import sys
import warnings

import anndata as ad
import h5py
import scipy.sparse as sp
import liana as li
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402
from scipy.stats import mannwhitneyu  # noqa: E402
from statsmodels.stats.multitest import multipletests  # noqa: E402

from config import ATLAS, COHORTS, INFLAMMATORY_MYELOID, RESULTS  # noqa: E402

GROUPS = {**{l: "Inflammatory myeloid" for l in INFLAMMATORY_MYELOID},
          "Macrophages CD163-hi": "Macrophages CD163-hi", "Macrophages CD163-lo": "Macrophages CD163-lo",
          "Macrophages ITGA4+": "Macrophages ITGA4+", "Fibroblasts": "Fibroblasts"}
MACS = ["Macrophages CD163-hi", "Macrophages CD163-lo", "Macrophages ITGA4+"]
SENDERS = ["Inflammatory myeloid"] + MACS
RECEIVERS = ["Fibroblasts"] + MACS
CAP, MIN_CELLS, EXPR_PROP, N_PERMS, SEED = 50, 10, 0.1, 100, 20261128
MIN_DONORS, MIN_PRESENT, ALPHA = 5, 0.5, 0.05
TARGETS = {"OSM-OSMR": ("OSM", "IL6ST_OSMR"), "IL1B-IL1R1": ("IL1B", "IL1R1_IL1RAP"),
           "TNF-TNFRSF1A": ("TNF", "TNFRSF1A"), "TNF-TNFRSF1B": ("TNF", "TNFRSF1B"),
           "IL23-IL23R": ("IL12B_IL23A", "IL12RB1_IL23R")}


def read_rows(pos: np.ndarray, n_genes: int, block: int = 20_000) -> sp.csr_matrix:
    """Read the given (sorted) rows of the CSR matrix X by streaming row blocks."""
    out = []
    with h5py.File(ATLAS, "r") as f:
        X = f["X"]
        indptr = X["indptr"][:]
        for start in range(0, len(indptr) - 1, block):
            stop = min(start + block, len(indptr) - 1)
            want = pos[(pos >= start) & (pos < stop)] - start
            if len(want) == 0:
                continue
            lo, hi = indptr[start], indptr[stop]
            m = sp.csr_matrix((X["data"][lo:hi], X["indices"][lo:hi], indptr[start:stop + 1] - lo),
                              shape=(stop - start, n_genes))
            out.append(m[want])
    return sp.vstack(out).tocsr()


def select_cells(obs: pd.DataFrame, max_donors: int | None) -> np.ndarray:
    """Row positions of the cells used: capped per donor x group; groups with >= MIN_CELLS; donors with >= 2 groups."""
    keep = obs.condition.isin(["CD_inflamed", "Healthy"]) & obs.label.isin(list(GROUPS))
    o = obs[keep].assign(group=obs.label[keep].astype(str).map(GROUPS))
    if max_donors:
        donors = (o.drop_duplicates("individual_id").groupby("condition", observed=True)
                  .individual_id.apply(lambda s: s.head(max_donors)).explode())
        o = o[o.individual_id.isin(donors)]
    rng = np.random.default_rng(SEED)
    idx = []
    n_groups = o.groupby(["individual_id", "group"], observed=True).size()
    n_groups = n_groups[n_groups >= MIN_CELLS].groupby(level=0).size()
    multi = set(n_groups.index[n_groups >= 2])  # LIANA needs >= 2 groups in a donor
    for (donor, _), g in o.groupby(["individual_id", "group"], observed=True):
        if len(g) >= MIN_CELLS and donor in multi:
            take = g.index if len(g) <= CAP else rng.choice(g.index, CAP, replace=False)
            idx.extend(take)
    return np.sort(obs.index.get_indexer(idx))


def load_cells(max_donors: int | None) -> ad.AnnData:
    backed = ad.read_h5ad(ATLAS, backed="r")
    obs = backed.obs
    pos = select_cells(obs, max_donors)
    var, sel_obs = backed.var.copy(), obs.iloc[pos].copy()
    backed.file.close()
    a = ad.AnnData(X=read_rows(pos, var.shape[0]), obs=sel_obs, var=var)
    a.obs["group"] = a.obs.label.astype(str).map(GROUPS)
    for c in ["individual_id", "condition", "cohort", "group"]:
        a.obs[c] = a.obs[c].astype(str)
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    return a


def per_donor(a: ad.AnnData) -> pd.DataFrame:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        li.mt.rank_aggregate.by_sample(a, sample_key="individual_id", groupby="group", resource_name="consensus",
                                       expr_prop=EXPR_PROP, min_cells=MIN_CELLS, n_perms=N_PERMS, seed=SEED,
                                       use_raw=False, verbose=False, inplace=True)
    r = a.uns["liana_res"]
    r = r[r.source.isin(SENDERS) & r.target.isin(RECEIVERS) & (r.source != r.target)].copy()
    return r.rename(columns={"individual_id": "donor"})


def compare(res: pd.DataFrame, cells: pd.DataFrame) -> pd.DataFrame:
    """cells: obs of the cells used (individual_id, condition, cohort, group)."""
    meta = cells.drop_duplicates("individual_id").set_index("individual_id")[["condition", "cohort"]]
    groups_in = cells.groupby("individual_id").group.apply(set)
    key = ["source", "target", "ligand_complex", "receptor_complex"]
    inter = res[key].drop_duplicates()
    wide = res.set_index(key + ["donor"])[["lr_means", "magnitude_rank"]]
    rows = []
    for t in inter.itertuples(index=False):
        donors = [d for d, gs in groups_in.items() if t.source in gs and t.target in gs]
        sub = wide.xs(tuple(t), level=key, drop_level=True).reindex(donors) if tuple(t) in wide.index.droplevel(
            "donor") else pd.DataFrame(index=donors, columns=["lr_means", "magnitude_rank"])
        sub = sub.join(meta)
        sub["present"] = sub.lr_means.notna()
        sub["lr_means"] = sub.lr_means.fillna(0.0)
        row = dict(zip(key, t))
        for coh in COHORTS:
            inf = sub[(sub.cohort == coh) & (sub.condition == "CD_inflamed")]
            hea = sub[(sub.cohort == coh) & (sub.condition == "Healthy")]
            row[f"n_inflamed_{coh}"], row[f"n_healthy_{coh}"] = len(inf), len(hea)
            row[f"present_inflamed_{coh}"] = inf.present.mean() if len(inf) else np.nan
            row[f"present_healthy_{coh}"] = hea.present.mean() if len(hea) else np.nan
            row[f"lr_inflamed_{coh}"] = inf.lr_means.median() if len(inf) else np.nan
            row[f"lr_healthy_{coh}"] = hea.lr_means.median() if len(hea) else np.nan
            ok = len(inf) >= MIN_DONORS and len(hea) >= MIN_DONORS and (inf.lr_means.sum() + hea.lr_means.sum()) > 0
            row[f"p_{coh}"] = mannwhitneyu(inf.lr_means, hea.lr_means).pvalue if ok else np.nan
            row[f"delta_{coh}"] = (inf.lr_means.mean() - hea.lr_means.mean()) if ok else np.nan
        infl = sub[sub.condition == "CD_inflamed"]
        row["n_inflamed_donors"] = len(infl)
        row["present_inflamed"] = infl.present.mean() if len(infl) else np.nan
        row["median_magnitude_rank_inflamed"] = infl.magnitude_rank.median()
        rows.append(row)
    out = pd.DataFrame(rows)
    d = out.p_Discovery.notna()
    out.loc[d, "fdr_Discovery"] = multipletests(out.loc[d, "p_Discovery"], method="fdr_bh")[1]
    hit = (out.fdr_Discovery < ALPHA) & (out.delta_Discovery > 0)
    rep = hit & out.p_Replication.notna()
    out.loc[rep, "fdr_Replication"] = multipletests(out.loc[rep, "p_Replication"], method="fdr_bh")[1]
    out["inflamed_specific"] = (hit & (out.fdr_Replication < ALPHA) & (out.delta_Replication > 0)
                                & (out.present_inflamed >= MIN_PRESENT))
    out["inflamed_only_sender"] = ((out[[f"n_healthy_{c}" for c in COHORTS]].min(axis=1) < MIN_DONORS)
                                   & (out.present_inflamed >= MIN_PRESENT))
    z = lambda p: -np.log10(p.clip(lower=1e-300))
    out["evidence"] = z(out.fdr_Discovery) + z(out.fdr_Replication)
    out["interaction"] = (out.ligand_complex + " → " + out.receptor_complex + "  (" + out.source + " → "
                          + out.target + ")")
    # Order: replicated inflamed-specific first, then by LIANA consensus strength in inflamed donors
    # (median magnitude_rank, lower = stronger), then by replication evidence.
    out = out.sort_values(["inflamed_specific", "median_magnitude_rank_inflamed", "evidence"],
                          ascending=[False, True, False])
    out.insert(0, "rank_inflamed_specific", np.nan)
    out.loc[out.inflamed_specific, "rank_inflamed_specific"] = np.arange(1, int(out.inflamed_specific.sum()) + 1)
    return out


def figure(out: pd.DataFrame, path):
    INK, INK2, BLUE, AQUA, ORANGE = "#191919", "#666666", "#257de0", "#00b894", "#f47230"
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Segoe UI", "DejaVu Sans", "Arial"]})
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(14, 7), gridspec_kw=dict(width_ratios=[1.15, 1], wspace=0.95))
    top = out[out.inflamed_specific].head(20).iloc[::-1]
    y = np.arange(len(top))
    for coh, col, off in (("Discovery", BLUE, -0.17), ("Replication", AQUA, 0.17)):
        a1.barh(y + off, top[f"lr_inflamed_{coh}"] - top[f"lr_healthy_{coh}"], height=0.32, color=col, label=coh)
    a1.set_yticks(y, [f"{i}  [{r:.2f}]" for i, r in zip(top.interaction, top.median_magnitude_rank_inflamed)],
                  fontsize=7, color=INK)
    a1.set_xlabel("median lr_means, inflamed minus healthy donors", color=INK2, fontsize=8)
    a1.set_title("A  Top 20 inflamed-specific interactions\n(replicated; ordered by consensus rank, shown in [ ])",
                 loc="left", fontsize=9, fontweight="bold", color=INK)
    a1.legend(frameon=False, fontsize=8, loc="lower right")

    targets = set(TARGETS.values())
    is_target = lambda d: d.apply(lambda r: (r.ligand_complex, r.receptor_complex) in targets, axis=1)
    infl = out[out.source == "Inflammatory myeloid"]
    io = infl[infl.inflamed_only_sender].sort_values("median_magnitude_rank_inflamed").head(15)
    named = infl[is_target(infl) & ~infl.index.isin(io.index)]
    io = pd.concat([io, named]).iloc[::-1]
    y2 = np.arange(len(io))
    a2.barh(y2, io.present_inflamed, color=np.where(is_target(io), ORANGE, BLUE), height=0.6)
    for yi, v, r in zip(y2, io.present_inflamed, io.median_magnitude_rank_inflamed):
        a2.text(v + 0.01, yi, f"{r:.2f}", va="center", fontsize=7, color=INK)
    a2.set_yticks(y2, io.ligand_complex + " → " + io.receptor_complex + "  (→ " + io.target + ")",
                  fontsize=7, color=INK)
    a2.set_xlim(0, 1.1)
    a2.set_xlabel("share of inflamed donors where LIANA detects the pair", color=INK2, fontsize=8)
    a2.set_title("B  Inflammatory myeloid senders: not testable vs healthy\n(sender in < 5 healthy donors per cohort;"
                 " label = consensus rank; orange = OSM, IL1B, TNF)", loc="left", fontsize=9, fontweight="bold",
                 color=INK)
    for ax in (a1, a2):
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.axvline(0, color="#c2c2c2", lw=0.8)
        ax.grid(axis="x", color="#e7e7e7", lw=0.6)
        ax.set_axisbelow(True)
        ax.tick_params(axis="x", colors=INK2, labelsize=7.5)
    fig.text(0, -0.01, "LIANA consensus (rank_aggregate) per donor; consensus rank = median magnitude_rank in inflamed "
             "donors (0 = strongest). Inflamed-specific: inflamed > healthy, Discovery FDR < 0.05, replicated in "
             "Replication, detected in >= 50% of inflamed donors.", fontsize=7, color=INK2)
    fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main(max_donors, from_saved: bool):
    sys.stdout.reconfigure(encoding="utf-8")
    sfx = "" if max_donors is None else "_test"
    if from_saved:  # reuse the per-donor LIANA results; group membership is rebuilt from cell metadata
        backed = ad.read_h5ad(ATLAS, backed="r")
        cells = backed.obs.iloc[select_cells(backed.obs, max_donors)].copy()
        backed.file.close()
        res = pd.read_csv(RESULTS / f"ligand_receptor_per_donor{sfx}.csv.gz")
    else:
        a = load_cells(max_donors)
        cells = a.obs
        res = per_donor(a)
        res.to_csv(RESULTS / f"ligand_receptor_per_donor{sfx}.csv.gz", index=False, float_format="%.5g")
    cells = cells.assign(group=cells.label.astype(str).map(GROUPS))
    for c in ["individual_id", "condition", "cohort", "group"]:
        cells[c] = cells[c].astype(str)
    print(f"cells {len(cells)}, donors {cells.individual_id.nunique()}:",
          cells.drop_duplicates("individual_id").groupby(["cohort", "condition"]).size().to_dict(), flush=True)
    out = compare(res, cells)
    out.to_csv(RESULTS / f"ligand_receptor{sfx}.csv", index=False, float_format="%.4g")
    if max_donors is None:
        figure(out, RESULTS / "figures" / "fig_f_ligand_receptor.png")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 90)
    print(f"interactions: {len(out)}; testable in Discovery: {out.p_Discovery.notna().sum()}; "
          f"inflamed-specific (replicated): {int(out.inflamed_specific.sum())}; "
          f"inflamed-only senders: {int(out.inflamed_only_sender.sum())}")
    cols = ["rank_inflamed_specific", "interaction", "lr_inflamed_Discovery", "lr_healthy_Discovery",
            "fdr_Discovery", "fdr_Replication", "present_inflamed", "median_magnitude_rank_inflamed"]
    print(out[out.inflamed_specific].head(20)[cols].round(4).to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--donors", type=int)
    p.add_argument("--from-saved", action="store_true", help="reuse results/ligand_receptor_per_donor.csv.gz")
    args = p.parse_args()
    main(args.donors, args.from_saved)
