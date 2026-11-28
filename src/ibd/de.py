"""Pseudobulk differential expression with PyDESeq2.

1. Healthy vs CD, per DE group and cohort: ~ age + sex + chip_version + condition, three contrasts.
   Run twice: all donors ("main") and without chip-b donors ("no_chipb", chemistry sensitivity).
2. Within-donor, CD_inflamed only, per cohort: inflammatory myeloid vs resident macrophages,
   ~ individual_id + cell_group (paired by donor).

Writes results/de/<analysis>__<group>__<cohort>__<contrast>.csv.gz and results/de_runs.csv.
Usage: python src/ibd/de.py [--genes N] [--only GROUP]   (--genes N keeps the first N genes, for a quick test)
"""

import argparse
import re
import warnings

import anndata as ad
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

from config import (CONDITIONS, CONTRASTS, COHORTS, DE_GROUPS, INFLAMMATORY_MYELOID, MIN_CELLS,
                    MIN_DONORS, PSEUDOBULK, RESIDENT_MACROPHAGES, RESULTS)

N_CPUS = 8
OUT = RESULTS / "de"


def slug(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", s).strip("_")


def merge_labels(pb: ad.AnnData, labels: list[str], name: str) -> ad.AnnData:
    """Sum the given labels per donor; keep donors with >= MIN_CELLS cells in the merged group."""
    sub = pb[pb.obs.label.isin(labels)]
    donors = sub.obs.individual_id.to_numpy()
    uniq, inv = np.unique(donors, return_inverse=True)
    import scipy.sparse as sp
    agg = sp.csr_matrix((np.ones(len(inv)), (inv, np.arange(len(inv)))), shape=(len(uniq), len(inv)))
    X = (agg @ sub.X).toarray()
    obs = sub.obs.groupby("individual_id", observed=True).first().reindex(uniq)
    obs["n_cells"] = sub.obs.groupby("individual_id", observed=True).n_cells.sum().reindex(uniq).values
    obs["cell_group"] = name
    obs.index = [f"{d}|{name}" for d in uniq]
    obs["individual_id"] = uniq
    out = ad.AnnData(X=X, obs=obs.drop(columns=["label"]), var=pb.var)
    return out[out.obs.n_cells >= MIN_CELLS].copy()


def filter_genes(counts: np.ndarray, min_group: int) -> np.ndarray:
    """filterByExpr-style: CPM above 10 counts at the median library size in >= min_group samples."""
    lib = counts.sum(1)
    cpm = counts / lib[:, None] * 1e6
    cutoff = 10 / np.median(lib) * 1e6
    return ((cpm >= cutoff).sum(0) >= min_group) & (counts.sum(0) >= 15)


def run_deseq(a: ad.AnnData, design: str, contrasts: list[tuple[str, str, str, str]]) -> dict:
    """Fit once, return {contrast_name: results DataFrame}."""
    counts = pd.DataFrame(np.asarray(a.X).astype(int), index=a.obs_names, columns=a.var_names)
    meta = a.obs.copy()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        dds = DeseqDataSet(counts=counts, metadata=meta, design=design, quiet=True, n_cpus=N_CPUS)
        dds.deseq2()
        out = {}
        for name, factor, num, den in contrasts:
            st = DeseqStats(dds, contrast=[factor, num, den], quiet=True, n_cpus=N_CPUS)
            st.summary()
            res = st.results_df.copy()
            res.index.name = "gene"
            res.insert(0, "gene_id", a.var.loc[res.index, "gene_ids"].values)
            out[name] = res
    return out


def save(res: pd.DataFrame, analysis: str, group: str, cohort: str, contrast: str) -> str:
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / f"{analysis}__{slug(group)}__{cohort}__{contrast}.csv.gz"
    res.to_csv(path, float_format="%.6g")
    return path.name


def condition_de(pb: ad.AnnData, groups: dict, n_genes: int | None, runs: list):
    for group, labels in groups.items():
        g = merge_labels(pb, labels, group)
        for cohort in COHORTS:
            for analysis in ["main", "no_chipb"]:
                a = g[(g.obs.cohort == cohort) & (g.obs.chip_version != "NA")].copy()
                if analysis == "no_chipb":
                    a = a[a.obs.chip_version != "chip-b"].copy()
                n_per = a.obs.condition.value_counts().reindex(CONDITIONS).fillna(0).astype(int)
                todo = [(n, "condition", num, den) for n, num, den in CONTRASTS
                        if n_per[num] >= MIN_DONORS and n_per[den] >= MIN_DONORS]
                if not todo:
                    continue
                a.obs["age_c"] = (a.obs.age_binned_10.astype(float) - 50) / 10
                a.obs["condition"] = pd.Categorical(a.obs.condition, categories=CONDITIONS)
                terms = ["age_c"] + [c for c in ["sex", "chip_version"] if a.obs[c].nunique() > 1]
                design = "~ " + " + ".join(terms + ["condition"])
                keep = filter_genes(np.asarray(a.X), int(n_per[n_per >= MIN_DONORS].min()))
                if n_genes:
                    keep[n_genes:] = False
                a = a[:, keep].copy()
                print(f"[{analysis}] {group} | {cohort}: donors {n_per.to_dict()}, genes {a.n_vars}, {design}",
                      flush=True)
                for name, res in run_deseq(a, design, todo).items():
                    f = save(res, analysis, group, cohort, name)
                    runs.append(dict(analysis=analysis, group=group, cohort=cohort, contrast=name,
                                     design=design, n_genes=a.n_vars,
                                     **{f"n_{c}": int(n_per[c]) for c in CONDITIONS},
                                     n_padj_lt_0_05=int((res.padj < 0.05).sum()), file=f))


def paired_de(pb: ad.AnnData, n_genes: int | None, runs: list):
    infl = merge_labels(pb, INFLAMMATORY_MYELOID, "Inflammatory_myeloid")
    res_mac = merge_labels(pb, RESIDENT_MACROPHAGES, "Resident_macrophages")
    both = ad.concat([infl, res_mac], merge="same")
    both = both[both.obs.condition == "CD_inflamed"].copy()
    for cohort in COHORTS:
        a = both[both.obs.cohort == cohort].copy()
        paired = a.obs.groupby("individual_id").cell_group.nunique()
        donors = paired[paired == 2].index
        a = a[a.obs.individual_id.isin(donors)].copy()
        if len(donors) < MIN_DONORS:
            continue
        keep = filter_genes(np.asarray(a.X), len(donors))
        if n_genes:
            keep[n_genes:] = False
        a = a[:, keep].copy()
        a.obs["cell_group"] = pd.Categorical(a.obs.cell_group, ["Resident_macrophages", "Inflammatory_myeloid"])
        design = "~ individual_id + cell_group"
        name = "Inflammatory_myeloid_vs_Resident_macrophages"
        print(f"[paired] CD_inflamed | {cohort}: {len(donors)} donors, genes {a.n_vars}", flush=True)
        res = run_deseq(a, design, [(name, "cell_group", "Inflammatory_myeloid", "Resident_macrophages")])[name]
        f = save(res, "paired", "CD_inflamed_myeloid", cohort, name)
        runs.append(dict(analysis="paired", group="Inflammatory myeloid vs resident macrophages (CD_inflamed)",
                         cohort=cohort, contrast=name, design=design, n_genes=a.n_vars,
                         n_CD_inflamed=len(donors), n_padj_lt_0_05=int((res.padj < 0.05).sum()), file=f))


def main(n_genes: int | None, only: str | None):
    pb = ad.read_h5ad(PSEUDOBULK)
    runs = []
    groups = {k: v for k, v in DE_GROUPS.items() if only in (None, k)}
    condition_de(pb, groups, n_genes, runs)
    if only in (None, "paired"):
        paired_de(pb, n_genes, runs)
    summary = pd.DataFrame(runs)
    print(summary.drop(columns=["file", "design"]).to_string(index=False))
    if not n_genes and not only:
        summary.to_csv(RESULTS / "de_runs.csv", index=False)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--genes", type=int)
    p.add_argument("--only")
    args = p.parse_args()
    main(args.genes, args.only)
