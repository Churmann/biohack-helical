"""Positive-control check of the in-silico knockout screens (no new model runs).

Positives: tested genes whose best IBD drug is Approved, filed or Phase 3 (results/clinical_targets_scored.csv).
Question: do positives get higher knockout scores than (a) the other tested genes and (b) random-gene nulls?

Screens and models:
  Discovery screen (perturbation_scores.csv / perturbation_null_scores.csv; shift towards the Healthy centroid):
      geneformer, scgpt, pca_shift
  Replication screen (finetune_ko_scores.csv / finetune_ko_null_scores.csv; drop in P(inflamed)):
      geneformer_finetuned, pca_lr
Score: the detection-binned null percentile (each knockout against nulls of similar detection rate), so detection
rate alone cannot make a gene score high. The raw shift / drop is reported as a sensitivity metric.

Per model x cell type x comparison: AUROC = P(score_positive > score_comparator) (ties count 1/2), 95% CI from
2000 bootstrap resamples of genes (positives and comparators resampled separately, within strata), one-sided
Mann-Whitney p (positives greater). DE-stratified rows split genes by replicated DE in that cell type (main
analysis); the pooled stratified AUROC weights strata by n_pos x n_comp, with a one-sided p from 10,000
label permutations within strata. Rows with cell_type == "all" pool cell types as extra strata.

Writes results/model_positive_control.csv. Usage: python -m ibd.positive_control
"""

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

from ibd.config import RESULTS

POS_PHASES = {"Approved", "Pre-approval (filed)", "Phase 3"}
N_BOOT, N_PERM, SEED = 2000, 10000, 20261128
DE_GROUP = {"Fibroblasts": "Fibroblasts", "Macrophages CD163-hi": "Macrophages_CD163_hi",
            "Macrophages CD163-lo": "Macrophages_CD163_lo"}
MODELS = {  # model -> (screen, percentile column, raw column)
    "geneformer": ("discovery", "null_percentile_binned", "mean_shift"),
    "scgpt": ("discovery", "null_percentile_binned_scgpt", "mean_shift_scgpt"),
    "pca_shift": ("discovery", "null_percentile_binned_pca", "mean_shift_pca"),
    "geneformer_finetuned": ("replication", "null_percentile_binned", "drop"),
    "pca_lr": ("replication", "null_percentile_binned_pca", "drop_pca"),
}


def auroc(a, b):
    if len(a) == 0 or len(b) == 0:
        return np.nan
    a, b = np.asarray(a)[:, None], np.asarray(b)[None, :]
    return float(((a > b).sum() + 0.5 * (a == b).sum()) / (a.size * b.size))


def pooled(strata):
    """Weighted AUROC over strata [(pos, comp), ...], weights n_pos x n_comp."""
    w = [len(p) * len(c) for p, c in strata]
    if sum(w) == 0:
        return np.nan
    return float(sum(wi * auroc(p, c) for wi, (p, c) in zip(w, strata) if wi) / sum(w))


def test(strata, rng):
    """strata: list of (pos_scores, comp_scores). Returns AUROC, CI, p, counts."""
    strata = [(np.asarray(p, float), np.asarray(c, float)) for p, c in strata]
    n_pos, n_comp = sum(len(p) for p, _ in strata), sum(len(c) for _, c in strata)
    est = pooled(strata)
    if n_pos == 0 or n_comp == 0 or np.isnan(est):
        return dict(auroc=np.nan, ci_low=np.nan, ci_high=np.nan, p_one_sided=np.nan, n_pos=n_pos, n_comp=n_comp)
    boot = [pooled([(rng.choice(p, len(p)), rng.choice(c, len(c))) for p, c in strata]) for _ in range(N_BOOT)]
    if len(strata) == 1:
        p_val = mannwhitneyu(strata[0][0], strata[0][1], alternative="greater").pvalue
    else:  # permute labels within strata
        perm = []
        for _ in range(N_PERM):
            s2 = []
            for p, c in strata:
                x = rng.permutation(np.concatenate([p, c]))
                s2.append((x[:len(p)], x[len(p):]))
            perm.append(pooled(s2))
        p_val = (1 + np.sum(np.array(perm) >= est)) / (1 + N_PERM)
    return dict(auroc=est, ci_low=np.nanquantile(boot, 0.025), ci_high=np.nanquantile(boot, 0.975),
                p_one_sided=float(p_val), n_pos=n_pos, n_comp=n_comp)


def load():
    pos = set(pd.read_csv(RESULTS / "clinical_targets_scored.csv").query("highest_phase in @POS_PHASES").gene)
    rep = pd.read_csv(RESULTS / "replicated_hits.csv")
    rep = rep[(rep.analysis == "main") & ~rep.excluded]
    de = {(t, g) for t, grp in DE_GROUP.items() for g in rep.gene[rep.group == grp]}
    screens = {
        "discovery": (pd.read_csv(RESULTS / "perturbation_scores.csv"),
                      pd.read_csv(RESULTS / "perturbation_null_scores.csv")),
        "replication": (pd.read_csv(RESULTS / "finetune_ko_scores.csv"),
                        pd.read_csv(RESULTS / "finetune_ko_null_scores.csv")),
    }
    for genes, nulls in screens.values():
        genes["positive"] = genes.gene.isin(pos)
        genes["de"] = [(t, g) in de for t, g in zip(genes.cell_type, genes.gene)]
    return screens


def main():
    rng = np.random.default_rng(SEED)
    screens = load()
    rows = []
    for model, (screen, pct, raw) in MODELS.items():
        genes, nulls = screens[screen]
        cts = sorted(genes.cell_type.unique())
        for metric, col in (("binned_percentile", pct), ("raw_score", raw)):
            for ct in cts + ["all"]:
                use = cts if ct == "all" else [ct]
                G = {t: genes[genes.cell_type == t] for t in use}
                N = {t: nulls[nulls.cell_type == t][col].to_numpy() for t in use}
                comps = {
                    "vs_other_genes": [(G[t].loc[G[t].positive, col], G[t].loc[~G[t].positive, col]) for t in use],
                    "vs_nulls": [(G[t].loc[G[t].positive, col], N[t]) for t in use],
                    "vs_other_genes_DE_stratified": [(G[t].loc[G[t].positive & (G[t].de == d), col],
                                                      G[t].loc[~G[t].positive & (G[t].de == d), col])
                                                     for t in use for d in (True, False)],
                    "vs_other_genes_DE_only": [(G[t].loc[G[t].positive & G[t].de, col],
                                                G[t].loc[~G[t].positive & G[t].de, col]) for t in use],
                    "vs_other_genes_nonDE_only": [(G[t].loc[G[t].positive & ~G[t].de, col],
                                                   G[t].loc[~G[t].positive & ~G[t].de, col]) for t in use],
                    "nonDE_positives_vs_nulls": [(G[t].loc[G[t].positive & ~G[t].de, col], N[t]) for t in use],
                }
                for comp, strata in comps.items():
                    rows.append(dict(model=model, screen=screen, metric=metric, cell_type=ct, comparison=comp,
                                     **test(strata, rng)))
    out = pd.DataFrame(rows)
    out.to_csv(RESULTS / "model_positive_control.csv", index=False, float_format="%.4g")

    t = out[(out.metric == "binned_percentile") & (out.cell_type == "all")]
    pd.set_option("display.width", 220)
    print(t.pivot_table(index="model", columns="comparison", values=["auroc", "p_one_sided"]).round(3).to_string())


if __name__ == "__main__":
    main()
