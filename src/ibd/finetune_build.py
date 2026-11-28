"""Build the files for the fine-tuned Geneformer CD_inflamed vs Healthy classifiers.

One classifier per cell type (CD163-hi macrophages, fibroblasts), trained on Discovery donors
and tested on Replication donors, so no donor is in both.

Per cell type:
  ft_train_<slug>.h5ad   fine-tuning input. Discovery, Healthy + CD_inflamed cells,
                         at most PER_DONOR_CLS cells per donor. Label column `ft_label`.
  ft_eval_<slug>.h5ad    one file embedded once with that type's fine-tuned model:
      perturbation == "train"    the fine-tuning cells (to fit the probability head)
      perturbation == "test"     Replication Healthy + CD_inflamed, same per-donor cap
      perturbation == "control"  Replication CD_inflamed, up to PER_DONOR_KO per donor
                                 (donors with >= MIN_CTRL cells); a subset of the test cells
      perturbation == <gene>     copy of the control cells with that gene set to 0
      perturbation == null_<g>   same knockout of a random detection-matched gene
Plus ft_zeroshot_train_test.h5ad: train + test cells of both types, for the frozen-base comparison.

Knockout genes and null genes are those of the earlier Discovery screen
(results/perturbation_design.csv), so the two screens test the same genes. Knockouts are
run on Replication cells because the Discovery inflamed cells are the classifier's training
data. Detection is recomputed on the new control cells; genes and nulls detected in fewer
than MIN_FRAC of them are dropped, and nulls are re-binned by quintiles of the kept genes'
detection.
"""

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from ibd.config import ATLAS, RESULTS, ROOT
from ibd.perturb_build import knockout

TYPES = {"Macrophages CD163-hi": "cd163hi", "Fibroblasts": "fib"}
CLASSES = ["Healthy", "CD_inflamed"]
PER_DONOR_CLS = 100
PER_DONOR_KO = 20
MIN_CTRL = 5
MIN_FRAC = 0.05
N_BINS = 5
SEED = 20261128
OUT_DIR = ROOT / "data" / "finetune"


def cap(obs: pd.DataFrame, n: int, rng, min_cells: int = 1) -> pd.Index:
    keep = []
    for _, d in obs.groupby("individual_id", observed=True):
        if len(d) >= min_cells:
            keep.extend(rng.choice(d.index.to_numpy(), size=min(len(d), n), replace=False))
    return pd.Index(sorted(keep))


def block(a: ad.AnnData, X, obs: pd.DataFrame, tag: str) -> ad.AnnData:
    b = ad.AnnData(X=sp.csr_matrix(X), obs=obs.copy(), var=a.var)
    b.obs["perturbation"] = tag
    b.obs_names = [f"{x}__{tag}" for x in obs.index]
    return b


def finish(blocks, var, path):
    out = ad.concat(blocks, merge="first")
    out.var = var.copy()
    out.var["ensembl_id"] = out.var["gene_ids"].astype(str)
    out.X = sp.csr_matrix(out.X).astype(np.float32)
    for c in ("perturbation", "ft_label"):
        out.obs[c] = out.obs[c].astype(str)
    out.write_h5ad(path, compression="gzip")
    print(f"wrote {path.name}: {out.n_obs} cells, {path.stat().st_size} bytes")
    return out.n_obs


def main():
    rng = np.random.default_rng(SEED)
    a = ad.read_h5ad(ATLAS, backed="r")
    obs = a.obs.copy()
    obs["ft_label"] = obs["condition"].astype(str)
    sym2col = {s: i for i, s in enumerate(a.var_names)}
    design_old = pd.read_csv(RESULTS / "perturbation_design.csv")
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    design, summary, zs = [], [], []
    for t, slug in TYPES.items():
        o = obs[(obs.label == t) & obs.condition.isin(CLASSES)]
        tr = cap(o[o.cohort == "Discovery"], PER_DONOR_CLS, rng)
        te = cap(o[o.cohort == "Replication"], PER_DONOR_CLS, rng)
        ko = cap(o.loc[te][o.loc[te].condition == "CD_inflamed"], PER_DONOR_KO, rng, MIN_CTRL)
        assert not set(obs.loc[tr, "individual_id"]) & set(obs.loc[te, "individual_id"])
        assert set(ko) <= set(te)

        A_tr, A_te, A_ko = (a[ids].to_memory() for ids in (tr, te, ko))
        Xc = sp.csr_matrix(A_ko.X)
        det = np.asarray((Xc > 0).mean(0)).ravel()

        old = design_old[design_old.cell_type == t]
        genes = [(r.perturbation, sym2col[r.gene]) for r in old.itertuples()
                 if not r.is_null and det[sym2col[r.gene]] >= MIN_FRAC]
        nulls = [(r.perturbation, sym2col[r.gene]) for r in old.itertuples()
                 if r.is_null and det[sym2col[r.gene]] >= MIN_FRAC]
        kd = np.array([det[j] for _, j in genes])
        edges = np.quantile(kd, np.linspace(0, 1, N_BINS + 1))
        edges[0], edges[-1] = MIN_FRAC, np.inf
        binof = lambda x: int(np.clip(np.searchsorted(edges, x, side="right") - 1, 0, N_BINS - 1))

        finish([block(a, A_tr.X, obs.loc[tr], "train")], a.var, OUT_DIR / f"ft_train_{slug}.h5ad")
        blocks = [block(a, A_tr.X, obs.loc[tr], "train"), block(a, A_te.X, obs.loc[te], "test"),
                  block(a, Xc, obs.loc[ko], "control")]
        blocks += [block(a, knockout(Xc, j), obs.loc[ko], name) for name, j in genes + nulls]
        n_eval = finish(blocks, a.var, OUT_DIR / f"ft_eval_{slug}.h5ad")
        zs += blocks[:2]

        for name, j in genes + nulls:
            design.append((t, name, a.var_names[j], det[j], binof(det[j]), name.startswith("null_")))
        n_gene_old = int((~old.is_null).sum())
        for part, A in (("train", A_tr), ("test", A_te), ("ko_control", A_ko)):
            for c, d in A.obs.groupby("condition", observed=True):
                summary.append((t, part, c, len(d), d.individual_id.nunique()))
        print(f"{t}: train {len(tr)}, test {len(te)}, ko control {len(ko)} "
              f"({A_ko.obs.individual_id.nunique()} donors); genes {len(genes)}/{n_gene_old}, "
              f"nulls {len(nulls)}/100, eval file {n_eval} cells")

    finish(zs, a.var, OUT_DIR / "ft_zeroshot_train_test.h5ad")
    pd.DataFrame(design, columns=["cell_type", "perturbation", "gene", "frac_detected", "det_bin",
                                  "is_null"]).to_csv(RESULTS / "finetune_ko_design.csv", index=False)
    pd.DataFrame(summary, columns=["cell_type", "part", "condition", "cells", "donors"]).to_csv(
        RESULTS / "finetune_design.csv", index=False)


if __name__ == "__main__":
    main()
