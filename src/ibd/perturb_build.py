"""Build the combined in-silico knockout file for Geneformer.

Cells: Discovery cohort, CD163-hi macrophages, CD163-lo macrophages and fibroblasts.
  - control:   CD_inflamed cells, up to 20 per donor per type, donors with >= MIN_CTRL cells
  - reference: Healthy cells of the same types, up to 20 per donor per type
  - <gene>:    a copy of that type's control cells with the gene set to 0 (knockout)
  - null_<g>:  same knockout of a random gene matched to the candidates on detection rate

Genes: results/top100_v1.csv plus the next 50 clinical targets by score. A gene is
perturbed in a cell type only if it is detected (count > 0) in >= 5% of that type's
control cells and is in the Geneformer vocabulary.

Writes data/perturb/perturb_ko_discovery.h5ad and results/perturbation_design.csv,
results/perturbation_genes_skipped.csv.
"""

import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from ibd.config import ATLAS, RESULTS, ROOT

TYPES = ["Macrophages CD163-hi", "Macrophages CD163-lo", "Fibroblasts"]
PER_DONOR = 20
MIN_CTRL = 5          # control donors need at least this many cells of the type
MIN_FRAC = 0.05
N_NULL = 30
SEED = 20261128
VOCAB = Path.home() / ".cache/helical/models/geneformer/v2/token_dictionary.json"
OUT = ROOT / "data" / "perturb" / "perturb_ko_discovery_null30.h5ad"


def gene_list() -> pd.DataFrame:
    top = pd.read_csv(RESULTS / "top100_v1.csv")
    clin = pd.read_csv(RESULTS / "clinical_targets_scored.csv").sort_values("score", ascending=False)
    nxt = clin[~clin.gene.isin(top.gene)].head(50)
    return pd.concat([
        pd.DataFrame({"gene": top.gene, "source": "top100_v1"}),
        pd.DataFrame({"gene": nxt.gene, "source": "clinical_next50"}),
    ], ignore_index=True)


def sample(obs: pd.DataFrame, rng, min_cells: int) -> pd.Index:
    keep = []
    for _, d in obs.groupby("individual_id", observed=True):
        if len(d) < min_cells:
            continue
        keep.extend(rng.choice(d.index.to_numpy(), size=min(len(d), PER_DONOR), replace=False))
    return pd.Index(keep)


def main():
    rng = np.random.default_rng(SEED)
    vocab = set(json.loads(VOCAB.read_text()))
    a = ad.read_h5ad(ATLAS, backed="r")
    obs = a.obs
    base = obs[(obs.cohort == "Discovery") & obs.label.isin(TYPES)]

    genes = gene_list()
    sym2col = {s: i for i, s in enumerate(a.var_names)}
    ens = a.var["gene_ids"].to_numpy()

    blocks, design, skipped = [], [], []
    for t in TYPES:
        ctrl_ids = sample(base[(base.label == t) & (base.condition == "CD_inflamed")], rng, MIN_CTRL)
        ref_ids = sample(base[(base.label == t) & (base.condition == "Healthy")], rng, 1)
        ctrl = a[ctrl_ids].to_memory()
        ref = a[ref_ids].to_memory()
        X = sp.csr_matrix(ctrl.X)
        det = np.asarray((X > 0).mean(axis=0)).ravel()

        kept = []
        for g, src in zip(genes.gene, genes.source):
            if g not in sym2col:
                skipped.append((t, g, src, np.nan, "not in atlas")); continue
            j = sym2col[g]
            if ens[j] not in vocab:
                skipped.append((t, g, src, det[j], "not in Geneformer vocabulary")); continue
            if det[j] < MIN_FRAC:
                skipped.append((t, g, src, det[j], f"detected in <{MIN_FRAC:.0%} of control cells")); continue
            kept.append((g, j, det[j]))

        # Expression-matched nulls: target detection at spread quantiles of the kept genes.
        cand_cols = {sym2col[g] for g in genes.gene if g in sym2col}
        pool = np.array([j for j in range(a.n_vars)
                         if j not in cand_cols and ens[j] in vocab and det[j] >= MIN_FRAC])
        nulls = []
        for q in np.linspace(0.1, 0.9, N_NULL):
            target = np.quantile([k[2] for k in kept], q)
            near = pool[np.argsort(np.abs(det[pool] - target))[:25]]
            near = [j for j in near if j not in {n[1] for n in nulls}]
            j = int(rng.choice(near))
            nulls.append((f"null_{a.var_names[j]}", j, det[j]))

        ctrl.obs["perturbation"] = "control"
        ref.obs["perturbation"] = "reference"
        ctrl.obs_names = [f"{c}__control" for c in ctrl.obs_names]
        ref.obs_names = [f"{c}__reference" for c in ref.obs_names]
        blocks += [ref, ctrl]
        for name, j, d in kept + nulls:
            Xk = X.copy()
            Xk.data[Xk.indices == j] = 0
            Xk.eliminate_zeros()
            b = ad.AnnData(X=Xk, obs=ctrl.obs.copy(), var=ctrl.var)
            b.obs["perturbation"] = name
            b.obs_names = [f"{c.rsplit('__', 1)[0]}__{name}" for c in ctrl.obs_names]
            blocks.append(b)
            design.append((t, name, a.var_names[j], ens[j], d, name.startswith("null_")))

        print(f"{t}: control {len(ctrl_ids)} cells / {ctrl.obs.individual_id.nunique()} donors, "
              f"reference {len(ref_ids)} / {ref.obs.individual_id.nunique()} donors, "
              f"{len(kept)} genes kept, {len(nulls)} nulls")

    out = ad.concat(blocks, merge="first")
    out.var = a.var.copy()
    out.obs["perturbation"] = out.obs["perturbation"].astype("category")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    out.write_h5ad(OUT, compression="gzip")
    print(f"wrote {OUT}: {out.n_obs} cells x {out.n_vars} genes, {OUT.stat().st_size/1e6:.0f} MB")

    pd.DataFrame(design, columns=["cell_type", "perturbation", "gene", "ensembl_id",
                                  "frac_detected", "is_null"]).to_csv(RESULTS / "perturbation_design.csv", index=False)
    pd.DataFrame(skipped, columns=["cell_type", "gene", "source", "frac_detected", "reason"]).to_csv(
        RESULTS / "perturbation_genes_skipped.csv", index=False)


if __name__ == "__main__":
    main()
