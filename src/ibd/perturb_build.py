"""Build the combined in-silico knockout files for Geneformer and scGPT.

Cells: Discovery cohort, CD163-hi macrophages, CD163-lo macrophages and fibroblasts.
  - control:   CD_inflamed cells, up to 20 per donor per type, donors with >= MIN_CTRL cells
  - reference: Healthy cells of the same types, up to 20 per donor per type
  - <gene>:    a copy of that type's control cells with the gene set to 0 (knockout)
  - null_<g>:  same knockout of a random gene; N_NULL per type, N_NULL / N_BINS drawn from
               each detection-rate quintile bin of that type's candidate genes

Genes: results/top100_v1.csv plus the next 50 clinical targets by score. A gene is
perturbed in a cell type only if it is detected (count > 0) in >= 5% of that type's
control cells and is in both the Geneformer and scGPT vocabularies.

Two files with identical cells and edits:
  - perturb_ko_discovery_null100.h5ad          raw counts (Geneformer)
  - perturb_ko_discovery_null100_scgpt.h5ad    each unedited cell first cut to its top
    SCGPT_MAX scGPT-vocabulary genes by count, then edited. scGPT's embedding code randomly
    samples genes from cells with more than that, which would give a knockout copy a
    different gene set from its control. Cutting first makes the input deterministic.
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
N_NULL = 100
N_BINS = 5
SCGPT_MAX = 1199      # scGPT MAX_LENGTH 1200 minus the <cls> token
SEED = 20261128
CACHE = Path.home() / ".cache/helical/models"
GF_VOCAB = CACHE / "geneformer/v2/token_dictionary.json"
SCGPT_VOCAB = CACHE / "scgpt/scGPT_CP/vocab.json"
OUT_DIR = ROOT / "data" / "perturb"
OUT_GF = OUT_DIR / "perturb_ko_discovery_null100.h5ad"
OUT_SCGPT = OUT_DIR / "perturb_ko_discovery_null100_scgpt.h5ad"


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


def cut_top(X: sp.csr_matrix, allowed: np.ndarray, priority: np.ndarray, k: int) -> sp.csr_matrix:
    """Keep each row's top-k allowed genes by count (ties by fixed priority); zero the rest."""
    X = X.copy()
    X.data[~allowed[X.indices]] = 0
    X.eliminate_zeros()
    for r in range(X.shape[0]):
        s, e = X.indptr[r], X.indptr[r + 1]
        if e - s > k:
            order = np.lexsort((priority[X.indices[s:e]], -X.data[s:e]))
            X.data[s:e][order[k:]] = 0
    X.eliminate_zeros()
    return X


def knockout(X: sp.csr_matrix, j: int) -> sp.csr_matrix:
    Xk = X.copy()
    Xk.data[Xk.indices == j] = 0
    Xk.eliminate_zeros()
    return Xk


def main():
    rng_cells = np.random.default_rng(SEED)
    rng_null = np.random.default_rng(SEED + 1)
    gf_vocab = set(json.loads(GF_VOCAB.read_text()))
    sc_vocab = set(json.loads(SCGPT_VOCAB.read_text()))
    a = ad.read_h5ad(ATLAS, backed="r")
    obs = a.obs
    base = obs[(obs.cohort == "Discovery") & obs.label.isin(TYPES)]

    genes = gene_list()
    sym = a.var_names.to_numpy()
    sym2col = {s: i for i, s in enumerate(sym)}
    ens = a.var["gene_ids"].to_numpy()
    in_vocab = np.array([e in gf_vocab and s in sc_vocab for e, s in zip(ens, sym)])
    sc_allowed = np.array([s in sc_vocab for s in sym])
    priority = np.random.default_rng(SEED + 2).permutation(a.n_vars)

    blocks = {"gf": [], "scgpt": []}
    design, skipped = [], []
    for t in TYPES:
        ctrl_ids = sample(base[(base.label == t) & (base.condition == "CD_inflamed")], rng_cells, MIN_CTRL)
        ref_ids = sample(base[(base.label == t) & (base.condition == "Healthy")], rng_cells, 1)
        ctrl = a[ctrl_ids].to_memory()
        ref = a[ref_ids].to_memory()
        X = sp.csr_matrix(ctrl.X)
        Xs = cut_top(X, sc_allowed, priority, SCGPT_MAX)
        Rs = cut_top(sp.csr_matrix(ref.X), sc_allowed, priority, SCGPT_MAX)
        det = np.asarray((X > 0).mean(axis=0)).ravel()
        det_sc = np.asarray((Xs > 0).mean(axis=0)).ravel()

        kept = []
        for g, src in zip(genes.gene, genes.source):
            if g not in sym2col:
                skipped.append((t, g, src, np.nan, "not in atlas")); continue
            j = sym2col[g]
            if not in_vocab[j]:
                skipped.append((t, g, src, det[j], "not in Geneformer and scGPT vocabularies")); continue
            if det[j] < MIN_FRAC:
                skipped.append((t, g, src, det[j], f"detected in <{MIN_FRAC:.0%} of control cells")); continue
            kept.append((g, j))

        # Detection bins: quintiles of this type's kept candidate genes.
        kd = np.array([det[j] for _, j in kept])
        edges = np.quantile(kd, np.linspace(0, 1, N_BINS + 1))
        edges[0], edges[-1] = MIN_FRAC, max(edges[-1], kd.max()) + 1e-9
        bin_of = lambda x: int(np.clip(np.searchsorted(edges, x, side="right") - 1, 0, N_BINS - 1))

        cand_cols = {sym2col[g] for g in genes.gene if g in sym2col}
        pool = np.array([j for j in range(a.n_vars) if j not in cand_cols and in_vocab[j]])
        nulls = []
        for b in range(N_BINS):
            in_bin = pool[(det[pool] >= edges[b]) & (det[pool] < edges[b + 1])]
            pick = rng_null.choice(in_bin, size=N_NULL // N_BINS, replace=False)
            nulls += [(f"null_{sym[j]}", j) for j in pick]

        for key, Xc, Xr in (("gf", X, sp.csr_matrix(ref.X)), ("scgpt", Xs, Rs)):
            c = ad.AnnData(X=Xc, obs=ctrl.obs.copy(), var=ctrl.var)
            r = ad.AnnData(X=Xr, obs=ref.obs.copy(), var=ref.var)
            c.obs["perturbation"], r.obs["perturbation"] = "control", "reference"
            c.obs_names = [f"{x}__control" for x in ctrl.obs_names]
            r.obs_names = [f"{x}__reference" for x in ref.obs_names]
            blocks[key] += [r, c]
            for name, j in kept + nulls:
                b = ad.AnnData(X=knockout(Xc, j), obs=ctrl.obs.copy(), var=ctrl.var)
                b.obs["perturbation"] = name
                b.obs_names = [f"{x}__{name}" for x in ctrl.obs_names]
                blocks[key].append(b)

        for name, j in kept + nulls:
            design.append((t, name, sym[j], ens[j], det[j], det_sc[j], bin_of(det[j]),
                           name.startswith("null_")))
        print(f"{t}: control {len(ctrl_ids)} cells / {ctrl.obs.individual_id.nunique()} donors, "
              f"reference {len(ref_ids)} / {ref.obs.individual_id.nunique()} donors, "
              f"{len(kept)} genes kept, {len(nulls)} nulls, bin edges {np.round(edges, 3).tolist()}")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for key, path in (("gf", OUT_GF), ("scgpt", OUT_SCGPT)):
        out = ad.concat(blocks[key], merge="first")
        out.var = a.var.copy()
        out.obs["perturbation"] = out.obs["perturbation"].astype("category")
        out.write_h5ad(path, compression="gzip")
        print(f"wrote {path}: {out.n_obs} cells x {out.n_vars} genes, {path.stat().st_size} bytes")

    pd.DataFrame(design, columns=["cell_type", "perturbation", "gene", "ensembl_id", "frac_detected",
                                  "frac_detected_scgpt_input", "det_bin", "is_null"]).to_csv(
        RESULTS / "perturbation_design.csv", index=False)
    pd.DataFrame(skipped, columns=["cell_type", "gene", "source", "frac_detected", "reason"]).to_csv(
        RESULTS / "perturbation_genes_skipped.csv", index=False)


if __name__ == "__main__":
    main()
