"""Score the in-silico knockout screen.

For each cell type, H is the centroid of the Healthy reference cells. For each inflamed
control cell i and knockout g:
    shift_i = (d(control_i, H) - d(g_i, H)) / d(control_i, H),   d = cosine distance
Positive means the knockout moved the cell towards healthy. Cells are averaged within
donor first, then donor means are averaged; the 95% CI comes from resampling donors.

Each gene's donor-level mean shift is placed in the distribution of the 30
detection-matched null knockouts of the same cell type (percentile and empirical p).

Identity check: the share of knocked-out cells whose nearest unperturbed cell-type
centroid is still their own type, against the same share for the unedited control cells.

Run for each embedding space: Geneformer (from the platform) and a PCA baseline fit here
on the unperturbed reference + control cells.

Usage: python -m ibd.perturb_score <geneformer_embeddings.npy>
"""

import sys

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

from ibd.config import RESULTS, ROOT

H5AD = ROOT / "data" / "perturb" / "perturb_ko_discovery_null30.h5ad"
N_BOOT = 2000
SEED = 20261128


def cos_dist(X, c):
    Xn = X / np.linalg.norm(X, axis=1, keepdims=True)
    return 1.0 - Xn @ (c / np.linalg.norm(c))


def pca_space(a: ad.AnnData, design: pd.DataFrame) -> np.ndarray:
    """log-normalised expression -> PCA(50), fit on unperturbed cells, applied to all."""
    b = a.copy()
    sc.pp.normalize_total(b, target_sum=1e4)
    sc.pp.log1p(b)
    base = b.obs.perturbation.isin(["control", "reference"]).to_numpy()
    hv = sc.pp.highly_variable_genes(b[base].copy(), n_top_genes=2000, inplace=False)["highly_variable"].to_numpy()
    # Knocked-out genes must be features, or their knockout cannot move the PCA embedding.
    hv |= np.asarray(b.var_names.isin(design.gene))
    X = b[:, hv].X
    X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
    mu, sd = X[base].mean(0), X[base].std(0) + 1e-6
    Z = (X - mu) / sd
    _, _, Vt = np.linalg.svd(Z[base], full_matrices=False)
    return Z @ Vt[:50].T


def score_space(E: np.ndarray, obs: pd.DataFrame, design: pd.DataFrame, rng) -> pd.DataFrame:
    obs = obs.copy()
    obs["base_cell"] = [n.rsplit("__", 1)[0] for n in obs.index]
    pert = obs.perturbation.astype(str).to_numpy()
    lab = obs.label.astype(str).to_numpy()
    types = design.cell_type.unique()

    unpert = np.isin(pert, ["control", "reference"])
    type_cent = {t: E[unpert & (lab == t)].mean(0) for t in types}
    C = np.stack([type_cent[t] for t in types])
    Cn = C / np.linalg.norm(C, axis=1, keepdims=True)

    def own_type_frac(idx, t):
        En = E[idx] / np.linalg.norm(E[idx], axis=1, keepdims=True)
        return float((np.array(types)[np.argmax(En @ Cn.T, axis=1)] == t).mean())

    rows = []
    for t in types:
        H = E[(pert == "reference") & (lab == t)].mean(0)
        ci = np.where((pert == "control") & (lab == t))[0]
        ctrl = pd.DataFrame({"base_cell": obs.base_cell.to_numpy()[ci],
                             "donor": obs.individual_id.astype(str).to_numpy()[ci],
                             "d0": cos_dist(E[ci], H)}).set_index("base_cell")
        ident_ctrl = own_type_frac(ci, t)
        for _, r in design[design.cell_type == t].iterrows():
            gi = np.where((pert == r.perturbation) & (lab == t))[0]
            d = pd.Series(cos_dist(E[gi], H), index=obs.base_cell.to_numpy()[gi])
            c = ctrl.loc[d.index]
            per_cell = (c.d0.to_numpy() - d.to_numpy()) / c.d0.to_numpy()
            dm = pd.Series(per_cell, index=c.donor.to_numpy()).groupby(level=0).mean()
            boot = rng.choice(dm.to_numpy(), size=(N_BOOT, len(dm)), replace=True).mean(1)
            rows.append(dict(cell_type=t, perturbation=r.perturbation, gene=r.gene,
                             is_null=r.is_null, frac_detected=r.frac_detected,
                             n_cells=len(gi), n_donors=len(dm),
                             mean_shift=dm.mean(), ci_low=np.quantile(boot, 0.025),
                             ci_high=np.quantile(boot, 0.975),
                             identity_kept=own_type_frac(gi, t), identity_control=ident_ctrl))
    df = pd.DataFrame(rows)

    out = []
    for t, d in df.groupby("cell_type"):
        null = d.loc[d.is_null, "mean_shift"].to_numpy()
        d = d.copy()
        d["null_n"] = len(null)
        d["null_median"] = np.median(null)
        d["margin_over_null"] = d.mean_shift - np.median(null)
        d["null_percentile"] = [100.0 * (null < x).mean() for x in d.mean_shift]
        d["empirical_p"] = [(1 + (null >= x).sum()) / (1 + len(null)) for x in d.mean_shift]
        out.append(d)
    return pd.concat(out, ignore_index=True)


def main(emb_path: str):
    rng = np.random.default_rng(SEED)
    design = pd.read_csv(RESULTS / "perturbation_design.csv")
    a = ad.read_h5ad(H5AD)
    E = np.load(emb_path)
    assert E.shape[0] == a.n_obs, f"embedding rows {E.shape[0]} != cells {a.n_obs}"

    gf = score_space(E, a.obs, design, rng)
    pca = score_space(pca_space(a, design), a.obs, design, rng)

    keep = ["mean_shift", "ci_low", "ci_high", "null_percentile", "empirical_p",
            "margin_over_null", "identity_kept"]
    m = gf.merge(pca[["cell_type", "perturbation"] + keep], on=["cell_type", "perturbation"],
                 suffixes=("", "_pca"))
    top = set(pd.read_csv(RESULTS / "top100_v1.csv").gene)
    m["source"] = np.where(m.is_null, "null",
                           np.where(m.gene.isin(top), "top100_v1", "clinical_next50"))

    genes = m[~m.is_null].drop(columns=["is_null", "perturbation"]).sort_values(
        ["cell_type", "mean_shift"], ascending=[True, False])
    cols = ["gene", "cell_type", "source", "mean_shift", "ci_low", "ci_high", "n_donors", "n_cells",
            "null_percentile", "empirical_p", "margin_over_null", "null_median", "null_n",
            "identity_kept", "identity_control", "frac_detected"] + [f"{k}_pca" for k in keep]
    genes[cols].to_csv(RESULTS / "perturbation_scores.csv", index=False)
    m[m.is_null].to_csv(RESULTS / "perturbation_null_scores.csv", index=False)
    print(f"wrote {len(genes)} gene x cell-type rows and {int(m.is_null.sum())} null rows")


if __name__ == "__main__":
    main(sys.argv[1])
