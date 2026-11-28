"""Score the in-silico knockout screen in Geneformer, scGPT and a PCA baseline space.

For each cell type, H is the centroid of the Healthy reference cells. For each inflamed
control cell i and knockout g:
    shift_i = (d(control_i, H) - d(g_i, H)) / d(control_i, H),   d = cosine distance
Positive means the knockout moved the cell towards healthy. Cells are averaged within
donor first, then donor means are averaged; the 95% CI comes from resampling donors.

Null comparison, within cell type:
  - null_percentile / empirical_p: against all null knockouts of the type
  - null_percentile_binned / empirical_p_binned: only against nulls in the same
    detection-rate quintile bin (det_bin), so genes are compared with nulls expressed
    in a similar share of cells

Identity check: the share of knocked-out cells whose nearest unperturbed cell-type
centroid is still their own type, against the same share for the unedited control cells.

Convergent model hit: null_percentile_binned >= 90 AND mean_shift > 0, in both Geneformer and
scGPT (a gene that beats the nulls but still moves cells away from Healthy is not a hit).

Usage: python -m ibd.perturb_score <geneformer.npy> <scgpt.npy>
       python -m ibd.perturb_score --recount    # reapply the hit rule to the saved scores only
"""

import sys

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

from ibd.config import RESULTS, ROOT

H5AD_GF = ROOT / "data" / "perturb" / "perturb_ko_discovery_null100.h5ad"
H5AD_SCGPT = ROOT / "data" / "perturb" / "perturb_ko_discovery_null100_scgpt.h5ad"
N_BOOT = 2000
SEED = 20261128
HIT_PCT = 90


def convergent_hit(df: pd.DataFrame) -> pd.Series:
    return np.logical_and.reduce([(df[f"null_percentile_binned{sx}"] >= HIT_PCT) & (df[f"mean_shift{sx}"] > 0)
                                  for sx in ("", "_scgpt")])


def recount():
    for name in ("perturbation_scores.csv", "perturbation_null_scores.csv"):
        # Rewrite only the last column as text, so every other value keeps its saved formatting.
        path = RESULTS / name
        df = pd.read_csv(path)
        assert df.columns[-1] == "convergent_hit"
        old, hit = int(df.convergent_hit.sum()), convergent_hit(df)
        lines = path.read_text().splitlines()
        lines[1:] = [l.rsplit(",", 1)[0] + f",{bool(h)}" for l, h in zip(lines[1:], hit)]
        path.write_text("\n".join(lines) + "\n")
        print(f"{name}: convergent hits {old} -> {int(hit.sum())}")


def cos_dist(X, c):
    Xn = X / np.linalg.norm(X, axis=1, keepdims=True)
    return 1.0 - Xn @ (c / np.linalg.norm(c))


def pca_space(a: ad.AnnData, design: pd.DataFrame, n_pc=50, chunk=20000) -> np.ndarray:
    """log-normalised expression -> PCA, fit on unperturbed cells, applied to all in chunks."""
    X = sp.csr_matrix(a.X)
    lib = np.asarray(X.sum(1)).ravel()
    base = a.obs.perturbation.isin(["control", "reference"]).to_numpy()
    b = ad.AnnData(X=X[base], var=a.var[[]].copy())
    sc.pp.normalize_total(b, target_sum=1e4)
    sc.pp.log1p(b)
    hv = sc.pp.highly_variable_genes(b, n_top_genes=2000, inplace=False)["highly_variable"].to_numpy()
    # Knocked-out genes must be features, or their knockout cannot move the PCA embedding.
    hv |= np.asarray(a.var_names.isin(design.gene))
    cols = np.where(hv)[0]

    def logn(rows):
        S = X[rows][:, cols].toarray()
        return np.log1p(S / lib[rows, None] * 1e4).astype(np.float32)

    Zb = logn(np.where(base)[0])
    mu, sd = Zb.mean(0), Zb.std(0) + 1e-6
    _, _, Vt = np.linalg.svd((Zb - mu) / sd, full_matrices=False)
    W = Vt[:n_pc].T
    out = np.empty((a.n_obs, n_pc), dtype=np.float32)
    for s in range(0, a.n_obs, chunk):
        r = np.arange(s, min(s + chunk, a.n_obs))
        out[r] = ((logn(r) - mu) / sd) @ W
    return out


def score_space(E: np.ndarray, obs: pd.DataFrame, design: pd.DataFrame, rng) -> pd.DataFrame:
    base_cell = np.array([n.rsplit("__", 1)[0] for n in obs.index])
    pert = obs.perturbation.astype(str).to_numpy()
    lab = obs.label.astype(str).to_numpy()
    donor = obs.individual_id.astype(str).to_numpy()
    types = list(design.cell_type.unique())

    unpert = np.isin(pert, ["control", "reference"])
    C = np.stack([E[unpert & (lab == t)].mean(0) for t in types])
    Cn = C / np.linalg.norm(C, axis=1, keepdims=True)

    def own_type_frac(idx, t):
        En = E[idx] / np.linalg.norm(E[idx], axis=1, keepdims=True)
        return float((np.array(types)[np.argmax(En @ Cn.T, axis=1)] == t).mean())

    rows = []
    for t in types:
        H = E[(pert == "reference") & (lab == t)].mean(0)
        ci = np.where((pert == "control") & (lab == t))[0]
        d0 = pd.Series(cos_dist(E[ci], H), index=base_cell[ci])
        dn = pd.Series(donor[ci], index=base_cell[ci])
        ident_ctrl = own_type_frac(ci, t)
        for r in design[design.cell_type == t].itertuples():
            gi = np.where((pert == r.perturbation) & (lab == t))[0]
            keys = base_cell[gi]
            c0 = d0.loc[keys].to_numpy()
            per_cell = (c0 - cos_dist(E[gi], H)) / c0
            dm = pd.Series(per_cell, index=dn.loc[keys].to_numpy()).groupby(level=0).mean()
            boot = rng.choice(dm.to_numpy(), size=(N_BOOT, len(dm)), replace=True).mean(1)
            rows.append(dict(cell_type=t, perturbation=r.perturbation, mean_shift=dm.mean(),
                             ci_low=np.quantile(boot, 0.025), ci_high=np.quantile(boot, 0.975),
                             n_cells=len(gi), n_donors=len(dm),
                             identity_kept=own_type_frac(gi, t), identity_control=ident_ctrl))
    df = pd.DataFrame(rows).merge(design[["cell_type", "perturbation", "is_null", "det_bin"]],
                                  on=["cell_type", "perturbation"])

    def pct(x, null):
        return 100.0 * (null < x).mean(), (1 + (null >= x).sum()) / (1 + len(null))

    out = []
    for t, d in df.groupby("cell_type"):
        d = d.copy()
        null = d.loc[d.is_null, "mean_shift"].to_numpy()
        d["null_n"], d["null_median"] = len(null), np.median(null)
        d["margin_over_null"] = d.mean_shift - np.median(null)
        d["null_percentile"], d["empirical_p"] = zip(*[pct(x, null) for x in d.mean_shift])
        bnull = {b: g.loc[g.is_null, "mean_shift"].to_numpy() for b, g in d.groupby("det_bin")}
        res = [pct(x, bnull[b]) for x, b in zip(d.mean_shift, d.det_bin)]
        d["null_percentile_binned"], d["empirical_p_binned"] = zip(*res)
        d["null_n_binned"] = [len(bnull[b]) for b in d.det_bin]
        d["null_median_binned"] = [np.median(bnull[b]) for b in d.det_bin]
        out.append(d)
    return pd.concat(out, ignore_index=True).drop(columns=["is_null", "det_bin"])


def check_rows(E, a, label):
    """Cells whose knocked-out gene was already 0 get identical input, so their embedding
    must equal their control row; this confirms the matrix rows follow the file's order."""
    assert E.shape[0] == a.n_obs, f"{label}: embedding rows {E.shape[0]} != cells {a.n_obs}"
    pert = a.obs.perturbation.astype(str).to_numpy()
    base = np.array([n.rsplit("__", 1)[0] for n in a.obs_names])
    ctrl = {b: i for i, (b, p) in enumerate(zip(base, pert)) if p == "control"}
    X = sp.csr_matrix(a.X)
    worst = 0.0
    for p in pd.Series(pert[~np.isin(pert, ["control", "reference"])]).drop_duplicates().sample(8, random_state=0):
        gi = np.where(pert == p)[0][:200]
        ci = np.array([ctrl[b] for b in base[gi]])
        j = a.var_names.get_loc(p.removeprefix("null_"))
        unchanged = np.asarray(X[ci][:, j].toarray()).ravel() == 0
        if unchanged.any():
            worst = max(worst, float(np.abs(E[gi][unchanged] - E[ci][unchanged]).max()))
    print(f"{label}: max |embedding diff| on unchanged cells = {worst:.2e}")
    return worst


def main(gf_path: str, scgpt_path: str):
    rng = np.random.default_rng(SEED)
    design = pd.read_csv(RESULTS / "perturbation_design.csv")
    a = ad.read_h5ad(H5AD_GF)
    s = ad.read_h5ad(H5AD_SCGPT, backed="r")
    assert (a.obs_names == s.obs_names).all()
    E_gf, E_sc = np.load(gf_path), np.load(scgpt_path)
    check_rows(E_gf, a, "geneformer")
    check_rows(E_sc, s.to_memory(), "scgpt")

    spaces = {"": score_space(E_gf, a.obs, design, rng),
              "_scgpt": score_space(E_sc, a.obs, design, rng),
              "_pca": score_space(pca_space(a, design), a.obs, design, rng)}

    keep = ["mean_shift", "ci_low", "ci_high", "null_percentile", "empirical_p",
            "null_percentile_binned", "empirical_p_binned", "margin_over_null", "identity_kept",
            "identity_control"]
    m = spaces[""]
    for suf in ("_scgpt", "_pca"):
        m = m.merge(spaces[suf][["cell_type", "perturbation"] + keep], on=["cell_type", "perturbation"],
                    suffixes=("", suf))
    m = m.merge(design, on=["cell_type", "perturbation"])
    top = set(pd.read_csv(RESULTS / "top100_v1.csv").gene)
    m["source"] = np.where(m.is_null, "null", np.where(m.gene.isin(top), "top100_v1", "clinical_next50"))
    m["convergent_hit"] = convergent_hit(m)

    genes = m[~m.is_null].sort_values(["cell_type", "mean_shift"], ascending=[True, False])
    cols = (["gene", "cell_type", "source", "mean_shift", "ci_low", "ci_high", "n_donors", "n_cells",
             "null_percentile", "empirical_p", "null_percentile_binned", "empirical_p_binned",
             "det_bin", "null_n_binned", "null_median_binned", "margin_over_null", "null_median", "null_n",
             "identity_kept", "identity_control", "frac_detected", "frac_detected_scgpt_input"]
            + [f"{k}_scgpt" for k in keep] + [f"{k}_pca" for k in keep] + ["convergent_hit"])
    genes[cols].to_csv(RESULTS / "perturbation_scores.csv", index=False)
    m[m.is_null].to_csv(RESULTS / "perturbation_null_scores.csv", index=False)
    print(f"wrote {len(genes)} gene x cell-type rows ({int(genes.convergent_hit.sum())} convergent hits) "
          f"and {int(m.is_null.sum())} null rows")


if __name__ == "__main__":
    if sys.argv[1:] == ["--recount"]:
        recount()
    else:
        main(sys.argv[1], sys.argv[2])
