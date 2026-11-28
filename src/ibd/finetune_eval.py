"""Evaluate the fine-tuned Geneformer CD_inflamed vs Healthy classifiers and rerun the knockout screen.

Inputs (from src/ibd/finetune_build.py and the Helical embedding runs):
  data/finetune/ft_eval_<slug>.h5ad   obs only (cells: train / test / control / knockouts)
  data/finetune/emb_ft_<slug>.npy     embeddings of that file from the type's fine-tuned model
  data/finetune/emb_zeroshot.npy      frozen gf-12L-38M-i4096 embeddings of ft_zeroshot_train_test.h5ad

Classification, per cell type, all on the same donor split (train = Discovery, test = Replication):
  - pca_lr:          log-normalised counts -> HVGs, scaling and 50 PCs fit on train cells -> logistic regression
  - geneformer_frozen + lr, geneformer_finetuned + lr: standardised embedding -> logistic regression
  The platform returns the fine-tuned model as an embedder, so P(inflamed) comes from a logistic head
  fit on the fine-tuned embeddings of the training cells. class_weight="balanced" everywhere.
  Metrics on test cells: accuracy, balanced accuracy, AUROC (95% CI by donor bootstrap), donor-level
  AUROC (mean P per donor), and AUROC without chip-b cells and within each sex (confounders).

Knockout screen (Replication CD_inflamed control cells): drop_i = P(inflamed | control_i) - P(inflamed | ko_i),
averaged within donor, then over donors; 95% CI by donor bootstrap. Compared with the detection-matched nulls
in the same bin. Hit: binned null percentile >= 90 and mean drop > 0. Done for the fine-tuned model and, with
knockouts rebuilt locally from the same counts, for PCA + LR.

Writes results/finetune_classification.csv, results/finetune_ko_scores.csv, results/finetune_ko_null_scores.csv.
Usage: python -m ibd.finetune_eval [fib] [cd163hi]
"""

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, balanced_accuracy_score, roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from ibd.config import ATLAS, RESULTS, ROOT
from ibd.finetune_build import TYPES
from ibd.perturb_build import knockout

DIR = ROOT / "data" / "finetune"
N_BOOT = 2000
SEED = 20261128
HIT_PCT = 90


def lr():
    return make_pipeline(StandardScaler(), LogisticRegression(max_iter=5000, class_weight="balanced", C=1.0))


class PcaLr:
    """Log-normalise -> HVG (train) -> scale -> 50 PCs -> LR. `extra` columns are always features,
    so knocking them out can move the PCA embedding."""

    def __init__(self, extra_cols):
        self.extra = np.asarray(extra_cols)

    def _logn(self, X):
        X = sp.csr_matrix(X, dtype=np.float32)
        lib = np.asarray(X.sum(1)).ravel()
        S = X[:, self.cols].toarray()
        return np.log1p(S / lib[:, None] * 1e4)

    def fit(self, X, y):
        X = sp.csr_matrix(X, dtype=np.float32)
        lib = np.asarray(X.sum(1)).ravel()
        Xn = X.multiply(1e4 / lib[:, None]).tocsr()
        Xn.data = np.log1p(Xn.data)
        mu = np.asarray(Xn.mean(0)).ravel()
        var = np.asarray(Xn.multiply(Xn).mean(0)).ravel() - mu ** 2
        disp = var / (mu + 1e-6)
        hv = np.argsort(-np.where(mu > 0.01, disp, -np.inf))[:2000]
        self.cols = np.union1d(hv, self.extra)
        self.model = make_pipeline(StandardScaler(), PCA(50, random_state=0),
                                   LogisticRegression(max_iter=5000, class_weight="balanced"))
        self.model.fit(self._logn(X), y)
        return self

    def predict_proba(self, X):
        return self.model.predict_proba(self._logn(X))


def donor_boot(values: pd.Series, rng) -> tuple[float, float, float, int]:
    dm = values.groupby(level=0).mean()
    boot = rng.choice(dm.to_numpy(), size=(N_BOOT, len(dm)), replace=True).mean(1)
    return dm.mean(), np.quantile(boot, 0.025), np.quantile(boot, 0.975), len(dm)


def auroc_ci(y, p, donors, rng):
    d = pd.DataFrame({"y": y, "p": p, "d": donors})
    groups = {k: g for k, g in d.groupby("d")}
    keys = np.array(list(groups))
    vals = []
    for _ in range(N_BOOT):
        b = pd.concat([groups[k] for k in rng.choice(keys, len(keys))])
        if b.y.nunique() == 2:
            vals.append(roc_auc_score(b.y, b.p))
    return np.quantile(vals, 0.025), np.quantile(vals, 0.975)


def metrics(name, t, obs_te, p, rng):
    y = (obs_te.ft_label == "CD_inflamed").to_numpy().astype(int)
    lo, hi = auroc_ci(y, p, obs_te.individual_id.to_numpy(), rng)
    dd = pd.DataFrame({"y": y, "p": p, "d": obs_te.individual_id.to_numpy()}).groupby("d").mean()
    row = dict(cell_type=t, model=name, n_test_cells=len(y), n_test_donors=obs_te.individual_id.nunique(),
               accuracy=accuracy_score(y, p >= 0.5), balanced_accuracy=balanced_accuracy_score(y, p >= 0.5),
               auroc=roc_auc_score(y, p), auroc_ci_low=lo, auroc_ci_high=hi,
               donor_auroc=roc_auc_score(dd.y, dd.p))
    chip = (obs_te.chip_version.astype(str) != "chip-b").to_numpy()
    row["auroc_no_chipb"] = roc_auc_score(y[chip], p[chip])
    for s in ("female", "male"):
        m = (obs_te.sex.astype(str) == s).to_numpy()
        row[f"auroc_{s}"] = roc_auc_score(y[m], p[m])
    return row


def ko_scores(t, prob_ctrl, prob_ko: dict, ctrl_obs, design, rng, suffix):
    donors = ctrl_obs.individual_id.astype(str).to_numpy()
    rows = []
    for r in design[design.cell_type == t].itertuples():
        drop = pd.Series(prob_ctrl - prob_ko[r.perturbation], index=donors)
        m, lo, hi, n = donor_boot(drop, rng)
        rows.append(dict(cell_type=t, perturbation=r.perturbation, gene=r.gene, is_null=r.is_null,
                         det_bin=r.det_bin, frac_detected=r.frac_detected, n_cells=len(drop), n_donors=n,
                         drop=m, ci_low=lo, ci_high=hi))
    d = pd.DataFrame(rows)
    bnull = {b: g.loc[g.is_null, "drop"].to_numpy() for b, g in d.groupby("det_bin")}
    d["null_percentile_binned"] = [100.0 * (bnull[b] < x).mean() for x, b in zip(d["drop"], d.det_bin)]
    d["empirical_p_binned"] = [(1 + (bnull[b] >= x).sum()) / (1 + len(bnull[b])) for x, b in zip(d["drop"], d.det_bin)]
    d["null_median_binned"] = [np.median(bnull[b]) for b in d.det_bin]
    d["margin_over_null"] = d["drop"] - d.null_median_binned
    d["hit"] = (d.null_percentile_binned >= HIT_PCT) & (d["drop"] > 0)
    keep = ["drop", "ci_low", "ci_high", "null_percentile_binned", "empirical_p_binned", "null_median_binned",
            "margin_over_null", "hit"]
    return d.rename(columns={k: f"{k}{suffix}" for k in keep})


def main(only: list[str] | None = None):
    rng = np.random.default_rng(SEED)
    design = pd.read_csv(RESULTS / "finetune_ko_design.csv")
    atlas = ad.read_h5ad(ATLAS, backed="r")
    sym2col = {s: i for i, s in enumerate(atlas.var_names)}
    zs_obs = ad.read_h5ad(DIR / "ft_zeroshot_train_test.h5ad", backed="r").obs
    E_zs = np.load(DIR / "emb_zeroshot.npy")
    assert E_zs.shape[0] == len(zs_obs), (E_zs.shape, len(zs_obs))

    cls_rows, ko_all = [], []
    for t, slug in TYPES.items():
        if only and slug not in only:
            continue
        obs = ad.read_h5ad(DIR / f"ft_eval_{slug}.h5ad", backed="r").obs.copy()
        E = np.load(DIR / f"emb_ft_{slug}.npy")
        assert E.shape[0] == len(obs), (slug, E.shape, len(obs))
        obs["base"] = [n.rsplit("__", 1)[0] for n in obs.index]
        pert = obs.perturbation.to_numpy()
        tr, te, ct = (np.where(pert == k)[0] for k in ("train", "test", "control"))

        # Row-order check: each control cell is an unedited copy of a test cell, so their embeddings must match.
        te_pos = dict(zip(obs.base.iloc[te], te))
        diff = np.abs(E[ct] - E[[te_pos[b] for b in obs.base.iloc[ct]]]).max()
        print(f"{t}: max |control - matching test cell| embedding diff = {diff:.2e}")
        assert diff < 1e-3, "embedding rows do not follow the file's cell order"

        y_tr = (obs.ft_label.iloc[tr] == "CD_inflamed").to_numpy().astype(int)
        obs_te = obs.iloc[te]

        # 1. Fine-tuned Geneformer + LR head.
        head = lr().fit(E[tr], y_tr)
        cls_rows.append(metrics("geneformer_finetuned_lr", t, obs_te, head.predict_proba(E[te])[:, 1], rng))

        # 2. Frozen Geneformer + LR, same cells.
        zpos = {n: i for i, n in enumerate(zs_obs.index)}
        ztr = [zpos[n] for n in obs.index[tr]]
        zte = [zpos[n] for n in obs.index[te]]
        zh = lr().fit(E_zs[ztr], y_tr)
        cls_rows.append(metrics("geneformer_frozen_lr", t, obs_te, zh.predict_proba(E_zs[zte])[:, 1], rng))

        # 3. PCA + LR baseline on counts from the atlas (identical to the uploaded counts).
        X_tr = atlas[obs.base.iloc[tr].to_numpy()].to_memory().X
        X_te = atlas[obs.base.iloc[te].to_numpy()].to_memory().X
        X_ct = sp.csr_matrix(atlas[obs.base.iloc[ct].to_numpy()].to_memory().X)
        d_t = design[design.cell_type == t]
        pca = PcaLr([sym2col[g] for g in d_t.gene]).fit(X_tr, y_tr)
        cls_rows.append(metrics("pca_lr", t, obs_te, pca.predict_proba(X_te)[:, 1], rng))

        # Knockouts: fine-tuned model (platform embeddings) and PCA + LR (local edits of the same counts).
        ctrl_obs = obs.iloc[ct]
        p_ctrl = head.predict_proba(E[ct])[:, 1]
        p_ko = {}
        for k in d_t.perturbation:
            ki = np.where(pert == k)[0]
            assert (obs.base.iloc[ki].to_numpy() == ctrl_obs.base.to_numpy()).all()
            p_ko[k] = head.predict_proba(E[ki])[:, 1]
        ft = ko_scores(t, p_ctrl, p_ko, ctrl_obs, design, rng, "")
        pc_ctrl = pca.predict_proba(X_ct)[:, 1]
        pc_ko = {r.perturbation: pca.predict_proba(knockout(X_ct, sym2col[r.gene]))[:, 1] for r in d_t.itertuples()}
        pc = ko_scores(t, pc_ctrl, pc_ko, ctrl_obs, design, rng, "_pca")
        m = ft.merge(pc[["perturbation"] + [c for c in pc.columns if c.endswith("_pca")]], on="perturbation")
        m["p_inflamed_control"] = p_ctrl.mean()
        m["p_inflamed_control_pca"] = pc_ctrl.mean()
        ko_all.append(m)

    cls = pd.DataFrame(cls_rows)
    cls.to_csv(RESULTS / "finetune_classification.csv", index=False, float_format="%.4f")
    ko = pd.concat(ko_all, ignore_index=True)

    # Convergence with the earlier Discovery screen (frozen Geneformer and scGPT, shift towards Healthy).
    old = pd.read_csv(RESULTS / "perturbation_scores.csv")[
        ["gene", "cell_type", "null_percentile_binned", "mean_shift", "null_percentile_binned_scgpt",
         "mean_shift_scgpt", "convergent_hit"]].rename(columns={
            "null_percentile_binned": "pct_gf_frozen_disc", "mean_shift": "shift_gf_frozen_disc",
            "null_percentile_binned_scgpt": "pct_scgpt_disc", "mean_shift_scgpt": "shift_scgpt_disc",
            "convergent_hit": "convergent_hit_earlier"})
    ko = ko.merge(old, on=["gene", "cell_type"], how="left")
    ko["earlier_models_pass"] = ((ko.pct_gf_frozen_disc >= HIT_PCT) & (ko.shift_gf_frozen_disc > 0)).astype(int) + \
                                ((ko.pct_scgpt_disc >= HIT_PCT) & (ko.shift_scgpt_disc > 0)).astype(int)
    ko["convergent_with_earlier"] = ko.hit & ko.convergent_hit_earlier.eq(True)
    ko = ko.sort_values(["cell_type", "is_null", "drop"], ascending=[True, True, False])
    ko[~ko.is_null].drop(columns="is_null").to_csv(RESULTS / "finetune_ko_scores.csv", index=False, float_format="%.6g")
    ko[ko.is_null].drop(columns="is_null").to_csv(RESULTS / "finetune_ko_null_scores.csv", index=False,
                                                  float_format="%.6g")

    pd.set_option("display.width", 250)
    print(cls.to_string(index=False, float_format="%.3f"))
    g = ko[~ko.is_null]
    for t, d in g.groupby("cell_type"):
        nn = ko[ko.is_null & (ko.cell_type == t)]
        print(f"\n{t}: P(inflamed) control {d.p_inflamed_control.iloc[0]:.3f}; fine-tuned hits {int(d.hit.sum())}/{len(d)} "
              f"(nulls passing: {int(nn.hit.sum())}/{len(nn)}); PCA hits {int(d.hit_pca.sum())}; "
              f"both fine-tuned and PCA {int((d.hit & d.hit_pca).sum())}; convergent with earlier screen "
              f"{int(d.convergent_with_earlier.sum())}")
        cols = ["gene", "drop", "ci_low", "ci_high", "null_percentile_binned", "hit", "drop_pca",
                "null_percentile_binned_pca", "hit_pca", "pct_gf_frozen_disc", "pct_scgpt_disc",
                "convergent_hit_earlier"]
        print(d[d.hit | d.convergent_hit_earlier.eq(True)][cols].to_string(index=False, float_format="%.4f"))


if __name__ == "__main__":
    import sys
    main(sys.argv[1:] or None)   # optional cell-type slugs, e.g. fib
