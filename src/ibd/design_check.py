"""Design check on the focus cells: donors per label x condition x cohort, and covariate confounding.

Reads only obs (backed mode). Writes results/design_*.csv.
Usage: python src/ibd/design_check.py
"""

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency, kruskal

from config import (ATLAS, CONDITIONS, COHORTS, FOCUS_LABELS, INFLAMMATORY_MYELOID, MIN_CELLS,
                    RESIDENT_MACROPHAGES, RESULTS)

COVARIATES = ["sex", "age_binned_10", "atlas", "bead_version", "chip_version",
              "bead_lot", "chip_lot", "enzyme_lot_BLP", "gem_lot"]


def donors_per_group(obs: pd.DataFrame, key: str, min_cells: int = MIN_CELLS) -> pd.DataFrame:
    """Donors with >= min_cells cells, per group x cohort x condition, plus total cells."""
    n = obs.groupby([key, "cohort", "condition", "individual_id"], observed=True).size()
    ok = (n[n >= min_cells].reset_index()
          .groupby([key, "cohort", "condition"], observed=True).individual_id.nunique())
    cols = pd.MultiIndex.from_product([COHORTS, CONDITIONS])
    t = ok.unstack(["cohort", "condition"]).reindex(columns=cols).fillna(0).astype(int)
    t.insert(0, "cells", obs.groupby(key, observed=True).size())
    return t


def covariate_confounding(donors: pd.DataFrame) -> pd.DataFrame:
    """Chi-square and Cramer's V of each covariate against condition, overall and per cohort."""
    rows = []
    for c in COVARIATES:
        for coh, d in [("all", donors)] + [(k, donors[donors.cohort == k]) for k in COHORTS]:
            ct = pd.crosstab(d[c].astype(str), d.condition)
            if ct.shape[0] < 2:
                continue
            chi2, p, _, _ = chi2_contingency(ct)
            v = np.sqrt(chi2 / (ct.values.sum() * (min(ct.shape) - 1)))
            one_cond = ct[(ct > 0).sum(axis=1) == 1]
            rows.append(dict(covariate=c, cohort=coh, levels=ct.shape[0], cramers_v=v, p=p,
                             levels_in_one_condition=len(one_cond),
                             donors_in_those_levels=int(one_cond.values.sum()),
                             donors_NA=int((d[c].astype(str) == "NA").sum())))
    return pd.DataFrame(rows)


def main():
    obs = ad.read_h5ad(ATLAS, backed="r").obs
    focus = obs[obs.label.isin(FOCUS_LABELS)].copy()
    focus["label"] = focus.label.astype(str)
    print(f"focus cells: {len(focus)}, donors: {focus.individual_id.nunique()}")

    merged = focus.label.map({**{l: "Inflammatory myeloid" for l in INFLAMMATORY_MYELOID},
                              **{l: "Resident macrophages" for l in RESIDENT_MACROPHAGES}})
    tables = [donors_per_group(focus, "label"),
              donors_per_group(focus.assign(group=merged).dropna(subset=["group"]), "group")]
    per_group = pd.concat(tables)
    per_group.columns = ["cells"] + [f"{a}_{b}" for a, b in per_group.columns[1:]]
    print(per_group.to_string())

    donors = obs.groupby("individual_id", observed=True).first()
    conf = covariate_confounding(donors)
    print(conf.round(3).to_string(index=False))
    print(donors.groupby("condition", observed=True).age_binned_10.describe())
    print("age Kruskal p:",
          kruskal(*[g.values for _, g in donors.groupby("condition", observed=True).age_binned_10]).pvalue)

    RESULTS.mkdir(exist_ok=True)
    per_group.to_csv(RESULTS / "design_donors_per_group.csv")
    conf.to_csv(RESULTS / "design_covariate_confounding.csv", index=False)


if __name__ == "__main__":
    main()
