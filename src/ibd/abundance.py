"""Donor-level abundance of inflammatory myeloid cells by condition.

Proportion = inflammatory myeloid cells / all macrophages + monocytes, per donor. Every macrophage
and monocyte was kept by the subsampling, so this ratio keeps its natural value; a fraction of
all cells would not (the other cell types were capped).

Per cohort: median proportion per condition, pairwise Mann-Whitney tests, and a quasi-binomial
GLM ~ condition + age + sex + chip_version (odds ratios vs Healthy / CD_uninflamed).
Writes results/abundance_inflammatory_myeloid_{per_donor,tests}.csv.
Usage: python src/ibd/abundance.py
"""

import anndata as ad
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy.stats import mannwhitneyu

from config import ALL_FOCUS_MYELOID, ATLAS, CONTRASTS, COHORTS, CONDITIONS, INFLAMMATORY_MYELOID, MIN_CELLS, RESULTS


def main():
    obs = ad.read_h5ad(ATLAS, backed="r").obs
    donors = obs.groupby("individual_id", observed=True)[
        ["condition", "cohort", "sex", "age_binned_10", "chip_version"]].first().astype(
        {"condition": str, "cohort": str, "sex": str, "chip_version": str})
    my = obs[obs.label.isin(ALL_FOCUS_MYELOID)]
    donors["myeloid_cells"] = my.groupby("individual_id", observed=True).size().reindex(donors.index).fillna(0).astype(int)
    donors["inflammatory_cells"] = (my[my.label.isin(INFLAMMATORY_MYELOID)].groupby("individual_id", observed=True)
                                    .size().reindex(donors.index).fillna(0).astype(int))
    donors = donors[donors.myeloid_cells >= MIN_CELLS].copy()
    donors["proportion"] = donors.inflammatory_cells / donors.myeloid_cells

    rows = []
    for cohort in COHORTS:
        d = donors[donors.cohort == cohort].copy()
        for c in CONDITIONS:
            p = d.loc[d.condition == c, "proportion"]
            rows.append(dict(cohort=cohort, test="summary", group=c, n_donors=len(p), median=p.median(),
                             q25=p.quantile(.25), q75=p.quantile(.75), frac_donors_gt_10pct=(p > .1).mean()))
        for name, num, den in CONTRASTS:
            a, b = d.loc[d.condition == num, "proportion"], d.loc[d.condition == den, "proportion"]
            rows.append(dict(cohort=cohort, test="mann_whitney", group=name, n_donors=len(a) + len(b),
                             p=mannwhitneyu(a, b).pvalue))
        # Quasi-binomial GLM on cell counts, donors weighted by their myeloid cell count.
        g = d[d.chip_version != "NA"].copy()
        g["age_c"] = (g.age_binned_10.astype(float) - 50) / 10
        for ref in ["Healthy", "CD_uninflamed"]:
            formula = (f"proportion ~ C(condition, Treatment('{ref}')) + age_c + sex"
                       + (" + chip_version" if g.chip_version.nunique() > 1 else ""))
            fit = smf.glm(formula, g, family=sm.families.Binomial(), var_weights=g.myeloid_cells).fit(scale="X2")
            for term in fit.params.index:
                if "condition" not in term:
                    continue
                lvl = term.split("[T.")[1].rstrip("]")
                if (lvl, ref) not in [(num, den) for _, num, den in CONTRASTS]:
                    continue
                lo, hi = np.exp(fit.conf_int().loc[term])
                rows.append(dict(cohort=cohort, test="quasibinomial_glm", group=f"{lvl}_vs_{ref}",
                                 n_donors=len(g), odds_ratio=np.exp(fit.params[term]),
                                 or_ci_low=lo, or_ci_high=hi, p=fit.pvalues[term], formula=formula))
    tests = pd.DataFrame(rows).drop_duplicates(subset=["cohort", "test", "group"])
    pd.set_option("display.width", 250)
    print(tests.drop(columns=["formula"]).round(4).to_string(index=False))
    RESULTS.mkdir(exist_ok=True)
    donors.to_csv(RESULTS / "abundance_inflammatory_myeloid_per_donor.csv")
    tests.to_csv(RESULTS / "abundance_inflammatory_myeloid_tests.csv", index=False)


if __name__ == "__main__":
    main()
