"""Consistent tier ordering of the v4 gene set: top100_v4b (v2, v3 and v4 are left unchanged).

Same 100 genes and scores as results/top100_v4_details.csv, re-ordered by tier:
  1. core approved mechanisms, TL1A/IL23R and 5-ASA targets: ranks 1-20 exactly as in v4;
  2. the genetic risk block GENETIC_BLOCK at ranks 21-25, by Open Targets genetic association score
     (Minikel 2024: genetic support raises clinical success);
  3. every other trial target (including ITGB1, the last gene of v4's approved 5-ASA/immunosuppressant
     group, and IL10) by v2_score = score + model bonus, as in build_v3;
  4. non-clinical genes (genetic risk incl. CARD9 and ATG16L1, replicated disease DE, fibrosis) by v2_score.
Ties keep their v4 order (v4 inherits build_v3's DE-score tiebreak).
Writes results/top100_v4b.csv and results/top100_v4b_details.csv and prints tier boundaries and moves vs v4.
Usage: python src/build_v4b.py
"""

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "ibd"))
from config import RESULTS  # noqa: E402

N_FIXED = 20
GENETIC_BLOCK = ["IRF5", "PTGER4", "IL10RA", "NOD2", "IL10RB"]
GENETIC_FILE = RESULTS / "ot_genetic_association_v2.csv"


def main():
    v4 = pd.read_csv(RESULTS / "top100_v4_details.csv", index_col="gene")
    gen = pd.read_csv(GENETIC_FILE).drop_duplicates("gene").set_index("gene").genetic_score
    assert set(GENETIC_BLOCK) <= set(v4.index) and (v4.loc[GENETIC_BLOCK, "kind"] == "genetic_risk").all()

    fixed = list(v4.index[v4["rank"] <= N_FIXED])
    assert (v4.loc[fixed, "kind"] == "clinical").all()
    block = sorted(GENETIC_BLOCK, key=lambda g: -gen[g])
    rest = v4.drop(index=fixed + block)
    rest = rest.assign(sort_score=rest.score + rest.model_bonus, clin=rest.kind.eq("clinical"))
    rest = rest.sort_values(["clin", "sort_score", "rank"], ascending=[False, False, True], kind="stable")
    clin, nonclin = list(rest.index[rest.clin]), list(rest.index[~rest.clin])
    order = fixed + block + clin + nonclin

    tiers = (["core approved"] * 14 + ["TL1A/IL23R"] * 2 + ["5-ASA targets"] * 4
             + ["genetic risk block"] * len(block) + ["other trial targets"] * len(clin)
             + ["non-clinical"] * len(nonclin))
    out = v4.loc[order].drop(columns=["rank", "v3_rank", "rank_change"])
    out.insert(0, "rank", range(1, 101))
    out.insert(1, "v4_rank", v4["rank"].reindex(order))
    out.insert(2, "rank_change", out.v4_rank - out["rank"])
    out.insert(3, "tier", tiers)
    out.insert(4, "genetic_score", gen.reindex(order).where(out.kind == "genetic_risk").round(4))
    assert len(out) == 100 and out.index.is_unique and set(out.index) == set(v4.index)
    assert list(out.loc[fixed, "tier"].unique()) == ["core approved", "TL1A/IL23R", "5-ASA targets"]
    assert out.loc[fixed, "rank"].tolist() == v4.loc[fixed, "rank"].tolist()

    out.index.name = "gene"
    out[["rank"]].reset_index()[["rank", "gene"]].to_csv(RESULTS / "top100_v4b.csv", index=False)
    out.to_csv(RESULTS / "top100_v4b_details.csv", float_format="%.4g")

    pd.set_option("display.width", 250); pd.set_option("display.max_rows", 200)
    print("Tier boundaries")
    for t, grp in out.groupby("tier", sort=False):
        print(f"  {t:20s} ranks {grp['rank'].min():3d}-{grp['rank'].max():3d}  ({len(grp)} genes)")
    print("\nGenetic block (Open Targets genetic association):")
    print(out.loc[block, ["rank", "v4_rank", "genetic_score"]].to_string())
    moved = out[out.rank_change != 0]
    print(f"\nMoves vs v4: {len(moved)} genes change rank, {100 - len(moved)} keep it")
    print(moved[["rank", "v4_rank", "rank_change", "tier", "kind", "score", "model_bonus"]].to_string())


if __name__ == "__main__":
    main()
