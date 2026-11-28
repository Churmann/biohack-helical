"""Genetics-forward variant: top100_v4 (top100_v2 and top100_v3 are left unchanged).

Starts from results/top100_v3.csv / top100_v3_details.csv and then:
  1. Drops the antimetabolite / calcineurin targets DROP (mycophenolate, azathioprine, methotrexate, cyclosporine).
  2. Fills the freed slots, in rank order, with the highest-scored remaining genes:
       first IL10, which has a verified IBD trial (IL10_EVIDENCE), scored like the v3 clinical additions;
       then IBD genetic risk genes expressed by >= v1.MIN_FOCUS_PCT % of cells in a focus cell type
       (GENETIC), highest v2 score first.
  3. Moves PROMOTE (NOD2, IL10RA, IL10RB) to ranks PROMOTE_AT.. in score order; genes below shift down.
Writes results/top100_v4.csv and results/top100_v4_details.csv and prints every change.
Usage: python src/build_v4.py
"""

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent / "ibd"))
import build_v2 as b2  # noqa: E402
import submission_v1 as v1  # noqa: E402
from config import RESULTS  # noqa: E402

DROP = {
    "IMPDH2": "mycophenolate target; broad antimetabolite, not an IBD-specific mechanism",
    "IMPDH1": "mycophenolate target; broad antimetabolite, not an IBD-specific mechanism",
    "PPAT": "azathioprine target; broad antimetabolite, not an IBD-specific mechanism",
    "DHFR": "methotrexate target; broad antimetabolite, not an IBD-specific mechanism",
    "PPIA": "cyclosporine target; broad calcineurin-pathway immunosuppressant, not an IBD-specific mechanism",
}
PROMOTE = ["NOD2", "IL10RA", "IL10RB"]
PROMOTE_AT = 25
GENETIC = ["ATG16L1", "CARD9", "IRF5", "PTGER4"]
# Trial check on ClinicalTrials.gov, 2026-11-28.
IL10_EVIDENCE = dict(
    highest_phase="Phase 1/2", phase_rank=3.5,
    drugs="AG011 (Phase 1/2)",
    mechanism="IL-10 delivered by L. lactis engineered to secrete human IL-10 [AGONIST]",
    example_trials="NCT00729872",
)


def il10_row(res: dict, bonus) -> pd.Series:
    """IL10 scored as the v1-v3 clinical targets: phase weight + data support + model bonus."""
    r = res["de"].reindex(["IL10"]).join(v1.expression(["IL10"])).iloc[0].copy()
    for k, v in IL10_EVIDENCE.items():
        r[k] = v
    r["kind"], r["gene_class"] = "clinical", v1.gene_class("IL10")
    r["de_score"] = 0 if pd.isna(r.de_score) else r.de_score
    s_de, s_ex = v1.data_support(r.to_frame().T)
    r["model_bonus"] = bonus("IL10")
    r["score"] = r.phase_rank + float(s_de.iloc[0]) + float(s_ex.iloc[0])
    r["reason"] = v1.reason(r.rename("IL10").to_frame().T.rename_axis("gene").reset_index().itertuples().__next__())
    return r


def main():
    v3 = pd.read_csv(RESULTS / "top100_v3_details.csv", index_col="gene")
    v2 = pd.read_csv(RESULTS / "top100_v2_details.csv", index_col="gene")
    assert set(DROP) | set(PROMOTE) <= set(v3.index) and not set(GENETIC + ["IL10"]) & set(v3.index)
    b = b2.main(b2.CONVERGENT_MODELS, dry_run=False, write=False)
    ev, res, bonus = b["ev"], b["res"], b["bonus"]
    changes = []

    # 1-2. Fill the dropped slots: IL10 first, then expressed genetic risk genes by score.
    il10 = il10_row(res, bonus)
    gex = v1.expression(GENETIC)
    gen = v2.loc[GENETIC].copy()
    gen["max_pct_focus"], gen["top_focus_cell_type"] = gex.max_pct_focus, gex.top_focus_cell_type
    for g in GENETIC:
        assert gen.loc[g, "kind"] == "genetic_risk"
        if gen.loc[g, "max_pct_focus"] < v1.MIN_FOCUS_PCT:
            print(f"skip {g}: {gen.loc[g, 'max_pct_focus']:.1f}% in focus cells (< {v1.MIN_FOCUS_PCT:.0f}%)")
    fill = ["IL10"] + list(gen[gen.max_pct_focus >= v1.MIN_FOCUS_PCT].sort_values("score", ascending=False).index)
    order = list(v3.sort_values("rank").index)
    slots = sorted(order.index(g) for g in DROP)
    assert len(fill) >= len(slots), f"only {len(fill)} replacements for {len(slots)} slots"
    for pos, g in zip(slots, fill):
        out = order[pos]
        order[pos] = g
        if g == "IL10":
            why = (f"{il10.highest_phase} ({il10.drugs}; trial {il10.example_trials}, verified IBD trial); "
                   f"score {il10.score:.2f}")
        else:
            why = (f"genetic risk gene, {gen.loc[g, 'max_pct_focus']:.0f}% of {gen.loc[g, 'top_focus_cell_type']}; "
                   f"score {gen.loc[g, 'score']:.2f}")
        changes.append(dict(gene=out, change="out", v3_rank=pos + 1, why=f"dropped: {DROP[out]}"))
        changes.append(dict(gene=g, change="in", v3_rank=None, why=f"takes slot {pos + 1}: {why}"))

    # 3. Promote NOD2, IL10RA, IL10RB to ranks PROMOTE_AT.. (highest score first).
    prom = list(v3.loc[PROMOTE].sort_values("score", ascending=False).index)
    order = [g for g in order if g not in prom]
    order[PROMOTE_AT - 1:PROMOTE_AT - 1] = prom
    assert len(order) == 100 and len(set(order)) == 100

    # Details: v3 rows, v2 rows for the genetic genes, a fresh row for IL10.
    cols = ["kind", "v2_tier", "score", "model_bonus", "v2_score", "convergent", "best_cell_type",
            "highest_phase", "reason"]
    il10_d = il10.reindex(cols)
    il10_d["convergent"] = ev.convergent.get("IL10", pd.NA) if "convergent" in ev else pd.NA
    il10_d["best_cell_type"] = ev.best_cell_type.get("IL10", pd.NA) if "best_cell_type" in ev else pd.NA
    det = pd.concat([v3[cols], gen[cols],
                     il10_d.rename("IL10").to_frame().T])
    v4 = det.loc[order].infer_objects()
    v4.insert(0, "rank", range(1, 101))
    v4.insert(1, "v3_rank", v3["rank"].reindex(v4.index))
    v4.insert(2, "rank_change", v4.v3_rank - v4["rank"])
    v4.index.name = "gene"

    for g in prom:
        changes.append(dict(gene=g, change="moved", v3_rank=int(v3.loc[g, "rank"]),
                            why=f"promoted to rank {order.index(g) + 1} (IBD genetic risk gene, genetics-forward variant)"))
    ch = pd.DataFrame(changes)
    ch["v4_rank"] = [order.index(g) + 1 if g in order else None for g in ch.gene]

    v4[["rank"]].reset_index()[["rank", "gene"]].to_csv(RESULTS / "top100_v4.csv", index=False)
    v4.to_csv(RESULTS / "top100_v4_details.csv", float_format="%.4g")

    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 160)
    n_clin = int((v4.kind == "clinical").sum())
    print(f"clinical {n_clin}, non-clinical {100 - n_clin}")
    print(ch[["gene", "change", "v3_rank", "v4_rank", "why"]].to_string(index=False))
    shifted = v4[(v4.rank_change != 0) & v4.v3_rank.notna() & ~v4.index.isin(prom)]
    print(f"\n{len(shifted)} other genes shift by {sorted(set(shifted.rank_change.astype(int)))} "
          f"(ranks {int(shifted['rank'].min())}-{int(shifted['rank'].max())}) to make room at {PROMOTE_AT}")
    print(v4[["rank", "v3_rank", "kind", "score", "highest_phase"]].head(32).to_string())


if __name__ == "__main__":
    main()
