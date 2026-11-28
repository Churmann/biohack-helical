"""Variant list with a higher clinical share: top100_v3 (top100_v2 is left unchanged).

Starts from the v2 build (src/build_v2.py, same tiers, scoring and model bonus) and then:
  1. Demotes clinical targets with no real IBD trial for that mechanism (DEMOTE) out of the list.
  2. Reclassifies v2 fibrosis genes that have an IBD drug trial (ROCK2: RXC008; IL36R: spesolimab) as clinical.
  3. Adds verified clinical targets (ADD), scored exactly as v1/v2 clinical targets:
         score = phase weight (Approved 9, filed 6, Phase 3 5, Phase 2/3 4.5, Phase 2 4, Phase 1/2 3.5, Phase 1 3)
               + data support (2 x min(DE score, 20)/20 + min(max % expressing over 57 labels / 10, 1))
               + model bonus (0.75 for a convergent knockout hit)
     Trials come from results/clinical_targets.csv or, for targets not in it, results/clinical_targets_v3_additions.csv.
  4. Makes room by dropping non-clinical genes: DROP_FIRST, then genetic risk genes with no replicated DE and
     no model hit (lowest score first), never KEEP, until N_NONCLINICAL remain.
Writes results/top100_v3.csv, results/top100_v3_details.csv, results/top100_v3_changes.csv.
Usage: python src/build_v3.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent / "ibd"))
import build_v2 as b2  # noqa: E402
import submission_v1 as v1  # noqa: E402
from config import RESULTS  # noqa: E402

N_NONCLINICAL = 12
# gene -> why it leaves the clinical tier (trial check on ClinicalTrials.gov, 2026-11-28)
DEMOTE = {
    "ELANE": "sivelestat (Phase 3 label in Open Targets/TTD) has no IBD trial on ClinicalTrials.gov",
    "TLR7": "hydroxychloroquine IBD trials (NCT01783106, NCT05119140) test an antibiotic combination and Treg "
            "CTLA-4, not TLR7",
    "GUCY2C": "plecanatide/dolcanatide (Phase 3 label in Open Targets/TTD) have no IBD trial on ClinicalTrials.gov",
}
RECLASSIFY = ["ROCK2", "IL36R"]
ADD = ["CRBN", "PDE4A", "VDR", "RIPK2", "IL6ST", "LANCL2", "CSF1R", "CD40", "IL1A", "CXCL8", "ROCK1", "PPIA", "CX3CL1"]
DROP_FIRST = ["STAT1", "HIF1A", "AXL", "FCGR3A"]
KEEP = {"NAMPT", "JUNB", "CXCL10", "LRRK2", "IRF1", "NOD2", "IL10RB", "SMAD3", "CTSK", "OSM"}
ALIAS = {"IL36R": "IL1RL2"}  # drug-target symbol -> atlas symbol


def clinical_rows(genes: list[str], res: dict, bonus) -> pd.DataFrame:
    """v1/v2 clinical scoring for genes added in v3."""
    extra = pd.read_csv(RESULTS / "clinical_targets_v3_additions.csv").set_index("gene_symbol")
    base = pd.read_csv(RESULTS / "clinical_targets.csv").set_index("gene_symbol")
    src = pd.concat([extra, base.drop(index=extra.index, errors="ignore")])
    missing = [g for g in genes if g not in src.index]
    assert not missing, f"no clinical evidence row for {missing}"
    atlas = [ALIAS.get(g, g) for g in genes]
    ex = v1.expression(atlas).rename(index={v: k for k, v in ALIAS.items()})
    rows = res["de"].reindex(atlas).set_axis(genes).join(ex)
    rows = rows.join(src.loc[genes, ["highest_phase", "phase_rank", "drugs", "mechanism", "example_trials"]])
    rows["kind"], rows["gene_class"] = "clinical", [v1.gene_class(g) for g in genes]
    rows["de_score"] = rows.de_score.fillna(0)
    rows["phase_weight"] = rows.phase_rank
    rows["s_de"], rows["s_expr"] = v1.data_support(rows)
    rows["data_support"] = rows.s_de + rows.s_expr
    rows["score"] = rows.phase_weight + rows.data_support
    rows["tier"], rows["tier_pos"], rows["tiebreak"] = len(v1.APPROVED_ORDER), 0, rows.de_score
    rows["model_bonus"] = [bonus(g) for g in genes]
    rows["reason"] = [v1.reason(r) for r in rows.rename_axis("gene").reset_index().itertuples()]
    return rows


def main():
    b = b2.main(b2.CONVERGENT_MODELS, dry_run=False, write=False)
    top, ev, res, bonus, v2 = b["top"].copy(), b["ev"], b["res"], b["bonus"], b["v2"]
    assert not set(ADD) & set(top.index), "an added gene is already in v2"
    changes = []

    # 1. Demote clinical targets without a real IBD trial.
    for g, why in DEMOTE.items():
        assert top.loc[g, "kind"] == "clinical"
        changes.append(dict(gene=g, change="out", v2_rank=int(v2.loc[g, "rank"]), why=f"demoted: {why}"))
    top = top.drop(index=list(DEMOTE))

    # 2. Reclassify fibrosis genes with an IBD drug trial as clinical; 3. add verified clinical targets.
    new = clinical_rows(RECLASSIFY + ADD, res, bonus)
    for g in RECLASSIFY:
        changes.append(dict(gene=g, change="reclassified", v2_rank=int(v2.loc[g, "rank"]),
                            why=f"fibrosis -> clinical ({new.loc[g, 'drugs'].split(';')[0]}, {new.loc[g, 'highest_phase']})"))
    top = pd.concat([top.drop(index=RECLASSIFY), new])

    # 4. Drop non-clinical genes until N_NONCLINICAL remain.
    ft = pd.read_csv(RESULTS / "finetune_ko_scores.csv")
    model_hit = set(ev.index[ev.convergent]) | set(ft.gene[ft.hit])
    nc = top[top.kind != "clinical"]
    no_de = nc.n_primary_hits.fillna(0).eq(0) & nc.paired_hit.isna()
    gen_weak = nc[(nc.kind == "genetic_risk") & no_de & ~nc.index.isin(model_hit)].sort_values("score").index
    order_drop = [g for g in DROP_FIRST + list(gen_weak) if g in nc.index and g not in KEEP]
    n_drop = len(nc) - N_NONCLINICAL
    assert n_drop <= len(order_drop), f"need {n_drop} drops, only {len(order_drop)} eligible"
    for g in order_drop[:n_drop]:
        why = ("weakest non-clinical gene (listed for removal)" if g in DROP_FIRST
               else "genetic risk gene with no replicated DE and no model hit")
        changes.append(dict(gene=g, change="out", v2_rank=int(v2.loc[g, "rank"]), why=why))
    top = top.drop(index=order_drop[:n_drop])
    top["model_bonus"] = [bonus(g) for g in top.index]

    v3 = b2.order(top).join(ev, how="left")
    v3["v2_rank"] = v2["rank"].reindex(v3.index)
    v3["rank_change"] = v3.v2_rank - v3["rank"]
    assert len(v3) == 100 and v3.index.is_unique
    assert KEEP <= set(v3.index), f"kept genes missing: {KEEP - set(v3.index)}"
    n_clin = int((v3.kind == "clinical").sum())
    for c in changes:
        if c["change"] == "reclassified":
            c["v3_rank"] = int(v3.loc[c["gene"], "rank"])
    for g in ADD:
        r = new.loc[g]
        changes.append(dict(gene=g, change="in", v3_rank=int(v3.loc[g, "rank"]),
                            why=f"{r.highest_phase} ({r.drugs.split(';')[0]}; trials {r.example_trials}); "
                                f"expr: {r.top_focus_cell_type} {r.max_pct_focus:.0f}%"))

    v3.rename_axis("gene")[["rank"]].reset_index()[["rank", "gene"]].to_csv(RESULTS / "top100_v3.csv", index=False)
    cols = ["rank", "v2_rank", "rank_change", "kind", "v2_tier", "score", "model_bonus", "v2_score", "convergent",
            "best_cell_type", "highest_phase", "reason"]
    v3.rename_axis("gene")[cols].to_csv(RESULTS / "top100_v3_details.csv", float_format="%.4g")
    pd.DataFrame(changes).to_csv(RESULTS / "top100_v3_changes.csv", index=False)

    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 140)
    print(f"clinical {n_clin}, non-clinical {100 - n_clin}")
    print(pd.DataFrame(changes).to_string(index=False))
    print(v3[["rank", "kind", "v2_tier", "v2_score", "highest_phase"]].head(40).to_string())


if __name__ == "__main__":
    main()
