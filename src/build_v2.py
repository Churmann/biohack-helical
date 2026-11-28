"""Second submission: top100_v1 scoring plus a model-evidence term from the in-silico knockout screen.

Model evidence comes from results/perturbation_scores.csv (read only). Each row is one gene x cell type;
each embedding model contributes a set of columns, named by the suffix in MODELS (Geneformer has none).
`null_percentile<suffix>` places the knockout's donor-level shift towards Healthy within 30
detection-matched null knockouts of the same cell type.

A gene x cell type is a *convergent model hit* when, in every model in CONVERGENT_MODELS:
    PCT_COLUMN >= CONVERGENT_PCT (optionally mean_shift > 0), and the knockout keeps cell identity
    (identity_kept >= identity_control - MAX_IDENTITY_LOSS).
A gene is convergent if it is a convergent hit in at least one cell type.

Effect on the ranking (v1 tiers are kept; the bonus only reorders genes inside a tier):
    tiers = approved sub-groups (clinical centrality, order fixed unless REORDER_APPROVED),
            other clinical targets, non-clinical genes (disease DE + genetic risk)
    within a tier: sort by v1 score + MODEL_BONUS (convergent) or SINGLE_MODEL_BONUS (one model only).
Replacements: a convergent hit (or, with REPLACE_WITH = "strong", every model >= STRONG_PCT and CI above 0)
that is not in the list replaces the weakest non-clinical slot, at most MAX_REPLACEMENTS times.
Genetic risk genes are protected from replacement when PROTECT_GENETIC.

With every bonus at 0 and no replacements the output equals top100_v1 (checked on each run).

Writes results/top100_v2.csv (rank, gene), results/top100_v2_details.csv, results/top100_v2_changes.csv.
Usage:
    python src/build_v2.py                          # needs Geneformer and scGPT columns (final scores)
    python src/build_v2.py --dry-run --models geneformer,pca
        # test with the models present now; writes to data/v2_dryrun/ instead of results/
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "ibd"))
import submission_v1 as v1  # noqa: E402
from config import RESULTS, ROOT  # noqa: E402

# ---- Weights and thresholds (adjust here) ----
MODELS = {"geneformer": "", "scgpt": "_scgpt", "pca": "_pca"}  # model -> column suffix in perturbation_scores.csv
CONVERGENT_MODELS = ["geneformer", "scgpt"]
PCT_COLUMN = "null_percentile_binned"  # percentile vs nulls in the same detection bin (20 per bin)
CONVERGENT_PCT = 90.0       # detection-matched null percentile, every model
REQUIRE_POSITIVE_SHIFT = True  # also require mean_shift > 0: the knockout moves cells towards Healthy in absolute terms
STRONG_PCT = 95.0           # for replacing a slot from outside the list
REQUIRE_CI_FOR_STRONG = True
MAX_IDENTITY_LOSS = 0.05    # knockout may lose at most this share of cells' identity vs control
MODEL_BONUS = 0.75          # added to the v1 score of a convergent gene (v1 data support is 0-3): a nudge
SINGLE_MODEL_BONUS = 0.0    # added when only one model passes CONVERGENT_PCT
REORDER_APPROVED = False    # if False the approved sub-groups keep their clinical-centrality order
MAX_REPLACEMENTS = 2
REPLACE_WITH = "convergent"  # "convergent" or "strong": which hits outside the list may take a slot
PROTECT_GENETIC = True
# Clinical targets placed directly after the core approved sub-groups, before 5-ASA/immunosuppressants.
PROMOTE_AFTER_CORE = ["TNFSF15", "IL23R"]
N_CORE_GROUPS = 2           # APPROVED_ORDER[0:2] are the core approved IBD mechanisms
# IBD genetic risk genes replacing the weakest DE-only genes.
GENETIC_FILE = RESULTS / "ot_genetic_association_v2.csv"  # Open Targets genetic association, CD or IBD
MIN_GENETIC = 0.5
MIN_FOCUS_PCT = 10.0        # % of cells expressing in at least one focus cell type
GENETIC_PRIORITY = ["IL10RA", "IL10RB", "STAT3", "NKX2-3", "IRF5", "PTGER4", "SMAD3", "TNFAIP3", "IL18RAP"]
GENETIC_REPLACEABLE = ["PTPN1", "ITGB5", "ITGA9", "CD274", "PDCD1LG2", "STAT2", "LYN", "ZFP36"]
N_GENETIC_SWAPS = 8         # eligible GENETIC_PRIORITY genes first (by genetic score), then other eligible genes
# Fibrosis / stricturing CD coverage (results/fibrosis_clinical_targets.csv, fibrosis_fibroblast_de.csv):
# (out, in, fibrosis evidence term added to v1 data support, why).
FIBROSIS_SWAPS = [
    ("CEBPB", "ROCK2", 1.0, "RXC008 (gut-restricted ROCK inhibitor) Phase 2 in CD strictures, NCT07832435"),
    ("CD163", "CTSK", 0.5, "replicated fibroblast DE (collagen degradation), fibroblast-specific"),
    ("SYK", "IL36R", 1.0, "spesolimab Phase 2a in fibrostenotic CD, NCT05013385"),
]
ALIAS = {"IL36R": "IL1RL2"}  # drug-target symbol -> atlas symbol

SCORES = RESULTS / "perturbation_scores.csv"


def model_evidence(scores: pd.DataFrame, models: list[str]) -> pd.DataFrame:
    """Per gene: convergent / strong flags, best cell type, and per-model best percentile."""
    s = scores.copy()
    passes, strong = [], []
    for m in models:
        sx = MODELS[m]
        keep_id = s[f"identity_kept{sx}"] >= s[f"identity_control{sx}"] - MAX_IDENTITY_LOSS
        pos = (s[f"mean_shift{sx}"] > 0) if REQUIRE_POSITIVE_SHIFT else True
        ok = (s[f"{PCT_COLUMN}{sx}"] >= CONVERGENT_PCT) & pos & keep_id
        st = (s[f"{PCT_COLUMN}{sx}"] >= STRONG_PCT) & pos & keep_id
        if REQUIRE_CI_FOR_STRONG:
            st &= s[f"ci_low{sx}"] > 0
        s[f"pass_{m}"], s[f"strong_{m}"] = ok, st
        passes.append(ok)
        strong.append(st)
    s["convergent"] = np.logical_and.reduce(passes)
    s["strong"] = np.logical_and.reduce(strong)
    s["n_models_pass"] = np.sum(passes, axis=0)
    s["min_pct"] = s[[f"{PCT_COLUMN}{MODELS[m]}" for m in models]].min(axis=1)
    if "convergent_hit" in s and set(models) == {"geneformer", "scgpt"} and not REQUIRE_POSITIVE_SHIFT:
        assert (s.convergent == s.convergent_hit).all(), "convergent definition differs from the screen's convergent_hit"

    g = s.sort_values(["convergent", "min_pct"], ascending=False).groupby("gene")
    best = g.first()
    out = pd.DataFrame({
        "convergent": g.convergent.any(),
        "strong": g.strong.any(),
        "max_models_pass": g.n_models_pass.max(),
        "best_cell_type": best.cell_type,
        "best_min_pct": best.min_pct,
        "convergent_cell_types": s[s.convergent].groupby("gene").cell_type.agg(", ".join)
                                 .reindex(best.index).fillna(""),
        **{f"pct_{m}": best[f"{PCT_COLUMN}{MODELS[m]}"] for m in models},
    })
    return out, s.convergent


def tier_of(row) -> int:
    if row.kind == "clinical" and row.tier < len(v1.APPROVED_ORDER):
        return int(row.tier)
    return len(v1.APPROVED_ORDER) + (0 if row.kind == "clinical" else 1)


def order(top: pd.DataFrame, promote: bool = True) -> pd.DataFrame:
    """Sort within tiers by score + model bonus; approved sub-groups keep their order unless REORDER_APPROVED."""
    t = top.copy()
    t["v2_tier"] = [float(tier_of(r)) for r in t.itertuples()]
    if promote:
        for i, g in enumerate(PROMOTE_AFTER_CORE):
            if g in t.index:
                t.loc[g, "v2_tier"], t.loc[g, "tier_pos"] = N_CORE_GROUPS - 0.5, i
    t["v2_score"] = t.score + t.model_bonus
    fixed = (t.v2_tier < len(v1.APPROVED_ORDER)) & (not REORDER_APPROVED)
    t["fixed_pos"] = np.where(fixed, t.tier_pos, 0)
    t = t.sort_values(["v2_tier", "fixed_pos", "v2_score", "tiebreak"],
                      ascending=[True, True, False, False], kind="stable")
    t["rank"] = np.arange(1, len(t) + 1)
    return t


def score_outside(genes: list[str], res: dict) -> pd.DataFrame:
    """v1-style rows for genes not in top100_v1: clinical targets use their v1 score, others DE support."""
    clin, pool = res["clin"], res["cand_pool"]
    rows = []
    for g in genes:
        if g in clin.index:
            r = clin.loc[g].copy(); r["kind"] = "clinical"
        elif g in pool.index:
            r = pool.loc[g].copy(); r["kind"] = "disease_DE"
        else:
            continue  # no v1 evidence at all: not eligible
        r["tier"], r["tier_pos"] = len(v1.APPROVED_ORDER), 0
        r["tiebreak"] = r.get("de_score", 0) if pd.notna(r.get("de_score", np.nan)) else 0
        rows.append(r.rename(g))
    return pd.DataFrame(rows)


def main(models: list[str], dry_run: bool, write: bool = True):
    """Build v2. write=False returns the frames (used by build_v3.py) and writes nothing."""
    scores = pd.read_csv(SCORES)
    missing = [m for m in models if f"{PCT_COLUMN}{MODELS[m]}" not in scores.columns]
    if missing:
        raise SystemExit(f"{SCORES.name} has no columns for {missing} yet (need null_percentile{MODELS[missing[0]]}). "
                         "Rerun once the screen is final, or use --dry-run --models with the models present.")
    out_dir = ROOT / "data" / "v2_dryrun" if dry_run else RESULTS
    if write:
        out_dir.mkdir(parents=True, exist_ok=True)

    res = v1.build(write=False, verbose=False)
    top = res["top"].copy()
    excluded = set(res["excl"].gene)
    ev, scores_conv = model_evidence(scores, models)

    # Invariant: with no bonus and no replacements, v2 ordering == v1 ordering.
    chk = order(top.assign(model_bonus=0.0), promote=False)
    assert list(chk.index) == list(top.index), "v2 ordering with zero bonus differs from top100_v1"

    def bonus(g):
        if g not in ev.index:
            return 0.0
        if ev.loc[g, "convergent"]:
            return MODEL_BONUS
        return SINGLE_MODEL_BONUS if ev.loc[g, "max_models_pass"] >= 1 else 0.0

    # IBD genetic risk genes replace the weakest DE-only genes.
    gen = pd.read_csv(GENETIC_FILE, index_col="gene")
    cand = [g for g in gen.index[gen.genetic_score > MIN_GENETIC] if g not in top.index and g not in excluded]
    gex = v1.expression(cand)
    cand = [g for g in cand if g in gex.index and gex.loc[g, "max_pct_focus"] >= MIN_FOCUS_PCT]
    pri = sorted([g for g in cand if g in GENETIC_PRIORITY], key=lambda g: -gen.loc[g, "genetic_score"])
    rest = sorted([g for g in cand if g not in GENETIC_PRIORITY], key=lambda g: -gen.loc[g, "genetic_score"])
    replaceable = top.loc[[g for g in GENETIC_REPLACEABLE if g in top.index]].sort_values(["score", "tiebreak"])
    n_swap = min(N_GENETIC_SWAPS, len(replaceable), len(pri) + len(rest))
    g_in = (pri + rest)[:n_swap]
    g_out = list(replaceable.index[:n_swap])
    gnew = res["de"].reindex(g_in).join(gex.loc[g_in]).join(gen[["genetic_score"]])
    gnew["kind"], gnew["gene_class"] = "genetic_risk", [v1.gene_class(g) for g in g_in]
    gnew["de_score"] = gnew.de_score.fillna(0)
    gnew["s_de"], gnew["s_expr"] = v1.data_support(gnew)
    gnew["data_support"] = gnew.s_de + gnew.s_expr
    gnew["score"] = gnew.data_support + gnew.genetic_score
    gnew["tier"], gnew["tier_pos"], gnew["tiebreak"] = len(v1.APPROVED_ORDER), 0, gnew.de_score
    gnew["highest_phase"] = [res["clin"].loc[g, "highest_phase"] if g in res["clin"].index else np.nan for g in g_in]
    gnew["reason"] = [v1.reason(r) for r in gnew.rename_axis("gene").reset_index().itertuples()]
    top = pd.concat([top.drop(index=g_out), gnew])
    genetic_unused = [g for g in pri if g not in g_in]

    # Fibrosis swaps: fixed pairs, scored like the genetic genes (v1 data support + evidence term).
    f_out = [o for o, *_ in FIBROSIS_SWAPS]
    assert all(o in top.index and top.loc[o, "kind"] == "disease_DE" for o in f_out), "fibrosis swap-out not a DE-only gene"
    f_in = [i for _, i, *_ in FIBROSIS_SWAPS]
    fex = v1.expression([ALIAS.get(g, g) for g in f_in]).rename(index={v: k for k, v in ALIAS.items()})
    fnew = res["de"].reindex([ALIAS.get(g, g) for g in f_in]).set_axis(f_in).join(fex)
    fnew["kind"], fnew["gene_class"] = "fibrosis", [v1.gene_class(g) for g in f_in]
    fnew["de_score"] = fnew.de_score.fillna(0)
    fnew["s_de"], fnew["s_expr"] = v1.data_support(fnew)
    fnew["data_support"] = fnew.s_de + fnew.s_expr
    fnew["fibrosis_score"] = [w for *_, w, _ in FIBROSIS_SWAPS]
    fnew["score"] = fnew.data_support + fnew.fibrosis_score
    fnew["tier"], fnew["tier_pos"], fnew["tiebreak"] = len(v1.APPROVED_ORDER), 0, fnew.de_score
    fnew["highest_phase"] = [res["clin"].loc[g, "highest_phase"] if g in res["clin"].index else np.nan for g in f_in]
    fnew["reason"] = [f"fibrosis/stricturing CD: {why}; expr: {fex.loc[g, 'top_cell_type']} "
                      f"{fex.loc[g, 'max_pct_expressing']:.0f}%, Fibroblasts-focus {fex.loc[g, 'max_pct_focus']:.0f}%"
                      for (_, g, _, why) in FIBROSIS_SWAPS]
    top = pd.concat([top.drop(index=f_out), fnew])

    # Replacements from outside the list.
    eligible = ev.index[ev.convergent if REPLACE_WITH == "convergent" else ev.strong]
    outside = [g for g in eligible if g not in top.index and g not in excluded]
    incoming = score_outside(outside, res)
    if len(incoming):
        incoming = incoming.assign(model_bonus=[bonus(g) for g in incoming.index])
        incoming = incoming.sort_values("score", ascending=False).head(MAX_REPLACEMENTS)
    protect = {"genetic_risk", "fibrosis"} if PROTECT_GENETIC else set()
    slots = top[(top.kind != "clinical") & ~top.kind.isin(protect)].copy()
    slots["model_bonus"] = [bonus(g) for g in slots.index]
    slots = slots[~slots.index.isin(ev.index[ev.convergent])]  # a convergent gene keeps its slot
    weakest = slots.sort_values(["score", "tiebreak"]).head(len(incoming))
    top = pd.concat([top.drop(index=weakest.index), incoming])
    top["model_bonus"] = [bonus(g) for g in top.index]

    v2 = order(top).join(ev, how="left")
    v1_rank = res["top"]["rank"]
    v2["v1_rank"] = v1_rank.reindex(v2.index)
    v2["rank_change"] = v2.v1_rank - v2["rank"]
    assert len(v2) == 100 and v2.index.is_unique

    changes = ([dict(gene=g, change="out", v1_rank=int(v1_rank[g]), why="weakest DE-only gene, replaced by genetic risk gene")
                for g in g_out]
               + [dict(gene=g, change="in", v2_rank=int(v2.loc[g, "rank"]),
                       why=f"IBD genetic risk gene (Open Targets {gen.loc[g, 'genetic_score']:.2f}, "
                           f"{gex.loc[g, 'max_pct_focus']:.0f}% of {gex.loc[g, 'top_focus_cell_type']})") for g in g_in]
               + [dict(gene=o, change="out", v1_rank=int(v1_rank[o]), why=f"weak DE-only gene, replaced by {i} (fibrosis)")
                  for o, i, *_ in FIBROSIS_SWAPS]
               + [dict(gene=i, change="in", v2_rank=int(v2.loc[i, "rank"]), why=f"fibrosis/stricturing CD: {why}")
                  for _, i, _, why in FIBROSIS_SWAPS]
               + [dict(gene=g, change="out", v1_rank=int(v1_rank[g]), why="weakest non-clinical slot")
                for g in weakest.index]
               + [dict(gene=g, change="in", v2_rank=int(v2.loc[g, "rank"]),
                       why=f"strong convergent model hit ({ev.loc[g, 'best_cell_type']})") for g in incoming.index]
               + [dict(gene=g, change="moved", v1_rank=int(v2.loc[g, "v1_rank"]), v2_rank=int(v2.loc[g, "rank"]),
                       why=("promoted after the core approved tier" if g in PROMOTE_AFTER_CORE
                            else "up: convergent model hit" if bool(v2.loc[g, "convergent"]) and v2.loc[g, "rank_change"] > 0
                            else "shifted by other genes' bonus or replacements"))
                  for g in v2.index if pd.notna(v2.loc[g, "v1_rank"]) and v2.loc[g, "rank_change"] != 0])
    if not write:
        return dict(v2=v2, top=top, ev=ev, res=res, bonus=bonus, excluded=excluded)
    v2.rename_axis("gene")[["rank"]].reset_index()[["rank", "gene"]].to_csv(out_dir / "top100_v2.csv", index=False)
    cols = ["rank", "v1_rank", "rank_change", "kind", "v2_tier", "score", "model_bonus", "v2_score", "convergent",
            "strong", "max_models_pass", "best_cell_type", "convergent_cell_types"] + [f"pct_{m}" for m in models] \
        + ["highest_phase", "reason"]
    v2.rename_axis("gene")[[c for c in cols if c in v2.columns]].to_csv(out_dir / "top100_v2_details.csv",
                                                                      float_format="%.4g")
    pd.DataFrame(changes).to_csv(out_dir / "top100_v2_changes.csv", index=False)

    pd.set_option("display.width", 220)
    print(f"models: {models}{' (DRY RUN)' if dry_run else ''}; scored genes: {len(ev)}, convergent: "
          f"{int(ev.convergent.sum())}, strong: {int(ev.strong.sum())}; replacements: {len(incoming)}")
    print(f"convergent gene x cell-type hits: {int(scores_conv.sum())}; genetic candidates eligible: {len(cand)}; "
          f"swapped in: {g_in}; priority genes not used: {genetic_unused}")
    print(pd.DataFrame(changes).to_string(index=False) if changes else "no changes")
    print(f"wrote {out_dir / 'top100_v2.csv'}")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--models", default=",".join(CONVERGENT_MODELS),
                   help="comma-separated models that must all pass (default: geneformer,scgpt)")
    p.add_argument("--dry-run", action="store_true")
    a = p.parse_args()
    CONVERGENT_MODELS[:] = a.models.split(",")
    main(CONVERGENT_MODELS, a.dry_run)
