"""Regenerate the submitted top 100 from evidence + explicit overrides, in one step.

Replaces the build_v2 -> v3 -> v4 -> v4b chain as the thing that defines the final
order. Nothing upstream changes.

Inputs:
  results/top100_v4_details.csv     score, model_bonus and kind of the 100 v4 genes
                                    (built by submission_v1.py / build_v2-v4.py)
  results/overrides.csv             every hand decision, one row each, with a reason and a stage
  Evidence tables, used to score genes added by overrides.csv and to check expression:
  results/replicated_hits.csv       replicated DE (Discovery + Replication)
  data/atlas_expression_by_label.h5ad   % cells expressing per atlas label
  results/perturbation_scores.csv   in-silico knockout screen (convergent rule as build_v2.py)
  results/ot_genetic_association_v2.csv  Open Targets genetic association (CD or IBD)
  results/clinical_trials_final.csv, clinical_targets_v3_additions.csv, clinical_targets.csv
                                    trial evidence (highest phase) for added clinical genes

overrides.csv columns: gene, action, value, tier, reason, source, stage
  pin_rank       value = rank; tier = tier label           (ranks 1-20)
  genetic_block  follows the pinned ranks, sorted by Open Targets genetic association
  drop           value = the added gene this drop makes room for (the drop is skipped if that add fails)
  add            value = kind: "clinical" (needs a verified IBD trial) or "genetic_risk" (no drug;
                 needs Open Targets genetic association > MIN_GENETIC and >= MIN_FOCUS_PCT % of a focus cell type).
                 A gene dropped by an earlier stage can be re-added: it is re-scored as the new kind, with that
                 kind's checks, and the earlier drop is superseded.
  keep           assert the gene stays in the list (a drop in a later stage overrides it)
  append_tier    tier = label; place the (clinical) gene in its own tier directly after "other trial targets",
                 ordered by score + model_bonus, so the ranks above it do not move
  stage          "v4b" rows reproduce results/top100_v4b.csv; later stages are changes on top of it,
                 each on top of its PARENT stage. --stage S builds from the rows of S and all its ancestors
                 (final_c and final_d are alternative branches, both built on final_b).

Added genes are scored with the same formula as every other gene:
  clinical:      phase weight + 2 x min(DE score, 20)/20 + min(max % expressing / 10, 1)
  genetic_risk:  genetic association + 2 x min(DE score, 20)/20 + min(max % expressing / 10, 1)
  plus the model bonus (0.75) when the knockout is a convergent hit (build_v2.model_evidence).
Order: pinned ranks, the genetic block, remaining trial targets by score + model_bonus,
append_tier genes by score + model_bonus, non-clinical genes by score + model_bonus. Ties keep the evidence file's order (added genes last).

Every run rebuilds the v4b stage and asserts it equals results/top100_v4b.csv. The full build
must also equal it unless --allow-change is given. Edit overrides.csv, never this file, to
change the list.

--stage final (default) writes results/top100_final.csv and results/top100_final_details.csv.
--stage final_b writes results/top100_final_b.csv and results/top100_final_b_details.csv, and also
checks that ranks 1-25 equal results/top100_final.csv.
--stage final_c writes results/top100_final_c.csv and results/top100_final_c_details.csv, and also
checks that ranks 1-93 equal results/top100_final_b.csv.
--stage final_d writes results/top100_final_d.csv and results/top100_final_d_details.csv (built on final_b, not
final_c), and also checks that ranks 1-25 equal results/top100_final_b.csv.
Usage: python src/build_final.py [--allow-change] [--stage final|final_b|final_c|final_d]
"""

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent / "ibd"))
import build_v2 as b2  # noqa: E402
import submission_v1 as v1  # noqa: E402
from config import RESULTS, ROOT  # noqa: E402

EVIDENCE = RESULTS / "top100_v4_details.csv"
OVERRIDES = RESULTS / "overrides.csv"
GENETIC = RESULTS / "ot_genetic_association_v2.csv"
FROZEN = RESULTS / "top100_v4b.csv"
ATLAS = ROOT / "data" / "atlas_expression_by_label.h5ad"
TRIAL_FILES = [RESULTS / "clinical_trials_final.csv", RESULTS / "clinical_targets_v3_additions.csv",
               RESULTS / "clinical_targets.csv"]
PHASE_WEIGHT = {"Approved": 9, "Phase 3": 5, "Phase 2/3": 4.5, "Phase 2": 4, "Phase 1/2": 3.5, "Phase 1": 3}
MIN_GENETIC = 0.5
MIN_FOCUS_PCT = v1.MIN_FOCUS_PCT   # 10 %
N_FROZEN_TOP = 25
GENETIC_TIER = "genetic risk block"
STAGES = ["v4b", "final", "final_b", "final_c", "final_d"]
PARENT = {"v4b": None, "final": "v4b", "final_b": "final", "final_c": "final_b", "final_d": "final_b"}
OUTPUT = {"final": "top100_final", "final_b": "top100_final_b", "final_c": "top100_final_c",
          "final_d": "top100_final_d"}
# stage -> (previous stage, number of leading ranks that must equal the previous stage's list)
PREVIOUS = {"final_b": ("final", 25), "final_c": ("final_b", 93), "final_d": ("final_b", 25)}


def lineage(stage: str) -> list[str]:
    """The stage and its ancestors, oldest first."""
    out = []
    while stage is not None:
        out.insert(0, stage)
        stage = PARENT[stage]
    return out
KINDS = {"clinical", "genetic_risk"}


# ---------- evidence ----------

class Evidence:
    """Lazy access to the raw evidence tables."""

    def __init__(self):
        self.gen = pd.read_csv(GENETIC).drop_duplicates("gene").set_index("gene")
        hits = pd.read_csv(RESULTS / "replicated_hits.csv")
        self.de = v1.de_evidence(hits[~hits.excluded])
        self.model, _ = b2.model_evidence(pd.read_csv(b2.SCORES), b2.CONVERGENT_MODELS)
        self.scored = pd.read_csv(RESULTS / "clinical_targets_scored.csv", index_col="gene")
        trials = []
        for f in TRIAL_FILES:
            t = pd.read_csv(f).rename(columns={"gene_symbol": "gene"})
            t["trial_source"] = f.name
            if "trial" not in t:
                t["trial"] = t.get("example_trials")
            if "drug" not in t:
                t["drug"] = t.drugs.str.split(";").str[0].str.strip()
            trials.append(t[["gene", "highest_phase", "drug", "mechanism", "trial", "trial_source"]])
        self.trials = pd.concat(trials).drop_duplicates("gene").set_index("gene")  # first file wins
        e = ad.read_h5ad(ATLAS)
        self.pct = pd.DataFrame(e.layers["pct_expressing"], index=e.obs_names, columns=e.var_names)
        self.ens2sym = pd.Series(e.var_names, index=e.var.gene_ids.values)
        self.focus = [l for l in self.pct.index if l.startswith(("Fibroblasts", "Macrophages", "Monocytes"))]
        ids = pd.concat([pd.read_csv(RESULTS / "clinical_targets.csv").set_index("gene_symbol").ensembl_id,
                         self.scored.ensembl_id, self.gen.ensembl_id])
        self.ensembl = ids[~ids.index.duplicated()]

    def atlas_symbol(self, g):
        """Atlas column for a gene: its symbol, else via its Ensembl ID (drug-target symbol aliases)."""
        if g in self.pct.columns:
            return g, "symbol"
        eid = self.ensembl.get(g)
        if isinstance(eid, str) and eid in self.ens2sym.index:
            return self.ens2sym[eid], f"Ensembl {eid}"
        return None, "not in atlas"

    def expression(self, g) -> dict:
        sym, how = self.atlas_symbol(g)
        if sym is None:
            return dict(atlas_symbol=None, atlas_match=how)
        c = self.pct[sym]
        return dict(atlas_symbol=sym, atlas_match=how, max_pct_expressing=c.max(), top_cell_type=c.idxmax(),
                    max_pct_focus=c[self.focus].max(), top_focus_cell_type=c[self.focus].idxmax())

    def bonus(self, g):
        ok = g in self.model.index and bool(self.model.loc[g, "convergent"])
        return (b2.MODEL_BONUS if ok else 0.0), ok

    def score_added(self, g, kind) -> tuple[dict | None, str]:
        """Score an added gene from the evidence tables. Returns (row, '') or (None, why it fails)."""
        ex = self.expression(g)
        if ex["atlas_symbol"] is None:
            return None, "not in the atlas"
        de_score = float(self.de.de_score.get(ex["atlas_symbol"], 0.0))
        s_de = 2 * min(de_score, v1.DE_CAP) / v1.DE_CAP
        s_ex = min(ex["max_pct_expressing"] / v1.EXPR_FULL_PCT, 1.0)
        bonus, conv = self.bonus(g)
        row = dict(kind=kind, de_score=de_score, s_de=s_de, s_expr=s_ex, model_bonus=bonus, convergent=conv,
                   best_cell_type=self.model.best_cell_type.get(g, np.nan), **ex)
        if kind == "clinical":
            if g not in self.trials.index:
                return None, "no IBD trial row in the trial evidence files"
            t = self.trials.loc[g]
            row.update(highest_phase=t.highest_phase, phase_weight=PHASE_WEIGHT[t.highest_phase])
            row["score"] = row["phase_weight"] + s_de + s_ex
            row["reason"] = (f"{t.highest_phase} ({t.drug}; {str(t.mechanism).split('[')[0].strip()}; "
                             f"{t.trial}); DE score {de_score:.2f}; expr: {ex['top_cell_type']} "
                             f"{ex['max_pct_expressing']:.0f}%")
        else:
            gs = self.gen.genetic_score.get(g, np.nan)
            if not gs > MIN_GENETIC:
                return None, f"Open Targets genetic association {gs} <= {MIN_GENETIC}"
            if ex["max_pct_focus"] < MIN_FOCUS_PCT:
                return None, (f"expressed by {ex['max_pct_focus']:.1f}% of {ex['top_focus_cell_type']} "
                              f"(< {MIN_FOCUS_PCT:.0f}% focus-cell rule)")
            row.update(highest_phase=np.nan, genetic_score=gs, score=gs + s_de + s_ex)
            row["reason"] = (f"IBD genetic risk gene (Open Targets genetic association {gs:.2f}); DE score "
                             f"{de_score:.2f}; expr: {ex['top_focus_cell_type']} {ex['max_pct_focus']:.0f}%")
        row["v2_score"] = row["score"] + bonus
        return row, ""


# ---------- build ----------

def build(ov: pd.DataFrame, evd: Evidence, log: list) -> pd.DataFrame:
    ev = pd.read_csv(EVIDENCE, index_col="gene").drop(columns=["rank", "v3_rank", "rank_change"])
    gen = evd.gen.genetic_score

    adds = ov[ov.action == "add"]
    # Re-add: a gene that an earlier stage dropped may be added again in a later stage. Its evidence row is
    # replaced by a fresh score for the new kind (with that kind's checks), and the earlier drop is superseded.
    st = {s: i for i, s in enumerate(STAGES)}
    drops = ov[ov.action == "drop"]
    readd_stage = {}
    for r in adds.itertuples():
        if r.gene in ev.index:
            earlier = drops[(drops.gene == r.gene) & (drops.stage.map(st) < st[r.stage])]
            assert len(earlier), f"add {r.gene}: already in the list"
            readd_stage[r.gene] = r.stage
    ev = ev.drop(index=list(readd_stage))
    failed, new = set(), {}
    for r in adds.itertuples():
        assert r.value in KINDS, f"add {r.gene}: value must be one of {KINDS}, got {r.value!r}"
        assert r.gene not in ev.index, f"add {r.gene}: already in the list"
        row, why = evd.score_added(r.gene, r.value)
        if row is None:
            failed.add(r.gene)
            log.append(f"ADD FAILED  {r.gene}: {why}")
            continue
        new[r.gene] = {k: v for k, v in row.items() if k != "genetic_score"}
        log.append(f"added       {r.gene} ({r.value}): score {row['score']:.3f} + bonus {row['model_bonus']} "
                   f"-- {row['reason']}")
    if new:
        ev = pd.concat([ev, pd.DataFrame.from_dict(new, orient="index")])

    for r in ov[ov.action == "drop"].itertuples():
        if r.gene in readd_stage and st[r.stage] < st[readd_stage[r.gene]]:
            log.append(f"superseded  {r.gene}: dropped in {r.stage}, re-added in {readd_stage[r.gene]}")
            continue
        if r.value and r.value in failed:
            log.append(f"KEPT        {r.gene}: its replacement {r.value} failed")
            continue
        assert r.gene in ev.index, f"drop {r.gene}: not in the list"
        ev = ev.drop(index=r.gene)
        log.append(f"dropped     {r.gene}: {r.reason}")

    pins = ov[ov.action == "pin_rank"].astype({"value": int}).sort_values("value")
    assert pins.value.tolist() == list(range(1, len(pins) + 1)), "pin_rank values must be 1..N"
    pinned = pins.gene.tolist()
    block = sorted(ov.loc[ov.action == "genetic_block", "gene"], key=lambda g: -gen.get(g, 0))
    for g in pinned + block:
        assert g in ev.index, f"{g} in overrides.csv but not in the list"

    rest = ev.drop(index=pinned + block).copy()
    rest["sort_score"] = rest.score.fillna(0) + rest.model_bonus.fillna(0)
    rest["clin"] = rest.kind.eq("clinical")
    rest = rest.sort_values(["clin", "sort_score"], ascending=[False, False], kind="stable")
    app = ov[(ov.action == "append_tier") & ov.gene.isin(rest.index)]
    for r in app.itertuples():
        assert rest.loc[r.gene, "clin"], f"append_tier {r.gene}: not a clinical target"
    appended = [g for g in rest.index if g in set(app.gene)]  # already in score order
    clin = [g for g in rest.index[rest.clin] if g not in appended]
    nonclin = rest.index[~rest.clin].tolist()

    order = pinned + block + clin + appended + nonclin
    tiers = (pins.tier.tolist() + [GENETIC_TIER] * len(block) + ["other trial targets"] * len(clin)
             + app.set_index("gene").tier.reindex(appended).tolist() + ["non-clinical"] * len(nonclin))
    out = ev.loc[order].copy()
    out.insert(0, "rank", range(1, len(order) + 1))
    out.insert(1, "tier", tiers)
    out.insert(2, "genetic_score", gen.reindex(order).where(out.kind == "genetic_risk").round(4))
    out.index.name = "gene"
    return out


def check(out: pd.DataFrame, ov: pd.DataFrame, evd: Evidence, frozen: list[str],
          prev: tuple[str, list[str], int] | None = None) -> list[str]:
    """List checks; raises on failure. Returns report lines."""
    rep = []
    assert len(out) == 100, f"{len(out)} rows"
    assert out["rank"].tolist() == list(range(1, 101)), "ranks are not 1-100"
    assert out.index.is_unique, f"duplicates: {out.index[out.index.duplicated()].tolist()}"
    assert out.index[:N_FROZEN_TOP].tolist() == frozen[:N_FROZEN_TOP], "ranks 1-25 differ from v4b"
    order = {s: i for i, s in enumerate(STAGES)}
    keeps = ov[ov.action == "keep"]
    drops = ov[ov.action == "drop"]
    overridden = [r.gene for r in keeps.itertuples()
                  if any(order[d.stage] > order[r.stage] for d in drops[drops.gene == r.gene].itertuples())]
    keep = [g for g in keeps.gene if g not in overridden]
    missing = [g for g in keep if g not in out.index]
    assert not missing, f"keep genes missing: {missing}"
    rep += ["100 rows: OK", "ranks 1-100: OK", "no duplicates: OK", f"ranks 1-{N_FROZEN_TOP} identical to v4b: OK",
            f"kept genes present ({', '.join(keep)}): OK"]
    if overridden:
        rep.append(f"keep rows overridden by a later-stage drop: {', '.join(overridden)}")
    if prev is not None:
        pname, pgenes, n = prev
        assert out.index[:n].tolist() == pgenes[:n], f"ranks 1-{n} differ from {pname}.csv"
        rep.append(f"ranks 1-{n} identical to {pname}.csv: OK")
    lacking = [g for g in out.index if g not in evd.scored.index or pd.isna(evd.scored.loc[g, "max_pct_expressing"])]
    no_atlas = []
    rep.append(f"genes lacking an expression value in clinical_targets_scored.csv: {len(lacking)} -> checked in atlas:")
    for g in lacking:
        ex = evd.expression(g)
        if ex["atlas_symbol"] is None:
            no_atlas.append(g)
            rep.append(f"    {g:8s} NOT IN ATLAS")
            continue
        reason = "NaN in file" if g in evd.scored.index else "not in file"
        rep.append(f"    {g:8s} ({reason}; atlas {ex['atlas_symbol']} via {ex['atlas_match']}): max "
                   f"{ex['max_pct_expressing']:.1f}% {ex['top_cell_type']}; focus {ex['max_pct_focus']:.1f}% "
                   f"{ex['top_focus_cell_type']}")
    assert not no_atlas, f"genes with no atlas expression: {no_atlas}"
    return rep


def main():
    allow_change = "--allow-change" in sys.argv
    stage = sys.argv[sys.argv.index("--stage") + 1] if "--stage" in sys.argv else "final"
    assert stage in OUTPUT, f"--stage must be one of {list(OUTPUT)}"
    ov = pd.read_csv(OVERRIDES, dtype=str, keep_default_na=False)
    assert set(ov.stage) <= set(STAGES), f"unknown stage in overrides.csv: {set(ov.stage) - set(STAGES)}"
    ov = ov[ov.stage.isin(lineage(stage))]
    evd = Evidence()
    frozen = pd.read_csv(FROZEN).gene.tolist()

    # 1. The v4b stage must reproduce the frozen submission exactly.
    base = build(ov[ov.stage == "v4b"], evd, [])
    assert base.index.tolist() == frozen, "v4b-stage overrides no longer reproduce top100_v4b.csv"
    print(f"v4b stage ({(ov.stage == 'v4b').sum()} override rows) reproduces {FROZEN.name} exactly: True")

    # 2. Full build with every override.
    log = []
    out = build(ov, evd, log)
    same = out.index.tolist() == frozen
    if not same and not allow_change:
        diff = [(i + 1, a, b) for i, (a, b) in enumerate(zip(out.index, frozen)) if a != b]
        raise SystemExit(f"Output differs from {FROZEN.name} at {len(diff)} ranks, first: {diff[:5]}.\n"
                         "Edit results/overrides.csv on purpose, then rerun with --allow-change.")

    v4b_rank = pd.Series(range(1, 101), index=frozen)
    out.insert(1, "v4b_rank", v4b_rank.reindex(out.index))
    out.insert(2, "rank_change", out.v4b_rank - out["rank"])
    for g in out.index:  # expression columns for every gene, from the atlas
        for k, v in evd.expression(g).items():
            if k not in out.columns:
                out[k] = None
            out.loc[g, k] = v
    last = ov[ov.action.isin(["pin_rank", "genetic_block", "add"])].drop_duplicates("gene", keep="last")
    out["override"] = last.set_index("gene").reason.reindex(out.index)
    cols = ["rank", "v4b_rank", "rank_change", "tier", "kind", "genetic_score", "score", "model_bonus", "v2_score",
            "convergent", "best_cell_type", "highest_phase", "max_pct_expressing", "top_cell_type", "max_pct_focus",
            "top_focus_cell_type", "atlas_symbol", "atlas_match", "reason", "override"]
    out = out[cols]
    prev = None
    if stage in PREVIOUS:  # compare with the previous stage's saved list
        pstage, n = PREVIOUS[stage]
        pgenes = pd.read_csv(RESULTS / f"{OUTPUT[pstage]}.csv").gene.tolist()
        prev = (OUTPUT[pstage], pgenes, n)
        out.insert(3, f"{pstage}_rank", pd.Series(range(1, 101), index=pgenes).reindex(out.index))
        out.insert(4, f"rank_change_vs_{pstage}", out[f"{pstage}_rank"] - out["rank"])

    rep = check(out, ov, evd, frozen, prev)
    name = OUTPUT[stage]
    out[["rank"]].reset_index()[["rank", "gene"]].to_csv(RESULTS / f"{name}.csv", index=False)
    out.to_csv(RESULTS / f"{name}_details.csv", float_format="%.4g")
    print(f"wrote results/{name}.csv and results/{name}_details.csv (stage {stage})")

    print(f"full build: {len(out)} genes; matches {FROZEN.name}: {same}")
    print("\nOverride changes on top of v4b:" if log else "\nNo changes on top of v4b.")
    for line in log:
        print("  " + line)
    moved = out[out.rank_change.fillna(1) != 0]
    if len(moved):
        print("\nGenes that enter or change rank vs v4b:")
        print(moved[["rank", "v4b_rank", "tier", "kind", "score", "model_bonus"]].to_string())
    if prev is not None:
        pname, pgenes, _ = prev
        moved = out[out[f"rank_change_vs_{pstage}"].fillna(1) != 0]
        print(f"\nGenes that enter or change rank vs {pname}.csv:")
        print(moved[["rank", f"{pstage}_rank", "tier", "kind", "score", "model_bonus"]].to_string())
        print(f"Leave vs {pname}.csv:", ", ".join(g for g in pgenes if g not in out.index))
    print("\nTiers:")
    for t, grp in out.groupby("tier", sort=False):
        print(f"  {t:20s} ranks {grp['rank'].min():3d}-{grp['rank'].max():3d}  ({len(grp)})")
    print("\nChecks:")
    for line in rep:
        print("  " + line)


if __name__ == "__main__":
    main()
