"""Regenerate the submitted top 100 (final_e) from evidence, an admission list and two ordering rules.

Inputs:
  results/top100_v4_details.csv     score, model_bonus and kind of the 100 v4 genes (the base pool)
  results/overrides.csv             admission decisions only: which genes enter (add) or leave (drop) the
                                    candidate pool, one row each with a reason and a source. No placements.
  Evidence tables, used to score added genes and to check expression:
  results/replicated_hits.csv       replicated DE (Discovery + Replication)
  data/atlas_expression_by_label.h5ad   % cells expressing per atlas label
  results/perturbation_scores.csv   in-silico knockout screen (convergent rule as build_v2.py)
  results/ot_genetic_association_v2.csv  Open Targets genetic association (CD or IBD)
  results/clinical_trials_final.csv, clinical_targets_v3_additions.csv, clinical_targets.csv
                                    trial evidence (highest phase) for added clinical genes; mechanisms

overrides.csv columns: gene, action, value, reason, source
  drop   remove a base gene from the pool
  add    value = kind: "clinical" (needs a verified IBD trial) or "genetic_risk" (no drug; needs Open Targets
         genetic association > MIN_GENETIC and >= MIN_FOCUS_PCT % of a focus cell type). A failed add stops the build.
  The provenance of these decisions (the staged v4b -> final_d history) is in results/overrides_staged_history.csv.

Added genes are scored with the same formula as every other gene:
  clinical:      phase weight + 2 x min(DE score, 20)/20 + min(max % expressing / 10, 1)
  genetic_risk:  genetic association + 2 x min(DE score, 20)/20 + min(max % expressing / 10, 1)
  plus the knockout bonus (0.75) when the knockout is a convergent hit (build_v2.model_evidence).

Order, two rules and nothing else (sort key = score + knockout bonus; ties keep the evidence file's order):
  (a) Approved and Phase 3 clinical targets whose mechanism is one of MECHANISM_ORDER, grouped by mechanism in
      that order, by sort key within each group. A gene's mechanism is matched from the FIRST mechanism listed
      for it in clinical_targets.csv.
  (b) The GENETIC_BLOCK_N drugless genetic-risk genes with the highest Open Targets genetic association.
  (c) Everything else by sort key, clinical before non-clinical.

Writes results/top100_final_e.csv and results/top100_final_e_details.csv.
Usage: python src/build_final.py
"""

import re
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
PREVIOUS = RESULTS / "top100_final_d.csv"   # for the side-by-side comparison only
ATLAS = ROOT / "data" / "atlas_expression_by_label.h5ad"
TRIAL_FILES = [RESULTS / "clinical_trials_final.csv", RESULTS / "clinical_targets_v3_additions.csv",
               RESULTS / "clinical_targets.csv"]
PHASE_WEIGHT = {"Approved": 9, "Phase 3": 5, "Phase 2/3": 4.5, "Phase 2": 4, "Phase 1/2": 3.5, "Phase 1": 3}
MIN_GENETIC = 0.5
MIN_FOCUS_PCT = v1.MIN_FOCUS_PCT   # 10 %
KINDS = {"clinical", "genetic_risk"}
OUTPUT = "top100_final_e"

# Rule (a): approved and Phase 3 IBD mechanisms in their established order of clinical use. Each pattern is
# matched (case-insensitive) against the first mechanism listed for the gene in clinical_targets.csv.
MECHANISM_ORDER = [
    ("anti-TNF", r"\bTNF\b"),
    ("IL-23/IL-12", r"interleukin-23|interleukin-12|\bIL-23\b|\bIL-12\b"),
    ("TL1A", r"\bTL1A\b"),
    ("JAK", r"\bJAK|janus kinase"),
    ("integrin", r"\bintegrin\b"),
    ("S1P", r"\bS1P|sphingosine 1-phosphate"),
    ("corticosteroid", r"glucocorticoid receptor"),
    ("5-ASA", r"cyclooxygenase|arachidonate 5-lipoxygenase|peroxisome proliferator-activated receptor gamma"),
    ("antimetabolite", r"\(IMPDH\)|amidophosphoribosyltransferase|dihydrofolate reductase"),
]
RULE_A_PHASES = {"Approved", "Phase 3"}
GENETIC_BLOCK_N = 5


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

def first_mechanism(g, ct: pd.DataFrame):
    """Rule (a) group of a gene, from the first mechanism listed for it in clinical_targets.csv."""
    if g not in ct.index:
        return None, None
    first = str(ct.loc[g, "mechanism"]).split(";")[0].strip()
    for name, pat in MECHANISM_ORDER:
        if re.search(pat, first, flags=re.I):
            return name, first
    return None, first


def build(ov: pd.DataFrame, evd: Evidence, log: list) -> pd.DataFrame:
    ev = pd.read_csv(EVIDENCE, index_col="gene").drop(columns=["rank", "v3_rank", "rank_change"])
    gen = evd.gen.genetic_score

    for r in ov[ov.action == "drop"].itertuples():
        assert r.gene in ev.index, f"drop {r.gene}: not in the base pool"
        ev = ev.drop(index=r.gene)
        log.append(f"dropped     {r.gene}: {r.reason}")
    new = {}
    for r in ov[ov.action == "add"].itertuples():
        assert r.value in KINDS, f"add {r.gene}: value must be one of {KINDS}, got {r.value!r}"
        assert r.gene not in ev.index and r.gene not in new, f"add {r.gene}: already in the pool"
        row, why = evd.score_added(r.gene, r.value)
        assert row is not None, f"add {r.gene} fails its admission check: {why}"
        new[r.gene] = {k: v for k, v in row.items() if k != "genetic_score"}
        log.append(f"added       {r.gene} ({r.value}): score {row['score']:.3f} + bonus {row['model_bonus']} "
                   f"-- {row['reason']}")
    if new:
        ev = pd.concat([ev, pd.DataFrame.from_dict(new, orient="index")])

    ev["sort_score"] = ev.score.fillna(0) + ev.model_bonus.fillna(0)
    ev["clin"] = ev.kind.eq("clinical")
    ct = pd.read_csv(RESULTS / "clinical_targets.csv").set_index("gene_symbol")
    mech = {g: first_mechanism(g, ct) for g in ev.index}
    ev["first_mechanism"] = [mech[g][1] for g in ev.index]

    # (a) approved / Phase 3 mechanisms in MECHANISM_ORDER, by score within each
    rule_a, rule_of = [], {}
    for name, _ in MECHANISM_ORDER:
        in_grp = ev.clin & ev.highest_phase.isin(RULE_A_PHASES) & pd.Series(
            [mech[g][0] == name for g in ev.index], index=ev.index)
        grp = ev[in_grp].sort_values("sort_score", ascending=False, kind="stable").index.tolist()
        rule_a += grp
        rule_of.update({g: f"a: {name}" for g in grp})
    # (b) drugless genetic-risk genes with the strongest Open Targets genetic association
    gr = [g for g in ev.index[ev.kind.eq("genetic_risk")] if g not in rule_a]
    block = sorted(gr, key=lambda g: -gen.get(g, 0))[:GENETIC_BLOCK_N]   # sorted() is stable
    rule_of.update({g: "b: genetic block" for g in block})
    # (c) everything else by score, clinical first
    rest = ev.drop(index=rule_a + block).sort_values(["clin", "sort_score"], ascending=[False, False], kind="stable")
    rule_of.update({g: ("c: clinical" if rest.loc[g, "clin"] else "c: non-clinical") for g in rest.index})

    order = rule_a + block + rest.index.tolist()
    out = ev.loc[order].drop(columns=["sort_score", "clin"]).copy()
    out.insert(0, "rank", range(1, len(order) + 1))
    out.insert(1, "rule", [rule_of[g] for g in order])
    out.insert(2, "genetic_score", gen.reindex(order).where(out.kind == "genetic_risk").round(4))
    out.index.name = "gene"
    return out


def check(out: pd.DataFrame, ov: pd.DataFrame, evd: Evidence) -> list[str]:
    """List checks; raises on failure. Returns report lines."""
    rep = []
    assert set(ov.action) <= {"add", "drop"}, f"overrides.csv must hold only add and drop rows: {set(ov.action)}"
    assert ov.gene.is_unique, "a gene appears twice in overrides.csv"
    assert len(out) == 100, f"{len(out)} rows"
    assert out["rank"].tolist() == list(range(1, 101)), "ranks are not 1-100"
    assert out.index.is_unique, f"duplicates: {out.index[out.index.duplicated()].tolist()}"
    rep += [f"overrides.csv: {len(ov)} rows, add and drop only: OK", "100 rows: OK", "ranks 1-100: OK",
            "no duplicates: OK"]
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
    ov = pd.read_csv(OVERRIDES, dtype=str, keep_default_na=False)
    assert list(ov.columns) == ["gene", "action", "value", "reason", "source"], f"columns: {list(ov.columns)}"
    evd = Evidence()
    log = []
    out = build(ov, evd, log)

    for g in out.index:  # expression columns for every gene, from the atlas
        for k, v in evd.expression(g).items():
            if k not in out.columns:
                out[k] = None
            out.loc[g, k] = v
    out["admission"] = ov[ov.action == "add"].set_index("gene").reason.reindex(out.index)
    prev = pd.read_csv(PREVIOUS).gene.tolist()
    out.insert(1, "final_d_rank", pd.Series(range(1, 101), index=prev).reindex(out.index))
    out.insert(2, "rank_change_vs_final_d", out.final_d_rank - out["rank"])
    cols = ["rank", "final_d_rank", "rank_change_vs_final_d", "rule", "kind", "genetic_score", "score", "model_bonus",
            "v2_score", "convergent", "best_cell_type", "highest_phase", "first_mechanism", "max_pct_expressing",
            "top_cell_type", "max_pct_focus", "top_focus_cell_type", "atlas_symbol", "atlas_match", "reason",
            "admission"]
    out = out[cols]

    rep = check(out, ov, evd)
    out[["rank"]].reset_index()[["rank", "gene"]].to_csv(RESULTS / f"{OUTPUT}.csv", index=False)
    out.to_csv(RESULTS / f"{OUTPUT}_details.csv", float_format="%.4g")
    print(f"wrote results/{OUTPUT}.csv and results/{OUTPUT}_details.csv")
    print(f"admission rows in overrides.csv: {len(ov)} ({(ov.action == 'add').sum()} add, "
          f"{(ov.action == 'drop').sum()} drop)")
    for line in log:
        print("  " + line)

    print("\nTop 30, final_d vs final_e:")
    print(f"  {'rank':>4}  {'final_d':10s} {'final_e':10s} rule")
    for i in range(30):
        g = out.index[i]
        print(f"  {i + 1:4d}  {prev[i]:10s} {g:10s} {out.loc[g, 'rule']}")
    blk = out[out.rule == "b: genetic block"]
    print("\nGenetic block:", ", ".join(f"{g} ({s:.3f}, rank {r})"
                                       for g, s, r in zip(blk.index, blk.genetic_score, blk["rank"])))
    print("Same 100 genes as final_d:", set(out.index) == set(prev))
    print("\nRules:")
    for t, grp in out.groupby("rule", sort=False):
        print(f"  {t:20s} ranks {grp['rank'].min():3d}-{grp['rank'].max():3d}  ({len(grp)})")
    print("\nChecks:")
    for line in rep:
        print("  " + line)


if __name__ == "__main__":
    main()
