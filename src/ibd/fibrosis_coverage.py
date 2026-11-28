"""Fibrosis / stricturing Crohn's disease coverage of the target list.

1. Clinical targets: drug trials registered on ClinicalTrials.gov in stricturing, stenosing or
   fibrostenotic Crohn's disease (searched 2026-11-28), mapped to gene targets, joined to
   clinical_targets.csv, top100_v2 and fibroblast expression / DE.
2. Replicated fibroblast DE genes (main analysis, not excluded) that sit in a fibrosis
   pathway: TGF-beta, IL-11/OSM (IL-6-type cytokines) or collagen / ECM remodelling.

Writes results/fibrosis_clinical_targets.csv and results/fibrosis_fibroblast_de.csv.
Usage: python -m ibd.fibrosis_coverage
"""

import anndata as ad
import pandas as pd

from ibd.config import RESULTS, ROOT

GMT = ROOT / "data" / "genesets"

# gene -> (drug, mechanism, trial(s) in stricturing/fibrostenotic CD, highest phase there)
FIBROSIS_TRIALS = [
    ("TGFBR1", "ontunisertib (AGMB-129)", "gut-restricted ALK5 inhibitor",
     "NCT05843578 (Ph2a, completed); NCT07683325 (Ph2b, recruiting)", "Phase 2b"),
    ("ROCK1", "RXC008", "gut-restricted pan-ROCK inhibitor", "NCT07832435 (Ph2, not yet recruiting)", "Phase 2"),
    ("ROCK2", "RXC008", "gut-restricted pan-ROCK inhibitor", "NCT07832435 (Ph2, not yet recruiting)", "Phase 2"),
    ("IL36R", "spesolimab", "anti-IL-36R antibody", "NCT05013385 (Ph2a, terminated, n=5)", "Phase 2a"),
    ("PDE4B", "PALI-2108", "colon-targeted PDE4 inhibitor prodrug",
     "NCT07428096 (Ph1b fibrostenotic CD cohort)", "Phase 1b"),
    ("PDE4D", "PALI-2108", "colon-targeted PDE4 inhibitor prodrug",
     "NCT07428096 (Ph1b fibrostenotic CD cohort)", "Phase 1b"),
    ("HMGCR", "rosuvastatin", "HMG-CoA reductase inhibitor", "NCT06538649 (early Ph1, recruiting)", "Early Phase 1"),
    ("MTOR", "sirolimus (rapamycin)", "mTOR inhibitor via FKBP12", "NCT02675153 (phase NA, unknown status)", "NA"),
    ("FKBP1A", "sirolimus (rapamycin)", "mTOR inhibitor via FKBP12", "NCT02675153 (phase NA, unknown status)", "NA"),
    ("IL23A", "risankizumab / mirikizumab", "anti-IL-23 p19",
     "NCT07177118 (Ph3 fibrostenotic, not yet recruiting); NCT06997965 (Ph4 inflammatory strictures)", "Phase 3/4"),
    ("IL12B", "ustekinumab", "anti-IL-12/23 p40", "NCT07177118 (comparator arm)", "Phase 3"),
    ("TNF", "adalimumab / infliximab", "anti-TNF",
     "NCT03220841 (STRIDENT, Ph4); NCT01986127 (intralesional, Ph3, terminated); NCT05584228", "Phase 3/4"),
]

PATHWAYS = {
    "TGF-beta": ["Signaling By TGF-beta Receptor Complex", "TGF-beta Receptor Signaling Activates SMADs",
                 "Signaling By TGFB Family Members", "Transforming Growth Factor Beta Receptor Signaling Pathway",
                 "Cellular Response To Transforming Growth Factor Beta Stimulus",
                 "Regulation Of Transforming Growth Factor Beta Receptor Signaling Pathway"],
    "IL-11/OSM": ["IL-6-type Cytokine Receptor Ligand Interactions"],
    "collagen/ECM remodelling": ["Collagen Formation", "Collagen Degradation", "Degradation Of Extracellular Matrix",
                                 "Collagen Biosynthesis And Modifying Enzymes", "Collagen Fibril Organization",
                                 "Extracellular Matrix Disassembly"],
}
# The Reactome IL-6-type set has the receptors and IL11 but not OSM itself.
# Atlas symbols that differ from the drug-target symbol.
ALIAS = {"IL36R": "IL1RL2"}
EXTRA = {"IL-11/OSM": {"OSM", "IL11", "IL11RA", "OSMR", "IL6ST", "LIFR"}}


def read_gmt():
    sets = {}
    for f in ("Reactome_2022.gmt", "GO_Biological_Process_2023.gmt"):
        for line in (GMT / f).read_text().splitlines():
            name, _, *genes = line.split("\t")
            base = name.rsplit(" R-HSA-", 1)[0].rsplit(" (GO:", 1)[0]
            sets[base] = set(genes)
    return sets


def main():
    sets = read_gmt()
    members = {}
    for cat, names in PATHWAYS.items():
        missing = [n for n in names if n not in sets]
        assert not missing, missing
        g = set().union(*(sets[n] for n in names)) | EXTRA.get(cat, set())
        for x in g:
            members.setdefault(x, []).append(cat)

    clin = pd.read_csv(RESULTS / "clinical_targets.csv").set_index("gene_symbol")
    top = pd.read_csv(RESULTS / "top100_v2.csv").set_index("gene")["rank"]
    rep = pd.read_csv(RESULTS / "replicated_hits.csv")
    fib = rep[(rep.group == "Fibroblasts") & (rep.analysis == "main") & ~rep.excluded]
    expr = ad.read_h5ad(ROOT / "data" / "atlas_expression_by_label.h5ad")
    pct = pd.DataFrame(expr.layers["pct_expressing"], index=expr.obs_names, columns=expr.var_names)
    ko = pd.read_csv(RESULTS / "perturbation_scores.csv")
    ko = ko[ko.cell_type == "Fibroblasts"].set_index("gene")

    def fib_de(g):
        d = fib[fib.gene == g]
        return "; ".join(f"{r.contrast} {r.direction} log2FC {r.lfc_disc:.2f}/{r.lfc_rep:.2f} (z {r.z:.1f})"
                         for r in d.itertuples())

    rows = []
    for g, drug, moa, trials, phase in FIBROSIS_TRIALS:
        a = ALIAS.get(g, g)
        rows.append(dict(
            gene=g, drug=drug, mechanism=moa, fibrosis_trials=trials, fibrosis_phase=phase,
            in_clinical_targets=g in clin.index,
            clinical_highest_phase=clin.highest_phase.get(g, ""),
            top100_v2_rank=top.get(g, pd.NA),
            atlas_symbol=a,
            pct_fibroblasts=round(float(pct.loc["Fibroblasts", a]), 1),
            top_label=pct[a].idxmax(), pct_top_label=round(float(pct[a].max()), 1),
            fibroblast_DE=fib_de(a),
            fibrosis_pathways="; ".join(members.get(g, [])),
        ))
    ct = pd.DataFrame(rows)
    ct.to_csv(RESULTS / "fibrosis_clinical_targets.csv", index=False)

    de = fib[fib.gene.isin(members)].copy()
    de["pathways"] = de.gene.map(lambda g: "; ".join(members[g]))
    de["in_clinical_targets"] = de.gene.isin(clin.index)
    de["clinical_phase"] = de.gene.map(clin.highest_phase).fillna("")
    de["clinical_drugs"] = de.gene.map(clin.drugs).fillna("").str.slice(0, 80)
    de["top100_v2_rank"] = de.gene.map(top)
    de["pct_fibroblasts"] = de.gene.map(lambda g: round(float(pct.loc["Fibroblasts", g]), 1))
    de["top_label"] = de.gene.map(lambda g: pct[g].idxmax())
    de["ko_null_pct_binned_gf"] = de.gene.map(ko.null_percentile_binned)
    de = de.sort_values("z", ascending=False)
    cols = ["gene", "contrast", "direction", "lfc_disc", "lfc_rep", "z", "padj_disc", "fdr_rep", "robust_no_chipb",
            "pathways", "in_clinical_targets", "clinical_phase", "clinical_drugs", "top100_v2_rank",
            "pct_fibroblasts", "top_label", "ko_null_pct_binned_gf"]
    de[cols].to_csv(RESULTS / "fibrosis_fibroblast_de.csv", index=False)

    with pd.option_context("display.width", 250, "display.max_colwidth", 70):
        print(ct.drop(columns=["mechanism"]).to_string(index=False))
        print(f"\n{de.gene.nunique()} replicated fibroblast DE genes in fibrosis pathways "
              f"(of {fib.gene.nunique()} replicated fibroblast DE genes)")
        print(de[cols].drop(columns=["padj_disc", "fdr_rep", "clinical_drugs"]).to_string(index=False))


if __name__ == "__main__":
    main()
