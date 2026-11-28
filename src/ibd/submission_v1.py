"""First submission: rank clinical targets and disease-DE genes into results/top100_v1.csv.

DE evidence per gene (rebalanced):
    de_score = sum of Stouffer z over replicated primary hits
               (CD_inflamed vs Healthy, CD_inflamed vs CD_uninflamed; Fibroblasts, Macrophages CD163-lo/-hi/ITGA4+)
             + PAIRED_WEIGHT x z of the paired inflammatory-myeloid vs resident-macrophage hit (secondary).
Clinical targets (results/clinical_targets.csv, min_genes_in_mechanism <= 6, artefacts removed):
    score = phase weight (the file's phase_rank: Approved 9 ... Phase 1 3) + data support (0-3)
    data support = 2 x min(de_score, DE_CAP) / DE_CAP          (replicated DE in focus cells)
                 + min(max % expressing over all 57 labels / 10, 1)  (expressed somewhere in the tissue;
                   lymphocyte-acting targets are scored on lymphocytes, not on focus cells)
Disease-DE genes (not clinical targets, at least one primary hit), chosen by de_score:
    N_DE_FAVOURED slots for cytokines, receptors and signalling genes, the rest for the strongest of any class;
    score = data support as above (no phase weight).
Top N_CLINICAL clinical targets and top N_DE disease-DE genes form the base selection. Then:
  - IL17A/IL17RA/IL17F are excluded (anti-IL-17 worsened Crohn's) and interferon effector genes leave the DE block;
  - PRIORITY_ADDS clinical targets and IBD genetic risk genes (Open Targets genetic association, expressed in
    >= MIN_FOCUS_PCT % of a focus cell type; score = data support + genetic association) take the freed slots,
    displacing the weakest Phase 2/3 clinical targets with no replicated DE;
  - Approved targets are ordered by clinical centrality (APPROVED_ORDER), the rest by score.
Also writes results/excluded_genes.csv and results/top100_v1_swaps.csv.
Writes results/top100_v1.csv (rank, gene), results/top100_v1_details.csv,
results/clinical_targets_scored.csv, results/clinical_targets_removed.csv, results/pathway_coverage_v1.csv.
Usage: python src/ibd/submission_v1.py
"""

import re

import anndata as ad
import numpy as np
import pandas as pd

from config import RESULTS, ROOT

PRIMARY_CONTRASTS = {"CD_inflamed_vs_Healthy", "CD_inflamed_vs_CD_uninflamed"}
PAIRED_WEIGHT = 0.3
DE_CAP = 20.0
EXPR_FULL_PCT = 10.0
MAX_MECHANISM_GENES = 6
N_CLINICAL, N_DE = 75, 25
CONTRAINDICATED = {g: "anti-IL-17 worsened Crohn's disease in trials (secukinumab, brodalumab)"
                   for g in ["IL17A", "IL17RA", "IL17F"]}
# Interferon-induced effector genes (not drug targets or receptors); removed from the DE block.
IFN_EFFECTOR_RE = (r"^(GBP\d|LAP3|WARS1?|VAMP5|NLRC5|IFIT\d|IFITM\d|IFI\d+|IFI44L|ISG\d+|MX\d|OAS\d|OASL|"
                   r"PSMB(8|9|10)|PSME\d|UBE2L6|PARP(9|14)|DTX3L|TAP\d|TAPBP|SAMD9L?|EPSTI1|XAF1|BST2|RSAD2|"
                   r"HERC\d|USP18|TRIM22|APOL\d|SECTM1|TYMP|IDO1)$")
PRIORITY_ADDS = ["OSM", "IL6", "CXCL10", "CXCR2", "MAP3K8", "RIPK1", "NLRP3"]
# Open Targets genetic association to Crohn's disease or IBD: results/ot_genetic_association.csv.
GENETIC_CANDIDATES = ["NOD2", "ATG16L1", "IRGM", "LRRK2", "CARD9", "PTPN22", "IL23R", "TNFSF15"]
MIN_FOCUS_PCT = 10.0  # % of cells expressing in at least one focus cell type
WEAK_PHASES = {"Phase 2", "Phase 2/3", "Phase 3"}
APPROVED_ORDER = [
    ["TNF", "IL23A", "IL12B", "JAK1", "ITGA4", "ITGB7", "S1PR1"],
    ["TYK2", "JAK2", "JAK3", "IL12A", "S1PR5", "S1PR4", "NR3C1"],
    ["PTGS2", "PPARG", "ALOX5", "PTGS1", "IMPDH2", "IMPDH1", "PPAT", "ITGB1"],
]
N_DE_FAVOURED = 20  # of the N_DE slots, reserved for cytokines, receptors and signalling genes

# Kept by the mechanism-size filter but unrelated to IBD mechanism: symptom, comorbidity or
# off-target annotations of the trial drug.
ARTEFACTS = {
    "ATP4A": "proton pump (gastric acid)", "ATP4B": "proton pump (gastric acid)",
    "MC2R": "ACTH receptor; acts through adrenal steroids, already covered by NR3C1",
    **{g: "thalidomide/lenalidomide E3 ligase machinery" for g in ["CRBN", "CUL4A", "DDB1", "RBX1"]},
    "GPD2": "mitochondrial enzyme (metformin)",
    **{g: "ion-channel subunit (topiramate)" for g in
       ["GRIA1", "GRIA2", "GRIA3", "GRIA4", "GRIK1", "GRIK2", "GRIK3", "GRIK4", "GRIK5"]},
    "TRPV1": "ion channel (acetaminophen analgesia)", "FAAH": "analgesia (acetaminophen)",
    "CA2": "carbonic anhydrase (topiramate)", "CA4": "carbonic anhydrase (topiramate)",
    **{g: "monoamine transporter (antidepressant)" for g in ["SLC6A2", "SLC6A3", "SLC6A4"]},
    **{g: "neurotransmitter receptor (mirtazapine)" for g in ["HTR2A", "HTR2C", "ADRA2A", "ADRA2B", "ADRA2C"]},
    "HRH1": "antihistamine", "HRH2": "H2 blocker (gastric acid)",
    **{g: "opioid receptor (low-dose naltrexone; proposed IBD effect is not via mucosal opioid receptors)"
       for g in ["OPRD1", "OPRK1", "OPRM1"]},
    "CNR1": "cannabinoid, symptom relief", "CNR2": "cannabinoid, abdominal pain (olorinab)",
    "HMGCR": "statin (metabolic)", "SLC5A2": "SGLT2 inhibitor (metabolic)",
    "GIPR": "tirzepatide (metabolic)", "GLP1R": "tirzepatide (metabolic)", "PPARA": "fenofibrate (metabolic)",
    "FDPS": "bisphosphonate (bone)", "TNFSF11": "denosumab (bone)", "GHR": "growth hormone (growth)",
    "REN": "renin inhibitor (blood pressure)", "MTNR1A": "melatonin", "MTNR1B": "melatonin",
    "TPH1": "telotristat (serotonin-driven diarrhoea)", "TPH2": "telotristat (serotonin-driven diarrhoea)",
    "NR3C2": "mineralocorticoid receptor (vamorolone off-target)",
    "XDH": "allopurinol (thiopurine dose optimisation, not a disease mechanism)",
    "EPCAM": "epithelial cancer antibody (adecatumumab)",
}

FAVOURED_CLASS = [
    ("cytokine/chemokine", r"^(IL\d+[A-Z]?|CXCL\d+|CCL\d+|CX3CL1|TNF|TNFSF\d+|LTA|LTB|CSF\d|OSM|LIF|IFN[A-Z]\d*|TGFB\d|EBI3|SPP1|AREG|EREG|HBEGF|VEGF[A-D]|PDGF[A-D]|WNT\d+[AB]?|INHBA|GDF15|NAMPT)$"),
    ("receptor", r"^(IL\d+R[A-Z0-9]*|IL\d+RA[P]?|CXCR\d|CCR\d+|CX3CR1|TNFRSF\d+[A-Z]?|CSF\dR[AB]?|IFN[A-Z]R\d|TGFBR\d|OSMR|LIFR|IL6ST|TLR\d+|FCGR\d[AB]?|FCER\d[AG]?|NOD\d|PDGFR[AB]|EGFR|ERBB\d|FGFR\d|ITG[AB]\w*|NOTCH\d|TREM\d|TREML\d|SIGLEC\d+|CLEC\d+[A-Z]?|LILR[AB]\d|ADGR\w+|GPR\d+|PTGER\d|PTGIR|S1PR\d|P2R[XY]\d+|KLR\w+|FPR\d|C5AR\d|C3AR1|CD14|CD163|MRC1|MSR1|CD36|OLR1|LDLR|VLDLR|LRP\d+|PLAUR|ACKR\d|EPHA\d|EPHB\d|NRP\d|AXL|MERTK|TYRO3|IGF\dR|INSR|KIT|FLT\d|KDR|MET|RET|ROR\d|FZD\d+|BMPR\w+|ACVR\w+|SLAMF\d|CD40|CD80|CD86|CD274|PDCD1LG2|VSIR|HAVCR\d|LAIR\d|PILR[AB]|SIRPA|CD47)$"),
    ("signalling", r"^(JAK\d|TYK2|STAT\d[AB]?|SOCS\d|CISH|IRF\d|NFKB\d|NFKBI[ABDEZ]|REL[AB]?|IKBK[BEG]|CHUK|TBK1|MAP\dK\d+|MAPK\d+|MAPKAPK\d|DUSP\d+|PIK3\w+|AKT\d|PTEN|MTOR|SMAD\d|TRAF\d|TNFAIP\d|TNIP\d|RIPK\d|IRAK\d|MYD88|TICAM\d|CARD\d+|SYK|BTK|LYN|HCK|FGR|SRC|FYN|PTPN\d+|PTPR\w|PDE\d[A-D]?|CASP\d+|NLRP\d+|NLRC\d|PYCARD|AIM2|SPHK\d|PTGS\d|ALOX\w+|CEBP[ABDEG]|HIF1A|EPAS1|NAMPT|BCL3|ZC3H12A|ZFP36|PLC[BGE]\d|PRKC\w|RAC\d|RHO\w|CDC42|GNA\w+|RGS\d+|ADCY\d|PRKA\w+|CREB\w*|ATF\d|FOS\w*|JUN\w*|EGR\d|KLF\d+|NR4A\d|SPI1|IKZF\d|BATF\d?|TCF7L2|LEF1|CTNNB1|YAP1|WWTR1|TEAD\d|HES\d|HEY\d|STING1|CGAS)$"),
]

PATHWAYS = {
    "TNF": r"^(TNF|TNFRSF1[AB]|LTA|LTB|RIPK\d|MAP3K8|TNFAIP3|TRAF2|TNIP\d|TNFSF4|TNFRSF4)$",
    "IL-23/IL-12": r"^(IL23A|IL12A|IL12B|IL23R|IL12RB\d|EBI3|IL27)$",
    "JAK-STAT": r"^(JAK\d|TYK2|STAT\d[AB]?|SOCS\d|CISH|PIAS\d)$",
    "Integrins/trafficking": r"^(ITG[AB]\w*|MADCAM1|VCAM1|ICAM\d|SELPLG|SEL[EPL]|CCR9|CCL25|GPR15|PECAM1|CD99|JAM\w)$",
    "S1P": r"^(S1PR\d|SPHK\d|SGPL1|SPNS2)$",
    "TL1A": r"^(TNFSF15|TNFRSF25|TNFRSF6B)$",
    "IL-6/OSM": r"^(IL6|IL6R|IL6ST|OSM|OSMR|LIF|LIFR|IL11|IL11RA|CNTF\w*)$",
    "IL-1": r"^(IL1A|IL1B|IL1R\d|IL1RAP|IL1RN|IL18\w*|IL33|IL1RL1|IL36\w*|NLRP3|CASP1|PYCARD|IRAK\d|MYD88)$",
    "Chemokines": r"^(CXCL\d+|CCL\d+|CX3CL1|XCL\d|CXCR\d|CCR\d+|CX3CR1|XCR1|ACKR\d)$",
    "Fibrosis/TGF-beta": r"^(TGFB\d|TGFBR\d|TGFBI|SMAD\d|LTBP\d|THBS\d|COL\d+A\d|FN1|POSTN|CTHRC1|ACTA2|TAGLN|MMP\d+|TIMP\d|LOX\w*|PDGFR[AB]|PDGF[A-D]|SERPINE1|CTGF|CCN\d|SPARC|TWIST\d|SNAI\d|WNT\d+[AB]?|GREM\d|INHBA|FAP|PDPN)$",
}


def gene_class(g: str) -> str | None:
    for name, pat in FAVOURED_CLASS:
        if re.match(pat, g):
            return name
    return None


def de_evidence(hits: pd.DataFrame) -> pd.DataFrame:
    """Per gene: rebalanced DE score, best primary hit, and best paired hit."""
    h = hits.copy()
    primary = h[(h.analysis == "main") & h.contrast.isin(PRIMARY_CONTRASTS)].sort_values("z", ascending=False)
    paired = h[h.analysis == "paired"].sort_values("z", ascending=False)
    p_sum = primary.groupby("gene").z.sum()
    pp = paired.groupby("gene").z.max()
    out = pd.DataFrame({"z_primary_sum": p_sum, "z_paired": pp}).fillna(0.0)
    out["de_score"] = out.z_primary_sum + PAIRED_WEIGHT * out.z_paired
    best = primary.drop_duplicates("gene").set_index("gene")
    out["n_primary_hits"] = primary.groupby("gene").size().reindex(out.index).fillna(0).astype(int)
    out["best_primary"] = (best.group + " " + best.contrast + " " + best.direction + " log2FC "
                           + best.lfc_disc.round(2).astype(str) + "/" + best.lfc_rep.round(2).astype(str)
                           + " (z " + best.z.round(1).astype(str) + ")").reindex(out.index)
    out["primary_groups"] = primary.groupby("gene").group.apply(lambda s: ",".join(sorted(set(s)))).reindex(out.index)
    bp = paired.drop_duplicates("gene").set_index("gene")
    out["paired_hit"] = (bp.direction + " log2FC " + bp.lfc_disc.round(2).astype(str) + "/"
                         + bp.lfc_rep.round(2).astype(str)).reindex(out.index)
    out["robust_no_chipb"] = best.robust_no_chipb.reindex(out.index)
    return out


def expression(genes: list[str]) -> pd.DataFrame:
    e = ad.read_h5ad(ROOT / "data" / "atlas_expression_by_label.h5ad")
    pct = pd.DataFrame(e.layers["pct_expressing"], index=e.obs_names, columns=e.var_names)
    cp = pd.DataFrame(e.layers["mean_cp10k"], index=e.obs_names, columns=e.var_names)
    genes = [g for g in genes if g in pct.columns]
    pct, cp = pct[genes], cp[genes]
    focus = [l for l in pct.index if l.startswith(("Fibroblasts", "Macrophages", "Monocytes"))]
    top = pct.idxmax()
    second = pct.apply(lambda c: c.drop(c.idxmax()).idxmax())
    return pd.DataFrame({
        "max_pct_expressing": pct.max(),
        "top_cell_type": top,
        "top_category": e.obs.category.reindex(top.values).values,
        "second_cell_type": second,
        "max_pct_focus": pct.loc[focus].max(),
        "top_focus_cell_type": pct.loc[focus].idxmax(),
        "mean_cp10k_top": [cp.loc[t, g] for g, t in top.items()],
    })


def data_support(df: pd.DataFrame) -> pd.Series:
    s_de = 2 * np.minimum(df.de_score.fillna(0), DE_CAP) / DE_CAP
    s_ex = np.minimum(df.max_pct_expressing.fillna(0) / EXPR_FULL_PCT, 1.0)
    return s_de, s_ex


def reason(r) -> str:
    parts = []
    if r.kind == "clinical":
        drug = str(r.drugs).split(";")[0].strip()
        parts.append(f"{r.highest_phase} ({drug}; {r.mechanism.split(';')[0].split('[')[0].strip()})")
    elif r.kind == "genetic_risk":
        parts.append(f"IBD genetic risk gene (Open Targets genetic association {r.genetic_score:.2f})")
    else:
        parts.append(f"replicated disease DE, {r.gene_class or 'other'}")
    if isinstance(r.best_primary, str):
        parts.append(f"DE: {r.best_primary}" + (f", +{int(r.n_primary_hits) - 1} more" if r.n_primary_hits > 1 else ""))
    elif isinstance(r.paired_hit, str):
        parts.append(f"DE: only inflammatory vs resident myeloid ({r.paired_hit})")
    else:
        parts.append("no replicated DE")
    parts.append(f"expr: {r.top_cell_type} {r.max_pct_expressing:.0f}%")
    return "; ".join(parts)


def build(write: bool = True, verbose: bool = True) -> dict:
    """Run the v1 scoring. write=False skips every file write (inputs are still read from RESULTS)."""
    out = RESULTS if write else None

    def save(df, name, **kw):
        if out is not None:
            df.to_csv(out / name, **kw)

    hits = pd.read_csv(RESULTS / "replicated_hits.csv")
    hits = hits[~hits.excluded]
    de = de_evidence(hits)

    ct = pd.read_csv(RESULTS / "clinical_targets.csv").set_index("gene_symbol")
    dropped_size = ct[ct.min_genes_in_mechanism > MAX_MECHANISM_GENES]
    ct = ct[ct.min_genes_in_mechanism <= MAX_MECHANISM_GENES]
    removed = ct.loc[ct.index.intersection(list(ARTEFACTS))].assign(reason=lambda d: d.index.map(ARTEFACTS))
    save(removed[["highest_phase", "drugs", "mechanism", "reason"]], "clinical_targets_removed.csv")
    ct = ct.drop(removed.index)

    universe = sorted(set(ct.index) | set(de.index))
    ex = expression(universe)

    clin = ct.join(de, how="left").join(ex, how="left")
    clin["kind"] = "clinical"
    clin["gene_class"] = [gene_class(g) for g in clin.index]
    clin["phase_weight"] = clin.phase_rank
    clin["s_de"], clin["s_expr"] = data_support(clin)
    clin["data_support"] = clin.s_de + clin.s_expr
    clin["score"] = clin.phase_weight + clin.data_support
    clin = clin.sort_values(["score", "n_drugs"], ascending=False)

    cand = de[(de.n_primary_hits > 0)].drop(index=ct.index, errors="ignore")
    cand = cand[cand.primary_groups.notna()].join(ex, how="left")
    cand["kind"] = "disease_DE"
    cand["gene_class"] = [gene_class(g) for g in cand.index]
    cand["s_de"], cand["s_expr"] = data_support(cand)
    cand["data_support"] = cand.s_de + cand.s_expr
    cand["score"] = cand.data_support
    cand = cand.sort_values("de_score", ascending=False)
    cand_pool = cand.copy()
    fav = cand[cand.gene_class.notna()].head(N_DE_FAVOURED)
    rest = cand.drop(fav.index).head(N_DE - len(fav))
    cand = pd.concat([fav, rest])

    # ---- Revision: exclusions, priority additions, genetic risk genes ----
    base = pd.concat([clin.head(N_CLINICAL), cand.head(N_DE)])
    save(base.rename_axis("gene")[["kind"]], "top100_v1_base_selection.csv")
    excl = [dict(gene=g, category="contraindicated", reason=r, in_clinical_list=g in clin.index,
                 was_in_base_top100=g in base.index) for g, r in CONTRAINDICATED.items()]
    ifn = [g for g in base.index if base.loc[g, "kind"] == "disease_DE" and re.match(IFN_EFFECTOR_RE, g)]
    excl += [dict(gene=g, category="interferon_effector",
                  reason="interferon-induced effector gene, not a drug target or receptor",
                  in_clinical_list=False, was_in_base_top100=True) for g in ifn]
    top = base.drop(index=[g for g in list(CONTRAINDICATED) + ifn if g in base.index])
    clin = clin.drop(index=[g for g in CONTRAINDICATED if g in clin.index])

    adds = clin.loc[[g for g in PRIORITY_ADDS if g in clin.index and g not in top.index]].copy()
    gen = pd.read_csv(RESULTS / "ot_genetic_association.csv", index_col="gene")
    gen["genetic_score"] = gen[["crohns_genetic_association", "ibd_genetic_association"]].max(axis=1)
    g_new = [g for g in GENETIC_CANDIDATES if g not in top.index and g not in adds.index]
    gex = expression(g_new)
    g_ok = [g for g in g_new if gex.loc[g, "max_pct_focus"] >= MIN_FOCUS_PCT]
    excl += [dict(gene=g, category="genetic_not_expressed",
                  reason=f"IBD genetic risk gene, but at most {gex.loc[g, 'max_pct_focus']:.1f}% of cells in any "
                         f"focus cell type express it (threshold {MIN_FOCUS_PCT:.0f}%)",
                  in_clinical_list=g in clin.index, was_in_base_top100=False) for g in g_new if g not in g_ok]
    genetic = de.reindex(g_ok).join(gex.loc[g_ok]).join(gen[["genetic_score"]])
    genetic["kind"] = "genetic_risk"
    genetic["gene_class"] = [gene_class(g) for g in genetic.index]
    genetic["de_score"] = genetic.de_score.fillna(0)
    genetic["s_de"], genetic["s_expr"] = data_support(genetic)
    genetic["data_support"] = genetic.s_de + genetic.s_expr
    genetic["score"] = genetic.data_support + genetic.genetic_score

    n_drop = len(top) + len(adds) + len(genetic) - (N_CLINICAL + N_DE)
    weak = top[(top.kind == "clinical") & top.highest_phase.isin(WEAK_PHASES) & (top.s_de == 0)
               & ~top.index.isin(PRIORITY_ADDS)].sort_values("score").head(max(n_drop, 0))
    top = pd.concat([top.drop(index=weak.index), adds, genetic])
    swaps = ([dict(gene=g, change="out", why=e["category"]) for e in excl if e["was_in_base_top100"] for g in [e["gene"]]]
             + [dict(gene=g, change="out", why=f"weakest {top_phase} with no replicated DE")
                for g, top_phase in weak.highest_phase.items()]
             + [dict(gene=g, change="in", why="priority clinical target") for g in adds.index]
             + [dict(gene=g, change="in", why="IBD genetic risk gene expressed in focus cells") for g in genetic.index])
    save(pd.DataFrame(swaps), "top100_v1_swaps.csv", index=False)
    save(pd.DataFrame(excl), "excluded_genes.csv", index=False)

    # Approved tier ordered by clinical centrality; DE breaks ties within a sub-group.
    top["tiebreak"] = top.de_score.fillna(0)
    tier = {g: (i, j) for i, grp in enumerate(APPROVED_ORDER) for j, g in enumerate(grp)}
    top["tier"] = [tier.get(g, (len(APPROVED_ORDER), 0))[0] for g in top.index]
    top["tier_pos"] = [tier.get(g, (0, 0))[1] for g in top.index]
    unordered = top[(top.highest_phase == "Approved") & (top.tier == len(APPROVED_ORDER))].index.tolist()
    if unordered:
        raise ValueError(f"Approved targets missing from APPROVED_ORDER: {unordered}")
    top = top.sort_values(["tier", "tier_pos", "score", "tiebreak"],
                          ascending=[True, True, False, False], kind="stable")
    assert len(top) == N_CLINICAL + N_DE and top.index.is_unique
    top.insert(0, "rank", np.arange(1, len(top) + 1))
    top["reason"] = [reason(r) for r in top.rename_axis("gene").reset_index().itertuples()]
    save(top.rename_axis("gene")[["rank"]].reset_index()[["rank", "gene"]], "top100_v1.csv", index=False)
    cols = ["rank", "kind", "score", "phase_weight", "data_support", "s_de", "s_expr", "highest_phase",
            "de_score", "z_primary_sum", "z_paired", "n_primary_hits", "best_primary", "paired_hit",
            "robust_no_chipb", "gene_class", "genetic_score", "max_pct_expressing", "top_cell_type", "max_pct_focus",
            "top_focus_cell_type", "reason"]
    save(top.rename_axis("gene")[cols], "top100_v1_details.csv", float_format="%.4g")
    save(clin.rename_axis("gene").drop(columns=["drugs", "example_trials", "source"]),
         "clinical_targets_scored.csv", float_format="%.4g")

    cov = []
    for pw, pat in PATHWAYS.items():
        in_top = [g for g in top.index if re.match(pat, g)]
        in_clin = [g for g in clin.index if re.match(pat, g)]
        cov.append(dict(pathway=pw, n_in_top100=len(in_top),
                        genes_in_top100="; ".join(f"{g}(#{top.loc[g, 'rank']})" for g in in_top),
                        clinical_targets_available=", ".join(in_clin),
                        clinical_targets_missing=", ".join(g for g in in_clin if g not in top.index)))
    cov = pd.DataFrame(cov)
    save(cov, "pathway_coverage_v1.csv", index=False)

    if not verbose:
        return dict(top=top, clin=clin, de=de, cand_pool=cand_pool, excl=pd.DataFrame(excl), cov=cov)
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 200); pd.set_option("display.max_rows", 200)
    print(f"clinical targets: {len(ct) + len(removed) + len(dropped_size)} total, {len(dropped_size)} dropped "
          f"(mechanism > {MAX_MECHANISM_GENES} genes), {len(removed)} artefacts removed, {len(ct)} scored")
    print(removed.reason.to_string())
    print(top.groupby("kind").size().to_string())
    print(pd.DataFrame(swaps).to_string(index=False))
    print(pd.DataFrame(excl)[["gene", "category", "was_in_base_top100"]].to_string(index=False))
    print(top.head(40)[["rank", "kind", "score", "reason"]].round(2).to_string())
    print(top.iloc[40:][["rank", "kind", "score"]].round(2).to_string())
    print(cov.to_string(index=False))


    return dict(top=top, clin=clin, de=de, cand_pool=cand_pool, excl=pd.DataFrame(excl), cov=cov)


def main():
    build()


if __name__ == "__main__":
    main()
