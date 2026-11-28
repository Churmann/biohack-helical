"""Combine replicated DE hits across groups and contrasts into results/top100_baseline.csv.

A hit is one gene in one (group, contrast):
- Discovery: padj < ALPHA.
- Replication: same sign, and Replication p-values BH-adjusted over that contrast's Discovery hits < ALPHA.
- Evidence: Stouffer z = (|stat_Discovery| + |stat_Replication|) / sqrt(2).
- Chemistry check (Healthy vs CD contrasts only): the hit keeps its sign and p < 0.05 in both cohorts
  when chip-b donors are removed (no_chipb runs).
Gene score = sum of Stouffer z over the gene's replicated hits; the hit with the largest z is the driver.
Ribosomal, mitochondrial and housekeeping genes are removed before ranking.
Writes results/replicated_hits.csv (all hits) and results/top100_baseline.csv.
Usage: python src/ibd/top100.py
"""

import re

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

from config import ALPHA, RESULTS

DE = RESULTS / "de"
EXCLUDE_RE = re.compile(r"^(RP[SL]\d|RPLP|RPSA$|MRP[SL]\d|MT-|MTRNR|EEF1|EEF2$|EIF[1-5])")
HOUSEKEEPING = {
    "ACTB", "ACTG1", "GAPDH", "B2M", "TMSB4X", "TMSB10", "TPT1", "PPIA", "PPIB", "UBA52", "UBB", "UBC",
    "HSP90AB1", "HSP90AA1", "HSPA8", "FTL", "FTH1", "MALAT1", "NEAT1", "PTMA", "YWHAZ", "TUBA1B", "TUBB",
    "PGK1", "LDHA", "HPRT1", "TBP", "GUSB", "PFN1", "CFL1", "MYL6", "NACA", "BTF3", "FAU", "SERF2",
    "H3F3A", "H3F3B", "H3-3A", "H3-3B", "HNRNPA1", "SRSF3", "NPM1", "NOP53", "GNB2L1", "RACK1",
    "TOMM7", "COX4I1", "ATP5F1E", "UQCRH", "OAZ1", "ARPC2", "CALM2", "SH3BGRL3", "S100A6", "VIM",
}
TARGETS = ["OSM", "OSMR", "TNF", "IL1B", "TREM1", "IL23A", "ITGA4"]


def load(analysis, group, cohort, contrast):
    f = DE / f"{analysis}__{group}__{cohort}__{contrast}.csv.gz"
    return pd.read_csv(f, index_col=0) if f.exists() else None


def excluded(gene: str) -> bool:
    return bool(EXCLUDE_RE.match(gene)) or gene in HOUSEKEEPING


def replicated_hits() -> pd.DataFrame:
    keys = {tuple(p.name[:-len(".csv.gz")].split("__")) for p in DE.glob("*.csv.gz")}
    pairs = sorted({(a, g, c) for a, g, _, c in keys if a in ("main", "paired")})
    out = []
    for analysis, group, contrast in pairs:
        d, r = load(analysis, group, "Discovery", contrast), load(analysis, group, "Replication", contrast)
        if d is None or r is None:
            continue
        hits = d[d.padj < ALPHA].index.intersection(r.index)
        if len(hits) == 0:
            continue
        t = pd.DataFrame({"lfc_disc": d.loc[hits, "log2FoldChange"], "stat_disc": d.loc[hits, "stat"],
                          "padj_disc": d.loc[hits, "padj"], "lfc_rep": r.loc[hits, "log2FoldChange"],
                          "stat_rep": r.loc[hits, "stat"], "p_rep": r.loc[hits, "pvalue"],
                          "baseMean": d.loc[hits, "baseMean"], "gene_id": d.loc[hits, "gene_id"]})
        t = t.dropna(subset=["p_rep", "stat_rep"])
        t["fdr_rep"] = multipletests(t.p_rep, method="fdr_bh")[1]
        t = t[(np.sign(t.stat_disc) == np.sign(t.stat_rep)) & (t.fdr_rep < ALPHA)].copy()
        t["z"] = (t.stat_disc.abs() + t.stat_rep.abs()) / np.sqrt(2)
        t["direction"] = np.where(t.stat_disc > 0, "up", "down")
        if analysis == "main":
            ok = []
            for coh in ["Discovery", "Replication"]:
                s = load("no_chipb", group, coh, contrast)
                s = s.reindex(t.index) if s is not None else pd.DataFrame(index=t.index, columns=["stat", "pvalue"])
                ok.append((np.sign(s.stat) == np.sign(t.stat_disc)) & (s.pvalue < 0.05))
            t["robust_no_chipb"] = ok[0] & ok[1]
        else:
            t["robust_no_chipb"] = pd.NA
        t.insert(0, "contrast", contrast)
        t.insert(0, "group", group)
        t.insert(0, "analysis", analysis)
        out.append(t.rename_axis("gene").reset_index())
    hits = pd.concat(out, ignore_index=True)
    hits["excluded"] = hits.gene.map(excluded)
    return hits


def rank_genes(hits: pd.DataFrame) -> pd.DataFrame:
    h = hits[~hits.excluded].sort_values("z", ascending=False)
    h["hit"] = h.group + " | " + h.contrast + " (" + h.direction + ")"
    g = h.groupby("gene", sort=False)
    # Strongest hit per gene (h is sorted by z). Not g.first(), which skips NA per column and can mix rows.
    top = h.drop_duplicates("gene").set_index("gene")
    genes = pd.DataFrame({
        "gene_id": top.gene_id,
        "score": g.z.sum(),
        "n_hits": g.size(),
        "driver_group": top.group,
        "driver_contrast": top.contrast,
        "driver_direction": top.direction,
        "driver_z": top.z,
        "driver_lfc_disc": top.lfc_disc,
        "driver_lfc_rep": top.lfc_rep,
        "driver_robust_no_chipb": top.robust_no_chipb,
        "n_condition_hits": g.analysis.apply(lambda s: (s == "main").sum()),
        "all_hits": g.hit.apply("; ".join),
    }).sort_values("score", ascending=False)
    genes.insert(0, "rank", np.arange(1, len(genes) + 1))
    return genes


def main():
    hits = replicated_hits()
    hits.to_csv(RESULTS / "replicated_hits.csv", index=False, float_format="%.6g")
    genes = rank_genes(hits)
    genes.to_csv(RESULTS / "replicated_genes_ranked.csv", float_format="%.6g")
    genes.head(100).to_csv(RESULTS / "top100_baseline.csv", float_format="%.6g")

    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
    print(hits.groupby(["analysis", "group", "contrast"]).agg(
        hits=("gene", "size"), excluded=("excluded", "sum"),
        robust=("robust_no_chipb", lambda s: s.dropna().astype(bool).sum())).to_string())
    print(genes.head(30).drop(columns=["gene_id", "all_hits"]).round(2).to_string())

    print("\nTarget genes:")
    for t in TARGETS:
        if t in genes.index:
            r = genes.loc[t]
            print(f"  {t}: rank {r['rank']}, {r.n_hits} hit(s): {r.all_hits}")
        else:
            seen = []
            for p in sorted(DE.glob("*Discovery*.csv.gz")):
                d = pd.read_csv(p, index_col=0)
                if t in d.index:
                    seen.append(f"{p.name.split('__')[0]}/{p.name.split('__')[1]}/{p.name.split('__')[3][:-7]}"
                                f" lfc={d.loc[t, 'log2FoldChange']:.2f} padj={d.loc[t, 'padj']:.2g}")
            print(f"  {t}: not replicated. Tested in {len(seen)} Discovery runs;"
                  f" best: {min(seen, key=lambda s: float(s.split('padj=')[1]) if s.split('padj=')[1] != 'nan' else 9) if seen else 'filtered out everywhere'}")


if __name__ == "__main__":
    main()
