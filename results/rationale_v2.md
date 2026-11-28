# Rationale: second submission (top100_v2)

**Data use.** IBDverse terminal-ileum atlas: 343 donors, one biopsy each. Fibroblast and macrophage counts were summed per donor (pseudobulk; cell-level tests inflate false discoveries, Squair 2021) and tested with DESeq2, adjusting for age, sex and 10x chemistry. A change counts only if significant in Discovery (171 donors) and replicated in Replication (172).

**Ranking.** Clinical precedence first:

1. Core approved IBD mechanisms (TNF, IL-23/IL-12, JAK, α4β7, S1P, glucocorticoid receptor).
2. TL1A (TNFSF15) and IL23R.
3. Approved 5-ASA and immunosuppressant mechanisms.
4. Phase 3 and Phase 2 targets, ordered by replicated cell-type DE and expression.

Then replicated disease-DE signalling genes; IBD genetic risk genes expressed in the focus cells (e.g. IL10RA, SMAD3, IRF5), since genetic support raises clinical success (Minikel 2024); and three fibrosis targets for stricturing disease: ROCK2 and IL36R (drugs in fibrostenotic Crohn's trials) and CTSK (fibroblast-specific, replicated, collagen degradation).

**Genes avoided.** The IL-17 pathway (secukinumab worsened Crohn's; Hueber 2012), off-mechanism drug targets, interferon effector and housekeeping genes.

**Model use.** We knocked candidate genes out in silico in inflamed macrophages and fibroblasts and embedded the cells with Geneformer and scGPT (via Helical). A hit must beat 90% of detection-matched random knockouts and move cells toward healthy in both models. 9 gene × cell-type pairs passed, against about 4 expected by chance, and effects are small. Such models do not yet beat simple baselines (Ahlmann-Eltze 2025), so hits only nudge genes within their tier. Secreted ligands cannot be tested this way; OSM stays on clinical grounds (West 2017).

**Example target: PDE4B** (Phase 3). PDE4B rises in CD163-hi macrophages from inflamed Crohn's tissue: about 2.3-fold against healthy donors in Discovery and 2.7-fold in Replication. PDE4B breaks down cAMP and is needed for full TNF production by myeloid cells, so inhibiting it dampens TNF output.

Full references with DOIs: `REFERENCES.md`.
