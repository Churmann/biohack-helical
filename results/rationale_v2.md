# Rationale: second submission (top100_v2)

**Data use.** We used the IBDverse terminal-ileum atlas: 343 donors, one biopsy each. Fibroblast and macrophage counts were summed per donor (pseudobulk avoids the false discoveries of cell-level tests; Squair 2021) and tested with DESeq2, adjusting for age, sex and 10x chemistry. A change counts only if it is significant in the Discovery cohort (171 donors) and replicates in the Replication cohort (172). 930 of 938 hits survive removing the older-chemistry donors.

**Ranking.** Clinical precedence comes first:

1. Core approved IBD mechanisms (TNF, IL-23/IL-12, JAK, α4β7, S1P, glucocorticoid receptor).
2. TL1A (TNFSF15) and IL23R.
3. Approved 5-ASA and immunosuppressant mechanisms.
4. Phase 3 and Phase 2 targets, ordered by replicated cell-type DE and expression.

Then come replicated disease-DE signalling genes and, because genetic support raises clinical success (Minikel 2024), IBD genetic risk genes expressed in the focus cells, for example IL10RA, SMAD3 and IRF5.

**Genes avoided.** We left out the IL-17 pathway (secukinumab worsened Crohn's; Hueber 2012), off-mechanism drug targets, interferon effector genes and housekeeping genes.

**Model use.** We knocked out candidate genes in silico in inflamed macrophages and fibroblasts and embedded the cells with Geneformer and scGPT (via Helical). A hit must beat 90% of detection-matched random knockouts and move cells toward healthy in both models. 9 hits passed, against about 4 expected by chance, and the effects are small. That fits evidence that such models do not yet beat simple baselines (Ahlmann-Eltze 2025), so hits only nudge genes within their tier. Secreted ligands could not be tested; OSM stays on clinical grounds (West 2017).

**Example target: PDE4B** (Phase 3). PDE4B rises in CD163-hi macrophages from inflamed Crohn's tissue: about 2.3-fold against healthy donors in Discovery and 2.7-fold in Replication. PDE4B breaks down cAMP and is needed for full TNF production by myeloid cells, so inhibiting it dampens TNF output.

Full references with DOIs: `REFERENCES.md`.
