# Rationale: second submission (top100_v2)

**Data use.** We analysed the IBDverse terminal-ileum atlas: 343 donors (Healthy, CD uninflamed, CD inflamed), one biopsy each. We summed fibroblast and macrophage counts per donor and tested them with DESeq2, adjusting for age, sex and 10x chemistry. A change counts only if it is significant in the Discovery cohort (171 donors) and replicates in the Replication cohort (172). It must also survive removing the older-chemistry donors (930 of 938 did).

**Ranking.** The list follows clinical precedence:

1. Core approved IBD mechanisms (TNF, IL-23/IL-12, JAK, α4β7, S1P, glucocorticoid receptor).
2. TL1A (TNFSF15) and IL23R.
3. Approved 5-ASA and immunosuppressant mechanisms.
4. Phase 3 and Phase 2 targets, ordered by replicated cell-type-specific DE and expression.

Then come replicated disease-DE signalling genes, and IBD genetic risk genes (Open Targets genetic association > 0.5, expressed in ≥ 10% of a focus cell type), for example IL10RA, SMAD3, IRF5, NKX2-3 and PTGER4. The list is enriched for interleukin and JAK-STAT signalling.

**Genes avoided.** We left out the IL-17 pathway (blockade worsened Crohn's), off-mechanism drug targets, interferon effector genes, and housekeeping genes.

**Model use.** We knocked out each candidate gene in silico in inflamed macrophages and fibroblasts, embedded the cells with Geneformer and scGPT (via Helical), and compared each knockout with random-gene knockouts of matched detection rate. A hit must beat 90% of those nulls and move cells toward the healthy state in both models. 9 hits passed, against about 4 expected by chance, and the effects are small. Hits only nudge genes within their tier. Secreted ligands (IL23A, OSM) were untestable.

**Example target: PDE4B** (Phase 3). PDE4B rises in CD163-hi macrophages from inflamed Crohn's tissue: about 2.3-fold against healthy donors in Discovery and 2.7-fold in Replication. PDE4B breaks down cAMP and is needed for full TNF production by myeloid cells, so inhibiting it dampens TNF and IL-12/23 output.
