# Rationale: first submission (top100_v1)

**Data use.** We used the IBDverse terminal-ileum atlas: 343 donors, one biopsy each, labelled Healthy, CD uninflamed or CD inflamed. We analysed fibroblasts and three macrophage subsets (CD163-lo, CD163-hi, ITGA4+). Counts were summed per donor and cell type (≥20 cells per sample). We tested for differential expression with DESeq2 (`~ condition + age + sex + 10x chip version`). Each cohort was analysed separately. A gene counted as replicated only if it was significant in the Discovery cohort (171 donors, FDR < 0.05) and changed in the same direction in the independent Replication cohort (172 donors, FDR < 0.05 over the Discovery hits). The older 10x chemistry is concentrated in inflamed donors. Rerunning without those donors kept 930 of 938 replicated hits. Monocytes and inflammatory macrophages are too rare in healthy tissue for case-control DE. We compared them with resident macrophages within inflamed donors, and this contrast carries reduced weight in the score.

**Ranking logic.** Clinical targets come first, ordered by precedence:

1. Core approved IBD mechanisms: TNF, IL-23/IL-12, JAK, α4β7 integrin, S1P receptors and the glucocorticoid receptor.
2. Approved 5-ASA and immunosuppressant mechanisms.
3. Phase 3 and Phase 2 targets.

Below the approved tier, targets are ordered by replicated, cell-type-specific evidence in our data and by expression in the relevant cells. Lymphocyte-acting targets are scored on lymphocyte expression. The list also includes the strongest replicated disease-associated cytokines, receptors and signalling genes, and IBD genetic risk genes (Open Targets) that are expressed in the focus cells: NOD2, ATG16L1, LRRK2, CARD9 and PTPN22.

**Genes avoided.**
- **IL-17 pathway** (IL17A, IL17RA, IL17F): IL-17 blockade worsened Crohn's disease in trials.
- **Off-mechanism drug targets:** acid suppression, the thalidomide E3 ligase, ion channels, and metabolic, neurological or bone targets.
- **Interferon effector genes:** they mark inflammation without being targets.
- **Ribosomal, mitochondrial and housekeeping genes.**

**Model use.** The second submission will add in-silico perturbation with a single-cell foundation model (Geneformer, run on the Helical platform). It will test whether perturbing candidate genes shifts inflamed macrophages and fibroblasts toward the healthy state.

**Example target: PDE4B** (Phase 3; tetomilast). PDE4B is up in CD163-hi macrophages from inflamed Crohn's tissue. The increase is about 2.3-fold against healthy donors in Discovery and 2.7-fold in Replication, and it also holds against uninflamed Crohn's tissue. PDE4B is higher again in the inflammatory monocyte-derived cells that accumulate in inflamed ileum. PDE4B breaks down cAMP in myeloid cells. Inflammatory signals induce it, and it is needed for full TNF production, so inhibiting it raises cAMP and dampens TNF and IL-12/23 output. These results place PDE4B in the macrophage populations that drive inflammation in Crohn's disease.
