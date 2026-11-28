## Data use

IBDverse terminal-ileum atlas: 343 donors, one biopsy each. Fibroblast and macrophage counts were summed per donor (pseudobulk; cell-level tests inflate false discoveries, Squair 2021) and tested with DESeq2, adjusting for age, sex and 10x chemistry. A change counts only if significant in Discovery (171 donors) and replicated in Replication (172).

## Model use

We knocked candidate genes out in silico in inflamed macrophages and fibroblasts and embedded them with Geneformer and scGPT (via Helical). A hit must beat 90% of detection-matched random knockouts and move cells toward healthy in both models: 9 gene × cell-type pairs passed, against about 4 expected by chance. We also fine-tuned Geneformer to classify inflamed vs healthy cells, training on Discovery donors and testing on held-out Replication donors. It reached AUROC 0.81 in CD163-hi macrophages and 0.77 in fibroblasts but did not beat a PCA + logistic regression baseline (0.87 and 0.81), consistent with Ahlmann-Eltze 2025. Knockouts scored with the fine-tuned model reproduced NAMPT, JUNB and CXCL10 in CD163-hi macrophages. Model results therefore only reorder genes within their clinical tier. OSM, a secreted ligand knockouts cannot test, stays on clinical grounds (West 2017).

## Ranking logic

Score = phase weight (Approved 9, filed 6, Phase 3 5, Phase 2/3 4.5, Phase 2 4, Phase 1/2 3.5, Phase 1 3, otherwise 0) + data support (2 × min(replicated-DE z sum, 20)/20 + min(% expressing in the best of 57 cell types/10, 1)) + 0.75 for a convergent knockout hit + Open Targets association (genetic risk genes) or 0.5 (CTSK, fibrosis). Sorted by score within tiers: core approved (fixed order), TL1A/IL23R, 5-ASA/immunosuppressants, other clinical, non-clinical. 88 clinical targets have a verified IBD trial, including ROCK1/ROCK2 and IL36R for strictures; 12 are disease-DE, genetic risk (e.g. IL10RA, SMAD3; Minikel 2024) and fibrosis (CTSK) genes. Avoided: IL-17 pathway (Hueber 2012), off-mechanism drug targets, ELANE, TLR7, GUCY2C (no real IBD trial).

## Expression filter

Every gene was checked against per-cell-type atlas expression. Genetic risk genes were included only if expressed in at least 10% of cells of a focus cell type (fibroblasts, or a macrophage or monocyte subset); IRGM was excluded at under 1%. Clinical targets were scored on their highest expression across all 57 atlas cell types, so targets expressed mainly elsewhere (CD3E and S1PR5 on T cells, S1PR1 on endothelium) are credited, not penalised. Foundation-model knockouts were run only on genes detected in at least 5% of the tested cell type's inflamed cells. Ribosomal, mitochondrial and housekeeping genes, and interferon effector markers, were removed before ranking.

## Example target

PDE4B (Phase 3) rises in CD163-hi macrophages from inflamed Crohn's tissue: about 2.3-fold against healthy donors in Discovery and 2.7-fold in Replication. PDE4B breaks down cAMP and is needed for full myeloid TNF production, so inhibiting it dampens TNF output.
