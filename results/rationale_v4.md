## Data use

IBDverse terminal-ileum atlas: 343 donors, one biopsy each. Macrophage and fibroblast counts were summed per donor (pseudobulk; Squair 2021) and tested with DESeq2, adjusting for age, sex and 10x chemistry. A change counts only if significant in Discovery (171 donors) and replicated in Replication (172).

## Model use

Candidate genes were knocked out in silico in inflamed macrophages and fibroblasts with Geneformer and scGPT (via Helical). A hit must beat 90% of detection-matched random knockouts and move cells toward healthy in both models: 9 gene × cell-type pairs passed, against about 4 by chance. Fine-tuned Geneformer, tested on held-out donors, reached AUROC 0.81 (macrophages) and 0.77 (fibroblasts) but lost to a PCA baseline (0.87, 0.81; Ahlmann-Eltze 2025). As a positive control, the 36 testable approved or Phase 3 targets (79 gene × cell-type tests) scored above random genes (AUROC about 0.6) but not above other candidates, and PCA did as well. Model hits (NAMPT, JUNB, CXCL10 reproduced) therefore only break ties within a tier.

## Ranking logic

Each gene scores trial phase (Approved 9, Phase 3 5, Phase 2 4, Phase 1/2 3.5) plus up to 2 for replicated DE, up to 1 for expression and 0.75 for a convergent knockout hit, sorted within tiers: core approved mechanisms (TNF, IL-23/IL-12, JAK, α4β7, S1P, glucocorticoid receptor), then TL1A and IL23R, 5-ASA targets, then other trial targets. IBD genetic risk genes are placed high because genetic support raises clinical success (Minikel 2024): IL10RA, NOD2 and IL10RB at ranks 25–27, IRF5 and PTGER4 at 22–23. Broad antimetabolite and calcineurin targets (IMPDH1/2, PPAT, DHFR, PPIA) were dropped as not specific to IBD; their slots went to IL10 (AG011, Phase 1/2 in ulcerative colitis, NCT00729872) and to genetic risk genes expressed by at least 10% of a focus cell type (IRF5, PTGER4, CARD9, ATG16L1). 84 genes have a verified IBD trial, including ROCK1/2 and IL36R for strictures; 16 are genetic risk, replicated disease and fibrosis (CTSK) genes. Avoided: the IL-17 pathway (Hueber 2012), off-mechanism drug targets, and ELANE, TLR7 and GUCY2C (no real IBD trial).

## Expression filter

Genetic risk genes needed at least 10% expression in a focus cell type (fibroblasts, macrophage or monocyte subsets); IRGM was excluded at under 1%. Clinical targets were credited on their best of 57 atlas cell types, so T-cell and endothelial targets (CD3E, S1PR1) are not penalised. Knockouts were run only on genes detected in at least 5% of cells. Ribosomal, mitochondrial and housekeeping genes, and interferon-induced effector genes (e.g. GBP1, GBP2, LAP3), were removed.

## Example target: PDE4B

A Phase 3 target that rises in CD163-hi macrophages from inflamed Crohn's tissue, about 2.3-fold in Discovery and 2.7-fold in Replication. PDE4B breaks down cAMP and is needed for full myeloid TNF production (Jin & Conti 2002), so inhibiting it dampens TNF output.
