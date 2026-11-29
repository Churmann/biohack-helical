**Data use**

IBDverse ileum atlas, 343 donors. Macrophage and fibroblast donor pseudobulk (Squair 2021) was tested with DESeq2, adjusting for age, sex and 10x chemistry; hits must replicate from Discovery (171 donors) to Replication (172). Without chip-b donors, 930 of 938 hits were kept. Inflammatory myeloid share rises from 1.0% to 19.7% in inflamed Discovery donors (odds ratio 7.9) and 1.7% to 17.4% in Replication (16.0). LIANA tested 12,363 ligand-receptor interactions; 208 were inflamed-specific in both cohorts, including IL10 to IL10RA/IL10RB.

**Model use**

Geneformer and scGPT ran 255 gene × cell-type knockouts. A convergent hit beats 90% of detection-matched random knockouts and moves cells toward healthy in both models: 9 passed, about 4 expected by chance. Fine-tuned Geneformer (AUROC 0.81, 0.77 on held-out donors) lost to PCA (0.87, 0.81; Ahlmann-Eltze 2025). To validate the signal before trusting it, 36 approved or Phase 3 targets were tested: they beat random knockouts (AUROC 0.60, 0.57) but not other candidates (0.52, 0.50), and PCA matched them, so the model gets a small weight: the 0.75 bonus moved 6 genes up (RIPK1 23 ranks, CXCL10 22, IL1B 20, CD80 2, ICAM1 1, NAMPT 1).

**Ranking logic**

Score = trial phase (Approved 9, Phase 3 5, Phase 2/3 4.5, Phase 2 4, Phase 1/2 3.5; clinical validation) + up to 2 for replicated DE (disease relevance) + up to 1 for expression (target present) + Open Targets genetic association for genetic-risk genes (Minikel 2024) + 0.75 for a convergent knockout (unvalidated, so small). Tiers: approved core (1–14), Phase 3 TL1A/IL23R with genetic support (15–16), 5-ASA targets (17–20), genetic block (21–25), trial targets by score (26–86; includes the antimetabolite targets of thiopurines (PPAT), methotrexate (DHFR) and thioguanine/mycophenolate (IMPDH1/2) as established IBD drugs), non-clinical (87–100); the last slots balance clinical and genetic evidence, as the hidden list draws on genetic, clinical and experimental evidence. To test whether genetic evidence is rewarded, the block promotes NOD2 (0.97), IL10RA (0.90) and IL10RB (0.80), the strongest Crohn's or monogenic IBD genes, and adds macrophage-expressed IRF5 (0.87) and PTGER4 (0.85). build_final.py regenerates the list; overrides.csv records every manual decision with its reason. NR1H4 (LY4395089, Phase 2, NCT07483099) and GPR35 (0.94) replaced CD14 and FCGR2A; FCGR2A (0.89) returns as a genetic risk gene.

**Expression filter**

Genetic-only genes need ≥10% expression in a focus cell type (IRGM failed, 0.9%). 90 of 100 pass; the other 10 are kept on clinical evidence: drugs acting on T cells, ILCs or endothelium (CD3E, CCR9, IL23R, S1PR1, S1PR5, MADCAM1), low-abundance cytokine transcripts (IL23A, IL12A, IL12B) and IL36R (4% of fibroblasts). Knockouts needed ≥5% detection (195 tests skipped). Removed: 86 ribosomal, 37 mitochondrial, 37 translation-factor, 43 housekeeping and 6 interferon-effector genes, and 51 off-mechanism or redundant drug targets (e.g. acid suppression, analgesics, antidepressants; CRBN, first removed, was later restored as thalidomide's direct target). Avoided: IL-17 pathway (worsened Crohn's; Hueber 2012); ELANE, TLR7, GUCY2C (no real IBD trial).

**Example target: PDE4B**

Phase 3 (tetomilast). Expressed by 61% of CD163-hi macrophages, up 2.3-fold (Discovery) and 2.7-fold (Replication) when inflamed. Knockout percentiles in CD163-hi: Geneformer 95, scGPT 100, PCA 75. Not a model hit: its Geneformer shift points away from healthy. PDE4B sustains myeloid TNF (Jin & Conti 2002), so inhibiting it dampens TNF output.
