# Rationale: second submission (top100_v2)

> Template. Fill every `{{...}}` from `results/top100_v2_details.csv`, `results/top100_v2_changes.csv`
> and `results/perturbation_scores.csv` once the scGPT run is final, then delete this note.

**Data use.** We used the IBDverse terminal-ileum atlas: 343 donors, one biopsy each, labelled Healthy, CD uninflamed or CD inflamed. Fibroblasts and macrophage subsets were summed per donor and cell type. We tested differential expression with DESeq2 (`~ condition + age + sex + 10x chip version`). A change counted only if it was significant in the Discovery cohort (171 donors) and replicated in the same direction in the independent Replication cohort (172 donors). It also had to survive removing donors run on the older 10x chemistry (930 of 938 hits did).

**Ranking logic.** Clinical targets come first, in precedence tiers: core approved IBD mechanisms, then approved 5-ASA and immunosuppressant mechanisms, then Phase 3 and Phase 2 targets. Below the approved tier, targets are ordered by replicated, cell-type-specific evidence and by expression in the relevant cells. Model evidence (below) reorders genes only within a tier. The list also includes replicated disease-associated signalling genes and IBD genetic risk genes expressed in the focus cells. Against a background of genes expressed in the atlas, the list is enriched for interleukin signalling (Reactome, 40 genes, FDR 3e-40) and cytokine production, LPS response and JAK-STAT signalling (GO). That shows coverage of known IBD biology, not independent discovery.

**Genes avoided.**
- **IL-17 pathway** (IL17A, IL17RA, IL17F): IL-17 blockade worsened Crohn's disease in trials.
- **Off-mechanism drug targets:** acid suppression, the thalidomide E3 ligase, ion channels, and metabolic, neurological or bone targets.
- **Interferon effector genes and ribosomal, mitochondrial and housekeeping genes.**

**Model use.**
- **Models:** {{model(s): Geneformer {{version}} and scGPT {{version}}, embeddings computed on the Helical platform; PCA baseline}}.
- **Cells and donors:** {{n}} inflamed-CD control cells from {{n}} Discovery donors in CD163-hi macrophages, CD163-lo macrophages and fibroblasts, with Healthy cells as the reference state.
- **Knockout design:** each candidate gene was removed in silico from the control cells' expression profiles ({{n}} genes per cell type; genes detected in < 5% of cells skipped). Effect = donor-level shift of the embedding toward the Healthy centroid, with a 95% CI from resampling donors.
- **Detection-matched nulls:** each knockout was compared with {{30}} null knockouts of genes matched for detection rate in the same cell type. We also checked that knocked-out cells kept their cell-type identity.
- **Convergent hits:** {{n}} genes were at or above the 90th null percentile in both Geneformer and scGPT ({{list, with cell type}}). The PCA baseline agreed for {{n}} of them.
- **Effect on the ranking:** convergent genes received a bonus of {{1.5}} within their tier. {{n}} genes moved up (largest: {{gene}} #{{v1}} → #{{v2}}), and {{n}} strong convergent hits replaced the weakest non-clinical slots ({{in}} for {{out}}).

**Example target: {{gene}}** ({{phase}}; {{drug}}). {{2-3 sentences: replicated DE (cell type, fold change in both cohorts), model evidence (percentile in each model), and the biology.}}
