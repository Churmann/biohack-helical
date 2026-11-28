# Demo video script (3:00)

About 420 spoken words at a steady pace. Figures are in `results/figures/`.

| Time | Section | On screen |
|---|---|---|
| 0:00–0:20 | Problem | Title slide |
| 0:20–1:00 | Data and design | Donor table slide, then `fig_c_pde4b_by_donor.png` |
| 1:00–1:40 | Ranking logic and genes avoided | `fig_b_composition_pathways.png`, then `fig_d_enrichment_top15.png` |
| 1:40–2:30 | Foundation-model perturbation | `fig_e_perturbation_vs_nulls.png` |
| 2:30–3:00 | Example target and top 10 | `fig_a_volcano_cd163hi_fibroblasts.png` (PDE4B), then the top 10 list |

---

## 0:00–0:20 · Problem
**Show:** title slide: "Ranking Crohn's disease targets from 343 patients' gut biopsies".

> Crohn's disease drugs work for only some patients, and many new targets fail in trials. We asked which genes, in the cells that drive inflammation in the gut wall, deserve to be at the top of a target list, and we only trusted what we could replicate.

## 0:20–1:00 · Data and design
**Show:** a slide with the donor table (from `results/design_donors_per_group.csv`): 343 donors, Healthy / CD uninflamed / CD inflamed, Discovery and Replication. Then `fig_c_pde4b_by_donor.png`.

> We used the IBDverse atlas of the terminal ileum: 343 people, one biopsy each, healthy controls and Crohn's patients with and without active inflammation. The atlas paper already splits donors into a Discovery and a Replication cohort, and we kept that split. We focused on fibroblasts and macrophages. For each donor we added up the cells, so the unit of analysis is a person, not a cell. Then we tested for changes, adjusting for age, sex and 10x chemistry. A gene counts only if it changes in Discovery and again, in the same direction, in Replication. Here is one example: every dot is a donor, and the shift reproduces in both cohorts.

## 1:00–1:40 · Ranking logic and genes avoided
**Show:** `fig_b_composition_pathways.png`, then `fig_d_enrichment_top15.png`.

> The ranking puts clinical precedence first. Approved core IBD mechanisms (TNF, IL-23, JAK, α4β7 integrin, S1P) lead the list, then the 5-ASA and immunosuppressant mechanisms, then Phase 3 and Phase 2 targets. Within each tier, our replicated cell-type evidence decides the order. We added IBD genetic risk genes that are active in these cells, such as NOD2 and ATG16L1. We deliberately left some genes out. IL-17 blockade made Crohn's worse in trials. Drug targets that only reflect side indications, like acid suppression or ion channels, came out too, along with interferon marker genes and housekeeping genes. The list covers the expected biology: interleukin signalling, cytokine production and JAK-STAT.

## 1:40–2:30 · Foundation-model perturbation
**Show:** `fig_e_perturbation_vs_nulls.png`. Point to the CD163-hi row and the orange convergent hits just above the black 90th-percentile ticks.

> Next we asked the models a causal-style question: if we knock this gene out of an inflamed macrophage, does the cell move toward the healthy state? We edited about 1,400 inflamed cells from Discovery donors in silico and embedded them with Geneformer and scGPT through Helical. A shift only counts if it beats knockouts of random genes with the same detection rate, the grey points. Twelve gene and cell-type pairs passed in both models, all in macrophages, including PDE4B, ICAM1, IL1B and CXCL10. Chance alone would give about five, and the shifts are small, so we used this only as a nudge within each tier. It moved IL1B and CXCL10 up, and it changed no gene in the list. Secreted ligands like IL-23 and OSM can't be tested this way.

## 2:30–3:00 · Example target and top 10
**Show:** `fig_a_volcano_cd163hi_fibroblasts.png` (point to PDE4B), then a slide with the top 10.

> One example: PDE4B. It rises in CD163-high macrophages from inflamed tissue in both cohorts, and the knockout is a convergent hit in the same cells. Our top 10 leads with the core approved mechanisms: TNF, IL-23, IL-12B, JAK1, ITGA4, ITGB7, S1PR1, TYK2, JAK2 and JAK3. All code and results are in the repository, with the Discovery-to-Replication check behind every gene.

---

**Checks before recording**
- Every number spoken must match `results/`: 343 donors, about 1,400 perturbed cells, 12 convergent pairs, about 5 expected by chance.
- The top 10 for v2 is the same as v1 (the model bonus only reorders within tiers): TNF, IL23A, IL12B, JAK1, ITGA4, ITGB7, S1PR1, TYK2, JAK2, JAK3.
- Don't show the "Potential Therapeutics For SARS" enrichment term on its own. It is there only because JAK and IL-6 drugs are listed in it.
