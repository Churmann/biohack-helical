# Demo video script (3:00)

About 470 spoken words. Figures are in `results/figures/`. Every number matches `results/top100_final_e.csv` and `results/rationale_final_e.md`.

| Time | Section | On screen |
|---|---|---|
| 0:00–0:20 | The problem | Title slide |
| 0:20–0:50 | Data | `fig_a_volcano_cd163hi_fibroblasts.png`, `fig_b_composition_pathways.png`, `fig_f_ligand_receptor.png` |
| 0:50–1:35 | Models | `fig_e_perturbation_vs_nulls.png` |
| 1:35–2:15 | Ranking | Slide with the score formula and the two ordering rules |
| 2:15–2:45 | Example target: PDE4B | `fig_c_pde4b_by_donor.png` |
| 2:45–3:00 | Close | Terminal running `python src/build_final.py`, then the GitHub page |

---

## 0:00–0:20 · The problem
**Show:** title slide.

> Our task was to rank the top 100 drug targets for inflammatory bowel disease. We used the IBDverse atlas of the terminal ileum, the last part of the small intestine. We focused on two cell types that drive Crohn's disease: fibroblasts, which build scar tissue, and macrophages, the immune cells that sustain inflammation.

## 0:20–0:50 · Data
**Show:** `fig_a_volcano_cd163hi_fibroblasts.png`, then `fig_b_composition_pathways.png`, then `fig_f_ligand_receptor.png`.

> The atlas covers 343 donors. We summed each donor's cells, so we compare people, not single cells, adjusting for age, sex and sequencing chemistry. A gene counts only if it changes in 171 discovery donors and again in 172 replication donors. Without one older chemistry, 930 of 938 hits held. Inflammatory cells rise from 1% to 20% of myeloid cells, with odds ratios of 7.9 and 16. And IL-10 signalling to its receptors, IL10RA and IL10RB, is stronger in inflamed tissue in both cohorts.

## 0:50–1:35 · Models
**Show:** `fig_e_perturbation_vs_nulls.png`. Point to the convergent hits above the 90th-percentile ticks.

> Next, foundation models: networks pretrained on millions of cells. With Geneformer and scGPT, we knocked genes out of inflamed cells in silico and asked if the cells moved toward healthy. Each knockout had to beat random genes detected at the same rate, in both models. Nine passed, where chance gives about 4. At telling inflamed from healthy cells in new donors, fine-tuned Geneformer scored 0.81 and 0.77, but a simple PCA baseline scored 0.87 and 0.81. So we tested the models before trusting them. Approved drug targets beat random genes, but not our other candidates, and PCA did as well. So the models only break ties. Their bonus moved five genes up: RIPK1, CXCL10, IL1B, CD80 and ICAM1.

## 1:35–2:15 · Ranking
**Show:** slide with the score formula and the two ordering rules.

> Each gene gets one score. Trial phase counts most, from 9 for approved down to 3.5. Replicated disease change adds up to 2, expression up to 1. Two stated rules set the order. First, approved and Phase 3 mechanisms in their order of clinical use: anti-TNF, IL-23, TL1A, JAK, integrins, S1P, steroids, 5-ASA, then the antimetabolites azathioprine, methotrexate and thioguanine, by score within each. Places 26 to 30 are a genetic block: the five drugless IBD risk genes with the strongest genetic evidence, led by NOD2, testing whether genetics is rewarded. Everywhere else the score decides. We avoided the IL-17 pathway, which worsened Crohn's, and ELANE, TLR7 and GUCY2C, with no real IBD trial. 90 of the 100 are expressed in our focus cells.

## 2:15–2:45 · Example target: PDE4B
**Show:** `fig_c_pde4b_by_donor.png`. Each dot is a donor.

> Our example is PDE4B, an enzyme in Phase 3 trials. 61% of CD163-high macrophages express it. It rises 2.3-fold in discovery and 2.7-fold in replication. In knockouts it scored in the 95th percentile in Geneformer and the 100th in scGPT. It still is not a model hit, because Geneformer moved cells away from healthy. PDE4B sustains TNF in these immune cells, so blocking it dampens inflammation.

## 2:45–3:00 · Close
**Show:** terminal running `python src/build_final.py`, then the GitHub repository.

> One command, build_final.py, regenerates the list from our evidence. A single file, overrides.csv, records which genes enter the list and why, and places none of them. All code and results are on GitHub.

---

**Checks before recording**
- Numbers: 343 donors; 171 / 172; 930 of 938; inflammatory myeloid median 1.0% to 19.7% (Discovery), odds ratios 7.9 (Discovery) and 16.0 (Replication); 9 convergent pairs vs about 4 by chance; 0.81 / 0.77 vs PCA 0.87 / 0.81; 90 of 100 in focus cells; PDE4B 61%, 2.3 / 2.7-fold, knockout percentiles 95 (Geneformer), 100 (scGPT), 75 (PCA) in CD163-hi.
- Top 10 in `top100_final_e.csv`: TNF, IL23A, IL12A, IL12B, IL23R, TNFSF15, JAK3, JAK2, JAK1, TYK2. Genetic block (26–30): NOD2, GPR35, IL10RA, SMAD3, ADCY7.
- Don't call PDE4B a model hit: its Geneformer shift in CD163-hi is negative, so it fails the convergent rule.
