# References

Each entry gives the paper, its DOI, and the pipeline step it supports. Citation details were checked against PubMed, and the medRxiv preprint against medRxiv.

## Data and differential expression

- **Krzak et al. (2026).** Single-cell RNA sequencing of terminal ileal biopsies identifies signatures of Crohn's disease pathogenesis. *Nat Genet* 58:1610–1619. [doi:10.1038/s41588-026-02634-7](https://doi.org/10.1038/s41588-026-02634-7)
  The IBDverse atlas used throughout. It supplies the cell labels, including the ITGA4+ macrophages tested as their own DE group, and the Discovery/Replication donor split used for replication (`src/ibd/design_check.py`, `de.py`).
- **Squair et al. (2021).** Confronting false discoveries in single-cell differential expression. *Nat Commun* 12:5692. [doi:10.1038/s41467-021-25960-2](https://doi.org/10.1038/s41467-021-25960-2)
  Why DE is done on per-donor pseudobulk rather than on cells (`src/ibd/pseudobulk.py`, `de.py`).

## Target prioritisation

- **Minikel et al. (2024).** Refining the impact of genetic evidence on clinical success. *Nature* 629:624–629. [doi:10.1038/s41586-024-07316-0](https://doi.org/10.1038/s41586-024-07316-0)
  Why IBD genetic risk genes (Open Targets genetic association) are added to the list (`submission_v1.py`, `build_v2.py`).
- **Dann et al. (2024).** Single-cell RNA sequencing of human tissue supports successful drug targets. *medRxiv* (preprint, not peer reviewed). [doi:10.1101/2024.04.04.24305313](https://doi.org/10.1101/2024.04.04.24305313)
  Why cell-type-specific expression and DE count as data support for clinical targets. The preprint finds cell-type specificity predicts Phase I→II progression, but a less clear link to approval. A later version was retitled.
- **Martin et al. (2019).** Single-cell analysis of Crohn's disease lesions identifies a pathogenic cellular module associated with resistance to anti-TNF therapy. *Cell* 178:1493–1508.e20. [doi:10.1016/j.cell.2019.08.008](https://doi.org/10.1016/j.cell.2019.08.008)
  The GIMATS module (inflammatory mononuclear phagocytes with activated stromal and immune cells) motivates focusing on macrophages, monocytes and fibroblasts, and the inflammatory-myeloid contrast and abundance analysis (`de.py`, `abundance.py`).

## Genes avoided and individual targets

- **Hueber et al. (2012).** Secukinumab, a human anti-IL-17A monoclonal antibody, for moderate to severe Crohn's disease: unexpected results of a randomised, double-blind placebo-controlled trial. *Gut* 61:1693–1700. [doi:10.1136/gutjnl-2011-301668](https://doi.org/10.1136/gutjnl-2011-301668)
  Why IL17A, IL17RA and IL17F are excluded (`results/excluded_genes.csv`).
- **Jin & Conti (2002).** Induction of the cyclic nucleotide phosphodiesterase PDE4B is essential for LPS-activated TNF-α responses. *PNAS* 99:7628–7633. [doi:10.1073/pnas.122041599](https://doi.org/10.1073/pnas.122041599)
  The biology behind the example target PDE4B: myeloid TNF production depends on PDE4B (`results/rationale_v2.md`).
- **West et al. (2017).** Oncostatin M drives intestinal inflammation and predicts response to tumor necrosis factor-neutralizing therapy in patients with inflammatory bowel disease. *Nat Med* 23:579–589. [doi:10.1038/nm.4307](https://doi.org/10.1038/nm.4307)
  Why the OSM–OSMR axis stays covered through its receptor OSMR (vixarelimab, Phase 2; replicated fibroblast DE), which remains in the list after OSM itself was dropped in final_d.
- **Zigmond et al. (2014).** Macrophage-restricted interleukin-10 receptor deficiency, but not IL-10 deficiency, causes severe spontaneous colitis. *Immunity* 40:720–733. [doi:10.1016/j.immuni.2014.03.012](https://doi.org/10.1016/j.immuni.2014.03.012)
- **Shouval et al. (2014).** Interleukin-10 receptor signaling in innate immune cells regulates mucosal immune tolerance and anti-inflammatory macrophage function. *Immunity* 40:706–719. [doi:10.1016/j.immuni.2014.03.011](https://doi.org/10.1016/j.immuni.2014.03.011)
  These two together justify IL10RA and IL10RB as genetic risk genes acting in macrophages (added in `build_v2.py`).

## Foundation-model perturbation

- **Theodoris et al. (2023).** Transfer learning enables predictions in network biology. *Nature* 618:616–624. [doi:10.1038/s41586-023-06139-9](https://doi.org/10.1038/s41586-023-06139-9)
  Geneformer and the in-silico deletion approach used for the knockout screen (`src/ibd/perturb_build.py`, `perturb_score.py`).
- **Ahlmann-Eltze et al. (2025).** Deep-learning-based gene perturbation effect prediction does not yet outperform simple linear baselines. *Nat Methods* 22:1657–1661. [doi:10.1038/s41592-025-02772-6](https://doi.org/10.1038/s41592-025-02772-6)
- **Kedzierska et al. (2025).** Zero-shot evaluation reveals limitations of single-cell foundation models. *Genome Biol* 26:101. [doi:10.1186/s13059-025-03574-x](https://doi.org/10.1186/s13059-025-03574-x)
  These two are why the screen runs a PCA baseline and detection-matched nulls, requires convergence across two models, and gives model hits only a small within-tier weight (`build_v2.py`).

## Ligand-receptor analysis

- **Dimitrov et al. (2022).** Comparison of methods and resources for cell-cell communication inference from single-cell RNA-Seq data. *Nat Commun* 13:3224. [doi:10.1038/s41467-022-30755-0](https://doi.org/10.1038/s41467-022-30755-0)
- **Dimitrov et al. (2024).** LIANA+ provides an all-in-one framework for cell-cell communication inference. *Nat Cell Biol* 26:1613-1622. [doi:10.1038/s41556-024-01469-w](https://doi.org/10.1038/s41556-024-01469-w)
  Consensus resource and rank aggregate, run per donor to compare inflamed CD with Healthy for secreted ligands the knockout cannot test (`src/ibd/ligand_receptor.py`, `results/ligand_receptor.csv`).

## Planned


- **Browaeys et al. (2020).** NicheNet: modeling intercellular communication by linking ligands to target genes. *Nat Methods* 17:159–162. [doi:10.1038/s41592-019-0667-5](https://doi.org/10.1038/s41592-019-0667-5)
  Not used yet. Ligand-receptor pairs are now scored with LIANA (above); NicheNet's ligand-to-target-gene step, which would test whether receiver cells show the downstream response, is still planned.
