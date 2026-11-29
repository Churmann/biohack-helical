# biohack-helical

## Submission: IBD top 100 targets

The submitted list is **`results/top100_final_e.csv`** (rank, gene), with its rationale in **`results/rationale_final_e.md`**. Scores, the rule that placed each gene, and its evidence are in `results/top100_final_e_details.csv`.

The list is rebuilt in one step from the evidence tables, an admission list and two stated ordering rules:

```bash
python src/build_final.py
```

`results/overrides.csv` holds only admission decisions: 22 rows, each an `add` or a `drop` against the v4 pool (`results/top100_v4_details.csv`), with its reason and source, and no placements. Added genes must pass their checks (a verified IBD trial for clinical genes; Open Targets genetic association > 0.5 and ≥ 10% of a focus cell type for genetic risk genes), or the build stops. The order then comes from two rules, and the score decides everywhere else:

| Ranks | Rule |
|---|---|
| 1–25 | (a) Approved and Phase 3 targets by mechanism, in their established order of clinical use: anti-TNF (1), IL-23/IL-12 (2–5), TL1A (6), JAK (7–10), integrin (11–13), S1P (14–16), corticosteroid (17), 5-ASA (18–21), antimetabolite (22–25: IMPDH1, IMPDH2, PPAT, DHFR); by score + knockout bonus within each mechanism. A gene's mechanism is the first one listed for it in `results/clinical_targets.csv` |
| 26–30 | (b) Genetic block: the five drugless IBD risk genes with the strongest Open Targets genetic association (NOD2, GPR35, IL10RA, SMAD3, ADCY7) |
| 31–86 | Other clinical targets, by score + knockout bonus |
| 87–100 | Non-clinical genes (genetic risk, replicated disease DE), by score + knockout bonus |

final_e holds final_d's 100 genes except one admission change: IL6 and IL6ST (olamkicept, IL-6 trans-signalling, met its primary endpoint in Phase 2, NCT03235752) replace MAPK14 (p38 inhibitors; doramapimod failed in Crohn's disease) and SIK2 (GLPG3970 missed its primary endpoint in UC, NCT04577794). The staged history of hand decisions behind the earlier lists (v4b to final_d) is kept unchanged in `results/overrides_staged_history.csv`; `git checkout c9c2b3a -- src/build_final.py results/overrides.csv` restores the staged builder.

### How we got here

- **v1**: first submission. Clinical targets scored by trial phase + data support, plus replicated disease-DE genes (`src/ibd/submission_v1.py`; changes: `results/top100_v1_swaps.csv`).
- **v2**: clinical-first. Adds the convergent knockout bonus, places TL1A/IL23R after the approved core, and adds genetic risk and fibrosis genes (`src/build_v2.py`; changes: `results/top100_v2_changes.csv`).
- **v3**: higher clinical share. Demotes targets with no real IBD trial and adds verified trial targets (`src/build_v3.py`; changes: `results/top100_v3_changes.csv`).
- **v4 / v4b**: genetics-forward test submission, which scored 2nd on the leaderboard. v4 drops antimetabolite and calcineurin targets for IL10 and genetic risk genes. v4b orders the same genes by tier, with the genetic risk block at 21–25 (`src/build_v4.py`, `src/build_v4b.py`; changes: the `v3_rank` / `v4_rank` and `rank_change` columns of `results/top100_v4_details.csv` and `results/top100_v4b_details.csv`).
- **final**: v4b plus two coverage swaps. NR1H4 (FXR agonist LY4395089, Phase 2 in Crohn's disease) replaces CD14, and GPR35 (IBD genetic risk gene, 0.94) replaces FCGR2A. Two other planned swaps (NFE2L2, FZD5) were not made because their drugs have no registered trial (`src/build_final.py --stage final` at c9c2b3a; changes: `final`-stage rows of `results/overrides_staged_history.csv`, and the `v4b_rank` / `rank_change` columns of `results/top100_final_details.csv`).
- **final_b**: final plus the established IBD antimetabolite targets that v4 had dropped. IMPDH1 and IMPDH2 (thioguanine, mycophenolate), PPAT (azathioprine/6-MP) and DHFR (methotrexate) are placed by score like every other trial target: IMPDH1, IMPDH2 and PPAT at 27–29 and DHFR at 54. IRF1, JUNB, CTSK and SMAD3 make room for them (`src/build_final.py --stage final_b` at c9c2b3a; changes: `final_b`-stage rows of `results/overrides_staged_history.csv`, and the `final_rank` / `rank_change_vs_final` columns of `results/top100_final_b_details.csv`).
- **final_c** (alternative, not submitted): final_b with clinical targets in the last slots. MS4A1 (rituximab, Phase 2/3 in ulcerative colitis, NCT00261118), TLR9 (cobitolimod, Phase 3 in ulcerative colitis, NCT04985968) and PDE4C (tetomilast, Phase 3 in ulcerative colitis, NCT00064441) replace the genetic risk genes LRRK2, PTPN22 and TNFAIP3 at 94–96 (`src/build_final.py --stage final_c` at c9c2b3a; changes: `final_c`-stage rows of `results/overrides_staged_history.csv`, and the `final_b_rank` / `rank_change_vs_final_b` columns of `results/top100_final_c_details.csv`).
- **final_d**: final_b with clinical and genetic evidence balanced in the last slots. Seven Phase 2 trial targets with no knockout hit (OSM, IL6, IL6ST, IL1A, CX3CL1, PIKFYVE, NLRP3) make room for seven IBD genetic risk genes, each with Open Targets genetic association > 0.5 and ≥ 10% of a focus cell type: FCGR2A, FOSL2, NFKBIA, ADCY7, IRF8, ADAM17 and SMAD3. FCGR2A and SMAD3 return after being dropped in final and final_b (`src/build_final.py --stage final_d` at c9c2b3a; changes: `final_d`-stage rows of `results/overrides_staged_history.csv`, and the `final_b_rank` / `rank_change_vs_final_b` columns of `results/top100_final_d_details.csv`).
- **final_e** (submitted): final_d's genes, with IL6 and IL6ST (positive Phase 2 readout) admitted in place of MAPK14 and SIK2 (failed IBD trials), ordered by two stated rules instead of hand placements. Rule (a) puts the approved and Phase 3 mechanisms in their established order of clinical use, by score within each mechanism; rule (b) puts the five drugless genetic risk genes with the strongest Open Targets genetic association next. `overrides.csv` shrinks from 71 staged rows to the 22 admission decisions (`src/build_final.py`; changes: the `final_d_rank` / `rank_change_vs_final_d` and `rule` columns of `results/top100_final_e_details.csv`).

Ranks 1–25 are identical in v4b, final, final_b, final_c and final_d; ranks 1–93 are identical in final_b and final_c. final_e reorders ranks 1–30 by rule; all of final_d's top 20 stay in its top 21.

## Single-cell embedding pipeline (`src/scpipe`)

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Churmann/biohack-helical/blob/master/notebooks/demo.ipynb)

A small pipeline for probing single-cell foundation-model embeddings, built on [helical](https://github.com/helicalAI/helical). It takes an AnnData file of raw counts and embeds the cells with **Geneformer** or **scGPT**. It then scores the embeddings with a logistic-regression probe against a **PCA baseline**, using a donor-aware train/test split.

## What it does

`src/scpipe` has five functions:

| Function | What it does |
|---|---|
| `load_data(path)` | Reads an `.h5ad` file. Rejects matrices that are not raw integer counts, finds the Ensembl gene IDs (in `var_names` or a `var` column), strips version suffixes, and stores them in `var["ensembl_id"]`. |
| `summarise_design(adata, label_col, group_col)` | Prints cells per label, per donor/sample, and label × donor. Warns when a label is too small to split, when there are too few donors for a donor split, or when a label occurs in only one donor. |
| `embed(adata, model_name)` | `"geneformer"`, `"scgpt"` (via helical) or `"pca"` (baseline). Caches each result to `data/<model>_<hash>.npy`. The hash covers the model, its settings, the cells, the genes and the counts, so the same input is never embedded twice. |
| `evaluate(embeddings, labels, groups)` | Standardised logistic regression. Uses `GroupShuffleSplit` by donor when there are at least two donors, and a stratified split otherwise (with a warning). Reports accuracy, macro F1 and a confusion matrix. |
| `plot_umap(embeddings, labels)` | UMAP coloured by label. |

```python
import sys; sys.path.insert(0, "src")
from scpipe import load_data, summarise_design, embed, evaluate, plot_umap

adata = load_data("data/my_dataset.h5ad")
summarise_design(adata, label_col="cell_type", group_col="donor")
for model in ["pca", "geneformer", "scgpt"]:
    result = evaluate(embed(adata, model), adata.obs["cell_type"], groups=adata.obs["donor"])
```

## Input format

- An **AnnData** (`.h5ad`) file with cells in rows and genes in columns.
- **`X` must hold raw counts**: non-negative integers, not normalised or log-transformed. If your counts are in `adata.layers["counts"]` or `adata.raw`, move them into `X` first.
- **Ensembl gene IDs** (e.g. `ENSG00000141510`), either as `var_names` or as a `var` column. Geneformer's vocabulary is keyed on Ensembl IDs. Mapping gene symbols instead loses genes: only about 59% of pbmc3k's genes map. scGPT uses gene symbols; it takes them from `var_names` when those are symbols, and otherwise maps the Ensembl IDs.
- **Human genes.** Both models here are trained on human data.
- For `summarise_design` and `evaluate`: a label column in `obs` (e.g. cell type) and, ideally, a donor or sample column.

## Running locally

Python **3.12** is required (helical supports 3.12 only).

```bash
python -m venv .venv
# Windows: .venv\Scripts\activate    macOS/Linux: source .venv/bin/activate
pip install torch==2.10.0 --index-url https://download.pytorch.org/whl/cpu   # or a CUDA build, see below
pip install -r requirements.txt jupyter

python smoke_test_geneformer.py               # Geneformer on 200 pbmc3k cells -> (200, 512)
jupyter nbconvert --to notebook --execute --inplace notebooks/demo.ipynb
```

- **GPU:** install a CUDA build of torch 2.10.0 instead (e.g. `--index-url https://download.pytorch.org/whl/cu130`). The code picks CUDA automatically when it is available.
- **Downloads:** model weights go to `~/.cache/helical/models` on first use (set `CACHE_DIR_HELICAL_PREFIX` to change this). Datasets and embeddings go to `data/`.
- **SSL errors:** behind a proxy or antivirus that intercepts HTTPS, downloads can fail with `CERTIFICATE_VERIFY_FAILED`. Point `REQUESTS_CA_BUNDLE` at a CA bundle that includes your proxy's root certificate.
- **Runtime:** on a laptop CPU, embedding 400 cells takes about 7 minutes with Geneformer and 3–4 minutes with scGPT. Later runs load the cached embeddings in seconds.

## Running in Colab

> **Colab's latest runtime is Python 3.13, which helical 3.1.9 doesn't support. Use Runtime > Change runtime type > Runtime version 2026.01 (Python 3.12) with a T4 GPU.** The notebook's setup cell checks the Python version first and stops with this message if it isn't 3.12.

1. Open the notebook with the badge above and set the runtime as described above.
2. Choose **Runtime > Run all**. The first code cell:
   - checks for Python 3.12 and stops with the message above if the runtime is different;
   - clones this repository into `/content/biohack-helical`;
   - installs `requirements.txt`, with its output shown;
   - uninstalls Colab's preinstalled `torchvision` and `torchaudio` (explained below);
   - adds `src/` to the import path.

   Locally, only the version check runs.
3. If setup changed or removed any package that was already installed in the runtime, the cell lists the changes and stops. This includes `torch`, `torchvision`, `torchaudio`, and often `numpy`, `pandas` or `scipy`. Choose **Runtime > Restart session** and then **Run all** again. The second run finds nothing left to change and continues.

Notes:
- `requirements.txt` contains no CPU-only torch. helical pins `torch==2.10.0`. If Colab has a different version, pip installs the PyPI build of 2.10.0, which is a CUDA build, so the GPU is still used. That replacement is one of the changes that triggers the restart.
- Colab's preinstalled `torchvision` and `torchaudio` are built for Colab's own torch. After helical installs torch 2.10.0, loading Geneformer through transformers fails with `operator torchvision::nms does not exist`. The pipeline needs neither package, so the setup cell uninstalls both.
- The setup logic has been tested by simulating Colab locally, but not yet on Colab itself.

## Demo: pbmc3k

`notebooks/demo.ipynb` builds a labelled dataset from scanpy's `pbmc3k`: raw counts with Ensembl IDs, plus the Louvain cell-type labels from `pbmc3k_processed`, matched by barcode (2,638 cells). It drops cell types with fewer than 30 cells (Megakaryocytes, 15 cells) and takes a stratified subsample of 400 cells across 7 cell types. The test split holds 100 cells.

| Embedding | Dim | Accuracy (one split) | Macro F1 (one split) | Accuracy over 20 splits | Macro F1 over 20 splits | Beats PCA on the same split |
|---|---|---|---|---|---|---|
| PCA + logistic regression (baseline) | 50 | 0.86 | 0.70 | 0.872 ± 0.021 | 0.790 ± 0.068 | — |
| Geneformer (`gf-12L-38M-i4096`) | 512 | 0.95 | 0.94 | 0.928 ± 0.024 | 0.891 ± 0.053 | 20 / 20 (+5.6 pts) |
| scGPT (`scGPT_CP` checkpoint) | 512 | 0.86 | 0.82 | 0.890 ± 0.020 | 0.830 ± 0.053 | 15 / 20 (+1.8 pts) |

### Caveats

- **One donor.** All pbmc3k cells come from a single donor, so train and test share it and every score is optimistic. On multi-donor data `evaluate` splits by donor, which is the real test of transfer.
- **The labels favour the baseline.** The Louvain labels were produced by clustering a PCA of this same data, so the PCA baseline is partly scored on its own construction.
- **The sample is small.** It has 400 cells, of which 6 are dendritic cells, with 1–2 of those per test split. One misclassified rare cell moves macro F1 by about 0.14, so read the 20-split spread rather than a single split.
- **PCA sees every cell.** It is fitted on all 400 cells, test cells included (without labels). The foundation models embed each cell independently.
- **The embeddings are zero-shot** with a linear probe. No model was fine-tuned.

## Layout

```
src/scpipe/          pipeline (data.py, embed.py, evaluate.py, plotting.py)
notebooks/demo.ipynb pbmc3k demo, executed with outputs
src/ibd/             IBDverse DE, knockout screen, fine-tuning and v1 scripts
src/build_v2.py ... build_v4b.py   intermediate list versions
src/build_final.py   submitted final_e list, from results/overrides.csv (admissions) and two ordering rules
notebooks/ibd_pipeline.ipynb       IBD pipeline walkthrough, ending with the final list
results/             all outputs; submission = top100_final_e.csv + rationale_final_e.md
smoke_test_geneformer.py
requirements.txt
```

## IBDverse pseudobulk DE baseline (`src/ibd`)

Pseudobulk differential expression on the IBDverse terminal-ileum focus cells (fibroblasts, macrophages, monocytes), split by donor cohort (Discovery, then Replication). Run from the repo root, in order:

| Script | Output |
|---|---|
| `design_check.py` | `results/design_*.csv`: donors per label × condition × cohort, covariate confounding |
| `pseudobulk.py` | `data/pseudobulk_focus_by_donor_label.h5ad`: summed counts per donor × label |
| `de.py` | `results/de/*.csv.gz`, `results/de_runs.csv`: PyDESeq2, `~ age + sex + chip_version + condition` for Fibroblasts and Macrophages CD163-lo / CD163-hi / ITGA4+, with and without chip-b donors; plus inflammatory myeloid vs resident macrophages, paired by donor, in CD_inflamed donors |
| `abundance.py` | `results/abundance_inflammatory_myeloid_*.csv`: inflammatory myeloid share of all macrophages and monocytes per donor |
| `top100.py` | `results/replicated_hits.csv`, `results/top100_baseline.csv`: hits significant in Discovery and replicated, ranked by summed Stouffer z |
| `atlas_expression.py` | `data/atlas_expression_by_label.h5ad`: % expressing and mean CP10k per gene in all 57 cell types |
| `submission_v1.py` | `results/top100_v1.csv` (rank, gene) and `results/top100_v1_details.csv`: clinical targets from `results/clinical_targets.csv` scored by phase + data support, plus replicated disease-DE genes; `results/pathway_coverage_v1.csv` |
| `enrichment_v1.py` | `results/enrichment_v1.csv`, `results/figures/fig_d_enrichment_top15.png`: Reactome and GO BP over-representation in top100_v1 (gene-set GMTs from Enrichr's library download in `data/genesets/`; background = genes detected in ≥1% of cells of any cell type) |
| `figure_perturbation.py` | `results/figures/fig_e_perturbation_vs_nulls.png`: knockout shift against detection-binned nulls, Geneformer vs scGPT, convergent hits labelled |
| `figures_v1.py` | `results/figures/`: volcano plots (CD163-hi, fibroblasts), top100 composition and pathway coverage, PDE4B per donor |

`src/build_v2.py` adds model evidence from `results/perturbation_scores.csv` to the v1 scoring: genes at or above the 90th detection-binned null percentile with a positive shift towards Healthy in both Geneformer and scGPT get a bonus within their tier. It also moves TNFSF15 and IL23R directly after the core approved group, and swaps the weakest DE-only genes for IBD genetic risk genes (Open Targets genetic association > 0.5, `results/ot_genetic_association_v2.csv`) expressed in the focus cells. Weights are constants at the top of the file. It refuses to run until the scGPT columns exist; `--dry-run --models geneformer,pca` tests it now and writes to `data/v2_dryrun/`.

v2 is an intermediate version. `src/build_v3.py`, `src/build_v4.py` and `src/build_v4b.py` each build on the previous list and leave earlier files unchanged. `src/build_final.py` replaces that chain as the definition of the submitted list (see [Submission](#submission-ibd-top-100-targets)). In the submitted final_e list, the 0.75 knockout bonus moves 5 genes: RIPK1 up 21 ranks, CXCL10 20, IL1B 19, CD80 2 and ICAM1 1.

### Fine-tuned Geneformer classifiers

`finetune_build.py` writes the inputs and `finetune_eval.py` scores them. Geneformer (`gf-12L-38M-i4096`) was fine-tuned on the Helical platform to classify CD_inflamed vs Healthy cells, one model per cell type. Training used Discovery donors and testing used held-out Replication donors, with no donor in both. The settings were 3 epochs, learning rate 1e-4, 2 trainable layers and a constant learning-rate schedule (a linear schedule with a wrong `num_training_steps` drops the rate to zero after one batch). The platform returns a fine-tuned model as an embedder, so P(inflamed) comes from a logistic head fit on the training cells' fine-tuned embeddings. All models were tested on the same Replication cells (`results/finetune_classification.csv`):

| Cell type | Model | Accuracy | AUROC (95% CI, donor bootstrap) |
|---|---|---|---|
| CD163-hi macrophages | Fine-tuned Geneformer + LR | 0.751 | 0.813 (0.75–0.87) |
| | Frozen Geneformer + LR | 0.734 | 0.803 |
| | PCA + LR | **0.80** | **0.866** (0.80–0.92) |
| Fibroblasts | Fine-tuned Geneformer + LR | 0.723 | 0.768 (0.70–0.84) |
| | Frozen Geneformer + LR | 0.686 | 0.742 |
| | PCA + LR | **0.759** | **0.812** (0.72–0.89) |

Fine-tuning adds 0.01–0.03 AUROC over the frozen model, and the PCA baseline is better in both cell types. Dropping chip-b cells changes AUROC by under 0.01.

The earlier screen's genes and nulls were knocked out again, this time in Replication inflamed cells, and scored by the drop in P(inflamed) against detection-matched nulls (`results/finetune_ko_scores.csv`). Of the earlier screen's convergent CD163-hi hits, **NAMPT, JUNB and CXCL10** reproduce. Overall hit rates are close to the nulls' rate: 15 of 103 genes vs 8 of 99 nulls in CD163-hi, and 10 of 81 vs 9 of 99 in fibroblasts.

### Positive-control check of the knockout screens

`positive_control.py` tests whether genes with an Approved or Phase 3 IBD drug (`results/clinical_targets_scored.csv`) get higher knockout scores than the other tested genes and the random-gene nulls. The score is each knockout's detection-binned null percentile. Each cell gives AUROC (95% bootstrap CI over genes) and a one-sided p: Mann-Whitney, or a stratified permutation within DE strata. Cell types are pooled (`results/model_positive_control.csv`):

| Model | vs other tested genes | Within DE strata | vs random-gene nulls | Non-DE positives vs nulls |
|---|---|---|---|---|
| Geneformer | 0.52 (0.44–0.60), p=0.27 | 0.54 (0.46–0.62), p=0.16 | 0.60 (0.53–0.67), p=0.0046 | 0.58 (0.50–0.65), p=0.026 |
| scGPT | 0.50 (0.42–0.58), p=0.53 | 0.49 (0.41–0.57), p=0.58 | 0.57 (0.49–0.65), p=0.021 | 0.55 (0.47–0.62), p=0.11 |
| PCA (shift) | 0.46 (0.38–0.54), p=0.82 | 0.49 (0.41–0.57), p=0.65 | 0.60 (0.52–0.67), p=0.0041 | 0.58 (0.50–0.66), p=0.019 |
| Fine-tuned Geneformer | 0.39 (0.30–0.49), p=0.99 | 0.41 (0.31–0.50), p=0.97 | 0.50 (0.40–0.59), p=0.54 | 0.49 (0.39–0.59), p=0.58 |
| PCA + LR | 0.41 (0.32–0.50), p=0.97 | 0.42 (0.33–0.52), p=0.95 | 0.50 (0.40–0.59), p=0.55 | 0.45 (0.35–0.56), p=0.84 |

No screen ranks known IBD drug targets above the other tested genes, with or without DE strata. Their edge over random-gene nulls is shared by all tested genes and by PCA, so knockout scores only reorder genes within a tier.

Groupings and thresholds are in `src/ibd/config.py`.

`notebooks/ibd_pipeline.ipynb` walks through the whole pipeline in order, loading the saved results (design, replicated DE, clinical target filtering, v1 scoring, the knockout screen, the intermediate top100_v2, fine-tuning, the positive-control check and, in section 10, the submitted `top100_final_e`) without recomputing anything.
