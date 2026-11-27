"""Smoke test: Geneformer embeddings for 200 pbmc3k cells via helical."""

import scanpy as sc
import torch
from helical.models.geneformer import Geneformer, GeneformerConfig

N_CELLS = 200

# Raw counts; var_names are gene symbols, var["gene_ids"] holds Ensembl IDs.
adata = sc.datasets.pbmc3k()
adata = adata[:N_CELLS].copy()
print(f"Input: {adata.n_obs} cells x {adata.n_vars} genes")

device = "cuda" if torch.cuda.is_available() else "cpu"
config = GeneformerConfig(model_name="gf-12L-38M-i4096", batch_size=10, device=device)
geneformer = Geneformer(configurer=config)

# Use the Ensembl ID column: Geneformer's vocabulary is Ensembl-keyed.
dataset = geneformer.process_data(adata, gene_names="gene_ids")
embeddings = geneformer.get_embeddings(dataset)

print(f"Embedding shape: {embeddings.shape}")
assert embeddings.shape == (N_CELLS, 512), embeddings.shape
