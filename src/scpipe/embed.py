"""Cell embeddings from foundation models (via helical) or a PCA baseline, cached on disk."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import anndata as ad
import numpy as np
import scipy.sparse as sp

DEFAULT_CACHE_DIR = Path(__file__).resolve().parents[2] / "data"

MODEL_SETTINGS = {
    "geneformer": {"model_name": "gf-12L-38M-i4096", "batch_size": 10, "emb_mode": "cell"},
    "scgpt": {"batch_size": 10, "emb_mode": "cell"},
    "pca": {"min_cells_per_gene": 3, "n_top_genes": 2000, "n_comps": 50, "target_sum": 1e4},
}


def _device() -> str:
    import torch

    return "cuda" if torch.cuda.is_available() else "cpu"


def _cache_key(adata: ad.AnnData, model: str, settings: dict) -> str:
    """Hash of everything the embedding depends on: model, settings, cells, genes, counts."""
    h = hashlib.sha256()
    h.update(json.dumps({"model": model, **settings}, sort_keys=True).encode())
    h.update("\n".join(map(str, adata.obs_names)).encode())
    gene_ids = adata.var["ensembl_id"] if "ensembl_id" in adata.var else adata.var_names
    h.update("\n".join(map(str, gene_ids)).encode())
    X = adata.X.tocsr() if sp.issparse(adata.X) else sp.csr_matrix(adata.X)
    for arr in (X.data.astype(np.float64), X.indices.astype(np.int64), X.indptr.astype(np.int64)):
        h.update(np.ascontiguousarray(arr).tobytes())
    return h.hexdigest()[:16]


def _embed_geneformer(adata: ad.AnnData, settings: dict) -> np.ndarray:
    from helical.models.geneformer import Geneformer, GeneformerConfig

    config = GeneformerConfig(
        model_name=settings["model_name"],
        batch_size=settings["batch_size"],
        emb_mode=settings["emb_mode"],
        device=_device(),
    )
    model = Geneformer(configurer=config)
    # Geneformer's vocabulary is Ensembl-keyed: use the IDs directly when we have them.
    gene_names = "ensembl_id" if "ensembl_id" in adata.var else "index"
    dataset = model.process_data(adata.copy(), gene_names=gene_names)
    return np.asarray(model.get_embeddings(dataset))


def _embed_scgpt(adata: ad.AnnData, settings: dict) -> np.ndarray:
    from helical.models.scgpt import scGPT, scGPTConfig

    model = scGPT(configurer=scGPTConfig(batch_size=settings["batch_size"], device=_device()))
    model.config["emb_mode"] = settings["emb_mode"]
    # scGPT's vocabulary is keyed on symbols; helical maps Ensembl IDs if that's all we have.
    gene_names = "gene_symbol" if "gene_symbol" in adata.var else (
        "ensembl_id" if "ensembl_id" in adata.var else "index"
    )
    dataset = model.process_data(adata.copy(), gene_names=gene_names)
    return np.asarray(model.get_embeddings(dataset))


def _embed_pca(adata: ad.AnnData, settings: dict) -> np.ndarray:
    import scanpy as sc

    a = adata.copy()
    # Drop near-empty genes first: seurat_v3's loess fit is singular on all-zero genes.
    sc.pp.filter_genes(a, min_cells=settings["min_cells_per_gene"])
    sc.pp.highly_variable_genes(a, n_top_genes=settings["n_top_genes"], flavor="seurat_v3")
    sc.pp.normalize_total(a, target_sum=settings["target_sum"])
    sc.pp.log1p(a)
    a = a[:, a.var["highly_variable"]].copy()
    sc.pp.scale(a, max_value=10)
    n_comps = min(settings["n_comps"], a.n_obs - 1, a.n_vars - 1)
    sc.pp.pca(a, n_comps=n_comps)
    return np.asarray(a.obsm["X_pca"])


_EMBEDDERS = {"geneformer": _embed_geneformer, "scgpt": _embed_scgpt, "pca": _embed_pca}


def embed(
    adata: ad.AnnData,
    model_name: str,
    cache_dir: str | Path = DEFAULT_CACHE_DIR,
) -> np.ndarray:
    """Return a (n_cells, dim) embedding, row-aligned with adata.obs_names.

    model_name: "geneformer", "scgpt" (both via helical) or "pca" (baseline on
    log-normalised highly variable genes). Expects raw counts, as checked by
    load_data. Results are cached as data/<model>_<hash>.npy, keyed on the model,
    its settings, the cell barcodes, the gene IDs and the count values, so the same
    input is never embedded twice and a different subset never reuses a stale file.
    """
    model = model_name.lower()
    if model not in _EMBEDDERS:
        raise ValueError(f"Unknown model '{model_name}'. Choose from {sorted(_EMBEDDERS)}.")
    settings = MODEL_SETTINGS[model]
    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    path = cache_dir / f"{model}_{_cache_key(adata, model, settings)}.npy"

    if path.exists():
        emb = np.load(path)
        print(f"{model}: loaded cached embeddings {emb.shape} from {path.name}")
    else:
        emb = _EMBEDDERS[model](adata, settings).astype(np.float32)
        np.save(path, emb)
        print(f"{model}: computed embeddings {emb.shape}, cached to {path.name}")

    if emb.shape[0] != adata.n_obs:
        raise ValueError(f"{model} returned {emb.shape[0]} rows for {adata.n_obs} cells.")
    return emb
