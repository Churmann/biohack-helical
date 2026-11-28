"""Per-label expression of every gene across all 57 atlas cell types.

Streams X in row blocks. For each label: cells, % of cells with >= 1 count, and mean CP10k.
Labels are summarised over all cells as subsampled; the non-focus labels were capped and
balanced across conditions, so these figures describe expression, not abundance.
Writes data/atlas_expression_by_label.h5ad (layers 'pct_expressing', 'mean_cp10k').
Usage: python src/ibd/atlas_expression.py
"""

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

from config import ATLAS, ROOT

OUT = ROOT / "data" / "atlas_expression_by_label.h5ad"
BLOCK = 20_000


def main():
    backed = ad.read_h5ad(ATLAS, backed="r")
    obs, var = backed.obs[["label", "category"]].copy(), backed.var.copy()
    backed.file.close()
    labels = pd.Index(sorted(obs.label.astype(str).unique()))
    lab = labels.get_indexer(obs.label.astype(str))
    n_genes = var.shape[0]
    nnz = np.zeros((len(labels), n_genes))
    cp10k = np.zeros((len(labels), n_genes))
    with h5py.File(ATLAS, "r") as f:
        X = f["X"]
        indptr = X["indptr"][:]
        for start in range(0, len(obs), BLOCK):
            stop = min(start + BLOCK, len(obs))
            lo, hi = indptr[start], indptr[stop]
            block = sp.csr_matrix((X["data"][lo:hi], X["indices"][lo:hi], indptr[start:stop + 1] - lo),
                                  shape=(stop - start, n_genes))
            lib = np.asarray(block.sum(1)).ravel()
            norm = sp.diags(1e4 / np.maximum(lib, 1)) @ block
            agg = sp.csr_matrix((np.ones(stop - start), (lab[start:stop], np.arange(stop - start))),
                                shape=(len(labels), stop - start))
            nnz += (agg @ (block > 0).astype(np.float64)).toarray()
            cp10k += (agg @ norm).toarray()
            print(f"rows {stop:>7}/{len(obs)}", flush=True)
    n_cells = np.bincount(lab, minlength=len(labels))
    lobs = pd.DataFrame({"n_cells": n_cells,
                         "category": obs.groupby(obs.label.astype(str)).category.first().reindex(labels).astype(str)},
                        index=labels)
    out = ad.AnnData(X=np.zeros((len(labels), n_genes), dtype=np.float32), obs=lobs, var=var[["gene_ids"]].astype(str))
    out.layers["pct_expressing"] = (100 * nnz / n_cells[:, None]).astype(np.float32)
    out.layers["mean_cp10k"] = (cp10k / n_cells[:, None]).astype(np.float32)
    out.write_h5ad(OUT)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
