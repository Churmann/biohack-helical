"""Sum raw counts of focus cells per donor x label, streaming X in row blocks.

Writes data/pseudobulk_focus_by_donor_label.h5ad: one row per (donor, label), integer counts,
obs carrying n_cells and the donor-level metadata.
Usage: python src/ibd/pseudobulk.py [--max-rows N]   (N limits the rows read, for a quick test)
"""

import argparse

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

from config import ATLAS, FOCUS_LABELS, PSEUDOBULK

DONOR_COLS = ["individual_id", "condition", "cohort", "disease_status", "sex", "age_binned_10",
              "atlas", "bead_version", "chip_version", "bead_lot", "chip_lot", "enzyme_lot_BLP", "gem_lot"]
BLOCK = 20_000


def main(max_rows: int | None = None):
    backed = ad.read_h5ad(ATLAS, backed="r")
    obs, var = backed.obs.copy(), backed.var.copy()
    backed.file.close()
    n_rows = len(obs) if max_rows is None else min(max_rows, len(obs))
    obs = obs.iloc[:n_rows]

    is_focus = obs.label.isin(FOCUS_LABELS).to_numpy()
    key = obs.individual_id.astype(str) + "|" + obs.label.astype(str)
    samples = pd.Index(sorted(key[is_focus].unique()))
    sample_of_row = np.where(is_focus, samples.get_indexer(key), -1)

    total = sp.csr_matrix((len(samples), var.shape[0]), dtype=np.float64)
    with h5py.File(ATLAS, "r") as f:
        X = f["X"]
        indptr = X["indptr"][: n_rows + 1]
        for start in range(0, n_rows, BLOCK):
            stop = min(start + BLOCK, n_rows)
            rows = sample_of_row[start:stop]
            if (rows >= 0).sum() == 0:
                continue
            lo, hi = indptr[start], indptr[stop]
            block = sp.csr_matrix((X["data"][lo:hi], X["indices"][lo:hi], indptr[start:stop + 1] - lo),
                                  shape=(stop - start, var.shape[0]))
            keep = np.flatnonzero(rows >= 0)
            agg = sp.csr_matrix((np.ones(len(keep)), (rows[keep], keep)),
                                shape=(len(samples), stop - start))
            total = total + agg @ block
            print(f"rows {stop:>7}/{n_rows}", flush=True)

    counts = total.toarray()
    if not np.allclose(counts, np.round(counts)):
        raise ValueError("Summed counts are not whole numbers; X is not raw counts.")

    meta = obs[is_focus].assign(sample=key[is_focus].values)
    sample_obs = meta.groupby("sample", observed=True)[DONOR_COLS].first().reindex(samples)
    sample_obs["label"] = [s.split("|", 1)[1] for s in samples]
    sample_obs["n_cells"] = meta.groupby("sample", observed=True).size().reindex(samples).values
    for c in sample_obs.columns:
        if sample_obs[c].dtype == object or isinstance(sample_obs[c].dtype, pd.CategoricalDtype):
            sample_obs[c] = sample_obs[c].astype(str)

    pb = ad.AnnData(X=sp.csr_matrix(np.round(counts).astype(np.int32)), obs=sample_obs, var=var)
    pb.var["gene_ids"] = pb.var["gene_ids"].astype(str)
    out = PSEUDOBULK if max_rows is None else PSEUDOBULK.with_name(PSEUDOBULK.stem + "_test.h5ad")
    pb.write_h5ad(out)
    print(f"wrote {out}: {pb.shape[0]} donor x label samples, {meta.shape[0]} cells")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--max-rows", type=int)
    main(p.parse_args().max_rows)
