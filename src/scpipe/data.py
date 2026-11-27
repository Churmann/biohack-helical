"""Loading single-cell data and summarising its experimental design."""

from __future__ import annotations

import re
import warnings
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

ENSEMBL_GENE_RE = re.compile(r"^ENS[A-Z]{0,4}G\d{11}(\.\d+)?$")


def _ensembl_fraction(values) -> float:
    values = pd.Index(values).astype(str)
    if len(values) == 0:
        return 0.0
    return float(np.mean([bool(ENSEMBL_GENE_RE.match(v)) for v in values]))


def _check_raw_counts(adata: ad.AnnData) -> None:
    """Raise if X does not look like raw UMI/read counts."""
    values = adata.X.data if sp.issparse(adata.X) else np.asarray(adata.X).ravel()
    if values.size == 0:
        raise ValueError("Expression matrix is empty.")
    if np.any(values < 0):
        raise ValueError("X contains negative values; expected raw counts (scaled data?).")
    if not np.all(np.mod(values, 1) == 0):
        hint = " adata.raw is present; it may hold the counts." if adata.raw is not None else ""
        layers = [k for k in adata.layers.keys()]
        if layers:
            hint += f" Available layers: {layers}."
        raise ValueError(
            "X contains non-integer values; expected raw counts, not normalised or "
            f"log-transformed data.{hint}"
        )


def _resolve_gene_ids(adata: ad.AnnData) -> dict:
    """Ensure var['ensembl_id'] (version-stripped) exists and record the ID format."""
    names_frac = _ensembl_fraction(adata.var_names)
    info = {"var_names_ensembl_fraction": round(names_frac, 3)}

    if names_frac > 0.9:
        ensembl = pd.Index(adata.var_names).astype(str)
        info["ensembl_source"] = "var_names"
    else:
        candidates = {
            col: _ensembl_fraction(adata.var[col])
            for col in adata.var.columns
            if adata.var[col].dtype == object or isinstance(adata.var[col].dtype, pd.CategoricalDtype)
        }
        best = max(candidates, key=candidates.get, default=None)
        if best is not None and candidates[best] > 0.9:
            ensembl = pd.Index(adata.var[best]).astype(str)
            info["ensembl_source"] = f"var['{best}']"
        else:
            ensembl = None
            info["ensembl_source"] = None

    if names_frac < 0.1 and "gene_symbol" not in adata.var.columns:
        adata.var["gene_symbol"] = pd.Index(adata.var_names).astype(str)
        info["symbol_source"] = "var_names"
    elif "gene_symbol" in adata.var.columns:
        info["symbol_source"] = "var['gene_symbol']"
    else:
        info["symbol_source"] = None

    if ensembl is None:
        warnings.warn(
            "No Ensembl gene IDs found in var_names or any var column. Geneformer will map "
            "gene symbols to Ensembl IDs, which loses genes (on pbmc3k only ~59% map).",
            stacklevel=3,
        )
    else:
        versioned = ensembl.str.contains(".", regex=False).sum()
        stripped = ensembl.str.split(".", n=1).str[0]
        adata.var["ensembl_id"] = stripped.values
        info["versioned_ids_stripped"] = int(versioned)
        n_dup = int(stripped.duplicated().sum())
        info["duplicate_ensembl_ids"] = n_dup
        if n_dup:
            warnings.warn(f"{n_dup} duplicated Ensembl IDs in var.", stacklevel=3)
    return info


def load_data(path: str | Path) -> ad.AnnData:
    """Read an .h5ad file and check it is usable by the pipeline.

    Checks that X holds raw integer counts, and resolves gene identifiers:
    var['ensembl_id'] is filled from var_names or from a var column of Ensembl IDs
    (version suffixes stripped), and var['gene_symbol'] from var_names when those
    are symbols. What was found is stored in adata.uns['gene_id_format'].
    """
    path = Path(path)
    adata = ad.read_h5ad(path)
    if not adata.obs_names.is_unique:
        raise ValueError("obs_names (cell barcodes) are not unique.")
    _check_raw_counts(adata)
    adata.uns["gene_id_format"] = _resolve_gene_ids(adata)
    print(
        f"Loaded {path.name}: {adata.n_obs} cells x {adata.n_vars} genes; raw counts OK; "
        f"gene IDs: {adata.uns['gene_id_format']}"
    )
    return adata


def summarise_design(
    adata: ad.AnnData,
    label_col: str,
    group_col: str | None = None,
    min_cells: int = 30,
    min_groups: int = 3,
) -> pd.DataFrame:
    """Print cells per label and per donor/sample, and warn about unsplittable designs.

    Warns when a label has fewer than `min_cells` cells, when there are fewer than
    `min_groups` donors/samples (no meaningful group-aware split), when a donor has
    fewer than `min_cells` cells, and when a label occurs in only one donor (label
    and donor are confounded). Returns the label x group table of cell counts.
    """
    labels = adata.obs[label_col].astype(str)
    groups = (
        adata.obs[group_col].astype(str)
        if group_col is not None
        else pd.Series("all", index=adata.obs_names, name="group")
    )
    table = pd.crosstab(labels, groups, margins=True, margins_name="total")

    print(f"{adata.n_obs} cells, {labels.nunique()} labels in '{label_col}'", end="")
    print(f", {groups.nunique()} groups in '{group_col}'" if group_col else ", no group column")
    print("\nCells per label:")
    print(labels.value_counts().to_string())
    if group_col:
        print("\nCells per group:")
        print(groups.value_counts().to_string())
        print("\nLabel x group:")
        print(table.to_string())

    small_labels = labels.value_counts()[lambda s: s < min_cells]
    if len(small_labels):
        warnings.warn(
            f"Labels with fewer than {min_cells} cells are too small to split reliably: "
            f"{small_labels.to_dict()}",
            stacklevel=2,
        )
    if group_col is None or groups.nunique() < min_groups:
        found = "No donor/sample column given" if group_col is None else (
            f"Only {groups.nunique()} donor/sample group(s) in '{group_col}'"
        )
        warnings.warn(
            f"{found}; need at least {min_groups} for a group-aware split. Any split will "
            "be by cell, and scores will be optimistic.",
            stacklevel=2,
        )
    if group_col:
        small_groups = groups.value_counts()[lambda s: s < min_cells]
        if len(small_groups):
            warnings.warn(f"Groups with fewer than {min_cells} cells: {small_groups.to_dict()}", stacklevel=2)
        if groups.nunique() > 1:
            groups_per_label = pd.crosstab(labels, groups).gt(0).sum(axis=1)
            single = groups_per_label[groups_per_label == 1].index.tolist()
            if single:
                warnings.warn(
                    f"Labels found in only one group (confounded with donor/sample): {single}",
                    stacklevel=2,
                )
    return table
