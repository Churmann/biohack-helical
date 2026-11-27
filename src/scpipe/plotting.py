"""UMAP plots of embeddings."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np


def plot_umap(embeddings, labels, title: str | None = None, ax=None, seed: int = 0):
    """Scatter a 2-D UMAP of `embeddings` coloured by `labels`. Returns the Axes."""
    import umap

    coords = umap.UMAP(n_neighbors=15, min_dist=0.3, random_state=seed).fit_transform(np.asarray(embeddings))
    labels = np.asarray(labels).astype(str)
    if ax is None:
        _, ax = plt.subplots(figsize=(6, 5))
    cmap = plt.get_cmap("tab10" if len(set(labels)) <= 10 else "tab20")
    for i, lab in enumerate(sorted(set(labels))):
        mask = labels == lab
        ax.scatter(coords[mask, 0], coords[mask, 1], s=8, color=cmap(i), label=f"{lab} ({mask.sum()})")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("UMAP 1")
    ax.set_ylabel("UMAP 2")
    if title:
        ax.set_title(title)
    ax.legend(fontsize=7, markerscale=2, frameon=False, loc="best")
    return ax
