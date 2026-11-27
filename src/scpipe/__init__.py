"""Single-cell embedding pipeline: load, inspect design, embed, evaluate, plot."""

from .data import load_data, summarise_design
from .embed import embed
from .evaluate import evaluate, split_indices
from .plotting import plot_umap

__all__ = ["load_data", "summarise_design", "embed", "evaluate", "split_indices", "plot_umap"]
