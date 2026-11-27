"""Linear-probe evaluation of embeddings with a donor-aware split."""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, confusion_matrix, f1_score
from sklearn.model_selection import GroupShuffleSplit, StratifiedShuffleSplit
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


def split_indices(labels, groups=None, test_size: float = 0.25, seed: int = 0):
    """Train/test indices: by group (donor) when there are >= 2 groups, else stratified by label.

    Depends only on labels, groups, test_size and seed, so every embedding evaluated
    with the same arguments is scored on exactly the same cells.
    """
    labels = np.asarray(labels).astype(str)
    idx = np.arange(len(labels))
    if groups is not None and len(np.unique(groups)) >= 2:
        splitter = GroupShuffleSplit(n_splits=1, test_size=test_size, random_state=seed)
        train, test = next(splitter.split(idx, labels, groups=np.asarray(groups)))
        return train, test, "group"
    if groups is not None:
        warnings.warn(
            "Only one donor/sample group: falling back to a stratified split by cell. "
            "Train and test share a donor, so scores are optimistic.",
            stacklevel=3,
        )
    splitter = StratifiedShuffleSplit(n_splits=1, test_size=test_size, random_state=seed)
    train, test = next(splitter.split(idx, labels))
    return train, test, "stratified"


def evaluate(
    embeddings: np.ndarray,
    labels,
    groups=None,
    test_size: float = 0.25,
    seed: int = 0,
    verbose: bool = True,
) -> dict:
    """Fit standardised logistic regression on the train split and score the test split.

    Uses GroupShuffleSplit by donor/sample when `groups` has at least two values,
    otherwise a stratified split by label. Returns accuracy, macro F1, the
    confusion matrix (rows = true, columns = predicted) and the split indices.
    """
    X = np.asarray(embeddings)
    y = np.asarray(labels).astype(str)
    if len(X) != len(y):
        raise ValueError(f"{len(X)} embeddings but {len(y)} labels.")
    train, test, split_kind = split_indices(y, groups, test_size, seed)

    unseen = sorted(set(y[test]) - set(y[train]))
    if unseen:
        warnings.warn(f"Test labels absent from training data: {unseen}", stacklevel=2)

    clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=5000))
    clf.fit(X[train], y[train])
    pred = clf.predict(X[test])

    classes = sorted(set(y))
    cm = pd.DataFrame(
        confusion_matrix(y[test], pred, labels=classes),
        index=pd.Index(classes, name="true"),
        columns=pd.Index(classes, name="predicted"),
    )
    result = {
        "accuracy": accuracy_score(y[test], pred),
        "macro_f1": f1_score(y[test], pred, average="macro", labels=sorted(set(y[test])), zero_division=0),
        "confusion_matrix": cm,
        "split": split_kind,
        "n_train": len(train),
        "n_test": len(test),
        "train_idx": train,
        "test_idx": test,
        "model": clf,
    }
    if verbose:
        print(
            f"{split_kind} split, {len(train)} train / {len(test)} test cells: "
            f"accuracy {result['accuracy']:.3f}, macro F1 {result['macro_f1']:.3f}"
        )
    return result
