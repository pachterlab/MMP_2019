"""Shared corrections for the 2019 pipeline and Python 3 reconstruction (2026-12-28)."""
from __future__ import division

import numpy as np


def impute_rows(values, training):
    """Fill missing features by row. Columns selected by training supply the means."""
    x = np.array(values, dtype=float, copy=True)
    if x.ndim != 2:
        raise ValueError("Expected a features-by-samples matrix")
    row, col = np.where(np.isnan(x))
    if len(row):
        observed = x[:, training]
        if np.isnan(observed).all(axis=1).any():
            raise ValueError("A feature is missing in every training sample")
        # NumPy pairs row[i] with col[i]. DataFrame.iloc[row, col] selects a rectangle.
        x[row, col] = np.nanmean(observed, axis=1)[row]
    return x


def impute_split(train, held):
    """Return two new labeled frames with training means applied to both."""
    if not train.index.equals(held.index):
        raise ValueError("Training and held-out features must be in the same order")
    if len(train.columns.intersection(held.columns)):
        raise ValueError("Training and held-out samples overlap")
    if not (train.isnull().values.any() or held.isnull().values.any()):
        return train.copy(), held.copy()
    n = train.shape[1]
    x = impute_rows(np.hstack((train.values, held.values)), slice(None, n))
    return (train.__class__(x[:, :n], index=train.index, columns=train.columns),
            held.__class__(x[:, n:], index=held.index, columns=held.columns))


def best_position(scores):
    """SI-7. Return the original row position, excluding incomplete candidates."""
    a = np.asarray(scores, dtype=float)
    if a.ndim != 2 or a.shape[1] == 0:
        raise ValueError("Expected candidates by validation folds")
    eligible = np.flatnonzero(np.isfinite(a).all(axis=1))
    if not len(eligible):
        raise ValueError("No candidate completed all validation folds")
    while True:
        values = a[eligible]
        mean = values.mean(axis=1)
        sd = values.std(axis=1, ddof=0)
        best = mean.argmax()
        lo, hi = mean - sd, mean + sd
        inside = (lo > lo[best]) & (hi < hi[best])
        if not inside.any():
            return int(eligible[best])
        eligible = eligible[inside]
