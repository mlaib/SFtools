"""UfsCov: unsupervised feature selection with the coverage measure."""
from dataclasses import dataclass
from typing import List, Optional

import numpy as np

from ._neighbors import nearest_distance


@dataclass
class UfsCovResult:
    """Result of :func:`ufs_cov`.

    Attributes
    ----------
    values : coverage measure after each step of the forward search.
    order : column numbers (from 0) of the features, in the order of selection.
    names : names of these features, when the data have column names.
    """

    values: np.ndarray
    order: np.ndarray
    names: Optional[List[str]] = None

    @property
    def best(self):
        """Number of features at the smallest coverage measure."""
        return int(np.nanargmin(self.values)) + 1

    @property
    def selected(self):
        """The features up to the smallest coverage measure (names, or column numbers)."""
        keep = self.order[: self.best]
        return [self.names[i] for i in range(self.best)] if self.names is not None else keep.tolist()


def coverage(x, threads=0):
    """Coverage measure of a set of points.

    The coefficient of variation of the distances to the nearest neighbor:
    ``sqrt(mean((g - mean(g))^2)) / mean(g)``. It is 0 for a regular grid.
    """
    x = np.asarray(x, dtype=np.float64)
    if np.isnan(x).any():
        return float("nan")
    g = nearest_distance(x, threads)
    mean = g.mean()
    with np.errstate(divide="ignore", invalid="ignore"):
        return float(np.sqrt(np.mean((g - mean) ** 2)) / mean)


def ufs_cov(data, threads=0, names=None):
    """UfsCov algorithm: sequential forward search with the coverage measure.

    Each feature is scaled to [0, 1]. Each step adds the feature that gives
    the smallest coverage measure together with the features already
    selected. The features after the smallest value of the measure are
    redundant.

    Parameters
    ----------
    data : array of shape (n, p), or a pandas DataFrame.
    threads : int
        Number of threads of the nearest-neighbor search (0 = all available).
    names : list of str, optional
        Names of the features. By default the column names of a DataFrame.

    Returns
    -------
    UfsCovResult

    Notes
    -----
    The algorithm does not deal with missing values. A constant feature is
    never selected. The computing time is quadratic in the number of points;
    the distance matrix is not stored.
    """
    if names is None and hasattr(data, "columns"):
        names = [str(c) for c in data.columns]
    x = np.asarray(data, dtype=np.float64)
    if x.ndim != 2:
        raise ValueError("data must have 2 dimensions: one row per point, one column per feature")
    p = x.shape[1]
    if names is not None and len(names) != p:
        raise ValueError("names must have one entry per feature")
    lo, hi = x.min(axis=0), x.max(axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        x = (x - lo) / (hi - lo)

    selected, values = [], []
    remaining = list(range(p))
    for _ in range(p):
        # The candidate is the first column, then the selected features.
        measures = np.array([coverage(x[:, [a] + selected], threads) for a in remaining])
        if np.isnan(measures).all():
            break
        best = int(np.nanargmin(measures))
        values.append(measures[best])
        selected.append(remaining.pop(best))
    order = np.array(selected, dtype=int)
    return UfsCovResult(np.array(values), order, [names[i] for i in selected] if names is not None else None)


def sim_data(n=1000, seed=None):
    """Simulated data set with 7 features, 4 of them redundant.

    Returns
    -------
    x : array of shape (n, 7)
    names : ["x1", "x2", "z", "r1", "r2", "r3", "r4"]
    """
    rng = np.random.default_rng(seed)
    z1 = rng.uniform(size=n)
    p = rng.uniform(0.0, 2.0 * np.pi, size=n)
    x1 = 16.0 * np.sin(p) ** 3
    x1 = (x1 - x1.min()) / (x1.max() - x1.min())
    x2 = np.sin(p) - np.sin(2 * p) - np.sin(3 * p)
    x2 = (x2 - x2.min()) / (x2.max() - x2.min())
    z = z1 * 2.0
    with np.errstate(divide="ignore"):
        r2 = np.log(x2 + x1) * 2.0
    cols = [x1, x2, z, np.sin(x1 + x2), r2, (x1 * x2) ** 2, 2.0 * x2 + 4.0 * x1**2]
    return np.column_stack(cols), ["x1", "x2", "z", "r1", "r2", "r3", "r4"]
