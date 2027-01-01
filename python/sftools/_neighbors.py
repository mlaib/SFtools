"""Distance from each point to its nearest other point."""
import numpy as np


def _fastdist():
    try:
        import fastdist
    except ImportError:
        return None
    # The package "fastdist" on PyPI is a different project, without `knn`.
    return fastdist if hasattr(fastdist, "knn") else None


def _scipy_tree():
    try:
        from scipy.spatial import cKDTree
    except ImportError:
        return None
    return cKDTree


def backend():
    """Name of the nearest-neighbor method in use: "fastdist", "scipy" or "numpy"."""
    if _fastdist() is not None:
        return "fastdist"
    if _scipy_tree() is not None:
        return "scipy"
    return "numpy"


def _brute(x):
    """Plain search in blocks of rows. The distance matrix is not stored."""
    n = len(x)
    out = np.empty(n)
    sq = np.einsum("ij,ij->i", x, x)
    step = max(1, (1 << 24) // max(n, 1))
    for s in range(0, n, step):
        e = min(s + step, n)
        d = sq[s:e, None] + sq[None, :] - 2.0 * (x[s:e] @ x.T)
        d[np.arange(e - s), np.arange(s, e)] = np.inf
        j = d.argmin(axis=1)
        # The selected pair is computed again without cancellation.
        diff = x[s:e] - x[j]
        out[s:e] = np.sqrt(np.einsum("ij,ij->i", diff, diff))
    return out


def nearest_distance(x, threads=0):
    """Euclidean distance from each row of `x` to its nearest other row.

    The search uses the package `fastdist` when it is installed
    (https://github.com/mlaib/fastdist): exact, and on several threads.
    Otherwise it uses a k-d tree of SciPy, or a plain NumPy search. The
    NumPy search selects the neighbor with a formula that can choose
    another neighbor at an almost equal distance.

    Parameters
    ----------
    x : array of shape (n, d), n >= 2
    threads : int
        Number of threads for `fastdist` and SciPy (0 = all available).
    """
    x = np.ascontiguousarray(x, dtype=np.float64)
    if x.ndim == 1:
        x = x[:, None]
    if x.ndim != 2 or len(x) < 2:
        raise ValueError("x must have 2 dimensions and at least 2 rows")
    fd = _fastdist()
    if fd is not None:
        _, dist = fd.knn(x, 1, threads=threads)
        return np.asarray(dist).reshape(-1)
    tree = _scipy_tree()
    if tree is not None:
        dist, _ = tree(x).query(x, k=2, workers=threads if threads > 0 else -1)
        return dist[:, 1]
    return _brute(x)
