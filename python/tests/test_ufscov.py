"""The Python version gives the result of the R version 1.0.0 on a stored data set."""
import csv
import os

import numpy as np
import pytest

import sftools
from sftools import _neighbors

DATA = os.path.join(os.path.dirname(__file__), "..", "..", "inst", "extdata")


def load():
    with open(os.path.join(DATA, "sim300.csv")) as f:
        rows = list(csv.reader(f))
    names, x = rows[0], np.array(rows[1:], dtype=float)
    with open(os.path.join(DATA, "sim300_ufscov.csv")) as f:
        ref = list(csv.reader(f))[1:]
    return x, names, [r[0] for r in ref], np.array([float(r[1]) for r in ref])


def brute(x):
    d = np.sqrt(((x[:, None, :] - x[None, :, :]) ** 2).sum(axis=2))
    np.fill_diagonal(d, np.inf)
    return d.min(axis=1)


@pytest.fixture(params=["default", "scipy", "numpy"])
def method(request, monkeypatch):
    if request.param != "default":
        monkeypatch.setattr(_neighbors, "_exactdist", lambda: None)
    if request.param == "numpy":
        monkeypatch.setattr(_neighbors, "_scipy_tree", lambda: None)
    elif request.param == "scipy":
        pytest.importorskip("scipy")
    return sftools.backend()


def test_same_result_as_the_r_package(method):
    x, names, ref_names, ref_values = load()
    res = sftools.ufs_cov(x, threads=2, names=names)
    assert res.names == ref_names
    np.testing.assert_allclose(res.values, ref_values, rtol=1e-12)
    assert res.best == 2 and res.selected == ["z", "x2"]


def test_nearest_distance(method):
    rng = np.random.default_rng(0)
    for n, d in [(2, 1), (50, 1), (300, 3), (500, 12)]:
        x = rng.uniform(size=(n, d))
        np.testing.assert_allclose(sftools.nearest_distance(x, threads=2), brute(x), rtol=1e-12)
    # Duplicate points have a distance of 0.
    x = np.vstack([x, x[:5]])
    assert (sftools.nearest_distance(x)[-5:] == 0).all()


def test_constant_feature_and_inputs(method):
    x, names, ref_names, ref_values = load()
    res = sftools.ufs_cov(np.column_stack([x, np.ones(len(x))]), threads=2, names=names + ["k"])
    assert res.names == ref_names
    assert sftools.ufs_cov(x).names is None
    assert sftools.ufs_cov(x).order.tolist() == [names.index(n) for n in ref_names]
    with pytest.raises(ValueError):
        sftools.ufs_cov(x[:, 0])


def test_sim_data():
    x, names = sftools.sim_data(400, seed=1)
    assert x.shape == (400, 7) and len(names) == 7
    res = sftools.ufs_cov(x, names=names, threads=2)
    assert set(res.selected) <= {"x1", "x2", "z"} and "z" in res.selected
