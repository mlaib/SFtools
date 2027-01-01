# sftools (Python)

Python version of the R package SFtools: unsupervised feature selection with the coverage measure (UfsCov). It gives the same selected features as the R package, and the same coverage values to 15 digits.

## Install

```bash
pip install "git+https://github.com/mlaib/SFtools#subdirectory=python"
```

The nearest-neighbor search uses the first of these that is installed:

1. [`fastdist`](https://github.com/mlaib/fastdist): exact, on several threads. Recommended for more than a few thousand points. It needs the Rust compiler to install:
   `pip install "git+https://github.com/mlaib/fastdist#subdirectory=python"`.
   The package named `fastdist` on PyPI is a different project.
2. SciPy (`cKDTree`).
3. A plain NumPy search.

`sftools.backend()` returns the method in use.

## Use

```python
import sftools

x, names = sftools.sim_data(1000, seed=1)       # 7 features, 4 of them redundant
res = sftools.ufs_cov(x, names=names)           # also accepts a pandas DataFrame

res.names      # features in the order of selection
res.values     # coverage measure after each step
res.selected   # features up to the smallest coverage measure
```

`sftools.coverage(x)` returns the coverage measure of a set of points.

## Test

```bash
pip install -e ".[test]"
pytest tests
```

The tests compare the result with the result of the R package on `inst/extdata/sim300.csv`.
