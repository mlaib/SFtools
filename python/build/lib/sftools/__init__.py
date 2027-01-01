"""Space filling based tools for data mining.

The main function is :func:`ufs_cov`, a filter algorithm for unsupervised
feature selection based on the coverage measure.

References
----------
M. Laib and M. Kanevski, A novel filter algorithm for unsupervised feature
selection based on a space filling measure, ESANN 2018, pp. 485-490.

M. Laib and M. Kanevski, A new algorithm for redundancy minimisation in
geo-environmental data, Computers & Geosciences 133 (2019) 104328.
"""
from ._neighbors import backend, nearest_distance
from ._ufscov import UfsCovResult, coverage, sim_data, ufs_cov

__version__ = "1.1.0"
__all__ = ["UfsCovResult", "backend", "coverage", "nearest_distance", "sim_data", "ufs_cov"]
