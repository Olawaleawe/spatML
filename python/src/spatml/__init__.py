"""spatml: Spatial Statistics and Machine Learning in Python.

From spatial statistics to explainable and responsible geospatial AI. A Python
port of the R package spatML (Awe, 2026) with additional advanced visualisation.

>>> import spatml as sm
>>> nc = sm.load_nc_sids()
>>> w = sm.weights(nc)                      # queen contiguity, row-standardised
>>> sm.moran(nc, w, var="SID74")
"""

from .data import (list_datasets, load_meuse_grid, load_meuse_soil, load_nc_sids,
                   load_redwood_saplings)
from .weights import Neighbors, Weights, neighbors, spatial_lag, weights
from .autocorrelation import getis_ord, local_moran, moran, moran_scatter_data
from .disease import bym2, disease, scaled_icar, smooth
from .regression import gwr, sar
from .geostat import fit_variogram, krige, krige_cv, make_grid, variogram, vgm
from .spde import mesh, spde
from .points import clark_evans, kde, ppm, ppp, ripley, simulate
from .ml import compare, evaluate, features, folds, learners, spatial_ml
from .xai import explain, importance, lime, local_importance
from .responsible import aoa, audit, conformal, diagnostics, fairness, ffs
from . import viz

__version__ = "0.1.0"

__all__ = [
    "list_datasets", "load_meuse_grid", "load_meuse_soil", "load_nc_sids", "load_redwood_saplings",
    "Neighbors", "Weights", "neighbors", "spatial_lag", "weights",
    "getis_ord", "local_moran", "moran", "moran_scatter_data",
    "bym2", "disease", "scaled_icar", "smooth", "gwr", "sar",
    "fit_variogram", "krige", "krige_cv", "make_grid", "variogram", "vgm", "mesh", "spde",
    "clark_evans", "kde", "ppm", "ppp", "ripley", "simulate",
    "compare", "evaluate", "features", "folds", "learners", "spatial_ml",
    "explain", "importance", "lime", "local_importance",
    "aoa", "audit", "conformal", "diagnostics", "fairness", "ffs", "viz", "__version__",
]
