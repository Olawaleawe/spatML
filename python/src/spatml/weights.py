"""Neighbourhoods and spatial weights."""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp

from ._utils import coords, dist_matrix, is_geo, is_longlat, is_polygonal, resolve_var


@dataclass
class Neighbors:
    """List of neighbour indices (0-based) for each observation."""

    neighbours: list
    type: str
    k: int | None = None
    d: float | None = None
    coords: np.ndarray | None = field(default=None, repr=False)

    @property
    def n(self) -> int:
        return len(self.neighbours)

    @property
    def cardinality(self) -> np.ndarray:
        return np.array([len(v) for v in self.neighbours])

    def __repr__(self) -> str:
        c = self.cardinality
        s = (f"<spatml Neighbors>\n  Type            : {self.type}\n"
             f"  Observations    : {self.n}\n  Links           : {c.sum()}\n"
             f"  Avg. neighbours : {c.mean():.2f} (min {c.min()}, max {c.max()})")
        if (c == 0).any():
            s += f"\n  Islands         : {(c == 0).sum()}"
        return s


def neighbors(x, type: str = "queen", k: int = 4, d: float | None = None,
              symmetric: bool = False) -> Neighbors:
    """Build neighbours: ``queen``/``rook`` contiguity, ``knn`` or ``distance`` band.

    Mirrors ``spat_neighbors()`` in the R package.
    """
    type = type.lower()
    cc = coords(x)
    n = len(cc)
    if type in ("queen", "rook"):
        if not is_polygonal(x):
            raise ValueError("contiguity neighbours require polygon geometries; "
                             "use type='knn' or 'distance' for points.")
        geoms = x.geometry.reset_index(drop=True)
        sindex = geoms.sindex
        pattern = "F***T****" if type == "queen" else "F***1****"
        nb = []
        for i, g in enumerate(geoms):
            cand = sindex.query(g, predicate="intersects")
            out = [int(j) for j in cand
                   if j != i and g.relate_pattern(geoms.iloc[j], pattern)]
            nb.append(sorted(out))
    elif type in ("knn", "distance"):
        D = dist_matrix(cc, cc, is_longlat(x))
        np.fill_diagonal(D, np.inf)
        if type == "knn":
            k = int(k)
            if k < 1 or k >= n:
                raise ValueError("'k' must be between 1 and n - 1.")
            nb = [sorted(np.argsort(D[i], kind="stable")[:k].tolist()) for i in range(n)]
            if symmetric:
                for i in range(n):
                    for j in list(nb[i]):
                        if i not in nb[j]:
                            nb[j] = sorted(nb[j] + [i])
        else:
            if d is None or d <= 0:
                raise ValueError("'d' must be a positive distance.")
            nb = [np.flatnonzero(D[i] <= d).tolist() for i in range(n)]
    else:
        raise ValueError("type must be 'queen', 'rook', 'knn' or 'distance'.")
    return Neighbors(nb, type, k if type == "knn" else None, d, cc)


class Weights:
    """Spatial weights stored as a sparse matrix plus neighbour lists."""

    def __init__(self, nb: Neighbors, style: str = "W"):
        style = style.upper()
        if style not in ("W", "B", "C"):
            raise ValueError("style must be 'W', 'B' or 'C'.")
        card = nb.cardinality
        n = nb.n
        if (card == 0).any():
            warnings.warn(f"{(card == 0).sum()} observation(s) without neighbours "
                          "receive zero weights.", stacklevel=2)
        if style == "W":
            wts = [np.full(k, 1.0 / k) if k else np.zeros(0) for k in card]
        elif style == "B":
            wts = [np.ones(k) for k in card]
        else:
            tot = card.sum()
            wts = [np.full(k, n / tot) for k in card]
        self.neighbours = [list(v) for v in nb.neighbours]
        self.weights = wts
        self.style = style
        self.n = n
        self.type = nb.type
        rows = np.repeat(np.arange(n), card)
        cols = np.concatenate([np.asarray(v, dtype=int) for v in self.neighbours]) \
            if card.sum() else np.zeros(0, int)
        vals = np.concatenate(wts) if card.sum() else np.zeros(0)
        self.sparse = sp.csr_matrix((vals, (rows, cols)), shape=(n, n))

    @property
    def dense(self) -> np.ndarray:
        return self.sparse.toarray()

    def lag(self, x) -> np.ndarray:
        return self.sparse @ np.asarray(x, dtype=float)

    def __repr__(self) -> str:
        nnz = self.sparse.nnz
        return (f"<spatml Weights>\n  Neighbour type  : {self.type}\n"
                f"  Style           : {self.style}\n  Observations    : {self.n}\n"
                f"  Non-zero links  : {nnz} ({100 * nnz / self.n ** 2:.2f}% of n^2)\n"
                f"  Sum of weights  : {self.sparse.sum():.2f}")


def weights(nb, style: str = "W", **kwargs) -> Weights:
    """Spatial weights from a :class:`Neighbors` object or directly from geometry."""
    if not isinstance(nb, Neighbors):
        nb = neighbors(nb, **kwargs)
    return Weights(nb, style)


def default_weights(x) -> Weights:
    if not is_geo(x):
        raise ValueError("'w' must be supplied when the data have no geometry.")
    if is_polygonal(x):
        return Weights(neighbors(x, "queen"))
    return Weights(neighbors(x, "knn", k=min(6, len(x) - 1)))


def as_weights(w, x=None) -> Weights:
    if w is None:
        return default_weights(x)
    if isinstance(w, Neighbors):
        return Weights(w)
    if isinstance(w, Weights):
        return w
    raise TypeError("'w' must be a spatml Weights object (see spatml.weights()).")


def spatial_lag(x, w=None, var=None) -> np.ndarray:
    """Spatially lagged values ``W x``."""
    v, parent = resolve_var(x, var)
    w = as_weights(w, parent if parent is not None else x)
    if len(v) != w.n:
        raise ValueError("length of 'x' does not match 'w'.")
    return w.lag(v)
