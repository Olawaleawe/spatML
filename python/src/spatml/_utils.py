"""Internal helpers shared across spatml modules."""

from __future__ import annotations

import re
from typing import Iterable

import numpy as np
import pandas as pd

try:  # geopandas is a core dependency, but keep imports soft for type checks
    import geopandas as gpd
except ImportError:  # pragma: no cover
    gpd = None

EARTH_RADIUS = 6371008.8


def is_geo(x) -> bool:
    """True when ``x`` is a GeoDataFrame or GeoSeries."""
    return gpd is not None and isinstance(x, (gpd.GeoDataFrame, gpd.GeoSeries))


def is_polygonal(x) -> bool:
    if not is_geo(x):
        return False
    gt = x.geometry.geom_type if isinstance(x, gpd.GeoDataFrame) else x.geom_type
    return bool(gt.astype(str).str.contains("Polygon").any())


def is_longlat(x) -> bool:
    if not is_geo(x) or x.crs is None:
        return False
    return bool(x.crs.is_geographic)


def coords(x) -> np.ndarray:
    """Return an (n, 2) array of coordinates.

    Polygons are represented by a point on their surface, as in the R package.
    Accepts GeoDataFrames, GeoSeries, (n, 2) arrays and data frames with
    columns ``x`` and ``y``.
    """
    if is_geo(x):
        g = x.geometry if isinstance(x, gpd.GeoDataFrame) else x
        if not (g.geom_type == "Point").all():
            g = g.representative_point()
        return np.column_stack([g.x.to_numpy(), g.y.to_numpy()]).astype(float)
    if isinstance(x, pd.DataFrame):
        if {"x", "y"}.issubset(x.columns):
            return x[["x", "y"]].to_numpy(dtype=float)
        raise ValueError("data frame must contain columns 'x' and 'y'.")
    arr = np.asarray(x, dtype=float)
    if arr.ndim == 2 and arr.shape[1] >= 2:
        return arr[:, :2]
    raise ValueError(
        "cannot extract coordinates: supply a GeoDataFrame, an (n, 2) array or a "
        "data frame with columns 'x' and 'y'."
    )


def dist_matrix(c1: np.ndarray, c2: np.ndarray | None = None, longlat: bool = False) -> np.ndarray:
    """Euclidean (or great-circle, metres) distance matrix."""
    c2 = c1 if c2 is None else c2
    if longlat:
        rad = np.pi / 180
        lat1, lat2 = c1[:, 1] * rad, c2[:, 1] * rad
        dlat = lat1[:, None] - lat2[None, :]
        dlon = c1[:, 0][:, None] * rad - c2[:, 0][None, :] * rad
        a = np.sin(dlat / 2) ** 2 + np.outer(np.cos(lat1), np.cos(lat2)) * np.sin(dlon / 2) ** 2
        return 2 * EARTH_RADIUS * np.arcsin(np.minimum(1, np.sqrt(a)))
    dx = c1[:, 0][:, None] - c2[:, 0][None, :]
    dy = c1[:, 1][:, None] - c2[:, 1][None, :]
    return np.sqrt(dx * dx + dy * dy)


def drop_geom(x) -> pd.DataFrame:
    if is_geo(x) and isinstance(x, gpd.GeoDataFrame):
        return pd.DataFrame(x.drop(columns=x.geometry.name))
    return pd.DataFrame(x)


def resolve_var(x, var=None):
    """Return (values, parent) for a numeric vector or a column of a frame."""
    if isinstance(x, pd.DataFrame):
        if var is None:
            raise ValueError("'var' must name a column when 'x' is a data frame.")
        if var not in x.columns:
            raise KeyError(f"column '{var}' not found.")
        v = pd.to_numeric(x[var], errors="raise").to_numpy(dtype=float)
        return v, x
    v = np.asarray(x, dtype=float).ravel()
    return v, None


def rng(seed):
    return np.random.default_rng(seed)


def pstars(p) -> list[str]:
    out = []
    for v in np.atleast_1d(p):
        if v is None or not np.isfinite(v):
            out.append("")
        elif v < 0.001:
            out.append("***")
        elif v < 0.01:
            out.append("**")
        elif v < 0.05:
            out.append("*")
        elif v < 0.1:
            out.append(".")
        else:
            out.append("")
    return out


def fmt(x, digits=4) -> str:
    return f"{x:.{digits}g}"


# --------------------------------------------------------------------------
# A small formula interface: "y ~ a + b", "y ~ .", "y ~ 1", "y ~ np.log(a)"
# --------------------------------------------------------------------------

_SAFE = {"np": np, "log": np.log, "sqrt": np.sqrt, "exp": np.exp, "abs": np.abs,
         "log1p": np.log1p}


def _eval_term(term: str, df: pd.DataFrame) -> pd.Series:
    term = term.strip()
    if term in df.columns:
        return df[term]
    if term.isidentifier() and term not in _SAFE:
        raise KeyError(f"column '{term}' not found in the data.")
    if re.fullmatch(r"I\((.*)\)", term):
        term = term[2:-1]
    env = dict(_SAFE)
    env.update({c: df[c] for c in df.columns if isinstance(c, str) and c.isidentifier()})
    try:
        val = eval(term, {"__builtins__": {}}, env)  # noqa: S307 - restricted namespace
    except Exception as exc:  # pragma: no cover - message path
        raise ValueError(f"cannot evaluate term '{term}': {exc}") from exc
    return pd.Series(np.asarray(val), index=df.index, name=term)


def _split_terms(rhs: str) -> list[str]:
    terms, depth, cur = [], 0, ""
    for ch in rhs:
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        if ch == "+" and depth == 0:
            terms.append(cur.strip())
            cur = ""
        else:
            cur += ch
    if cur.strip():
        terms.append(cur.strip())
    return terms


class Formula:
    """Parsed model formula with a reusable design-matrix builder."""

    def __init__(self, formula: str, data: pd.DataFrame | None = None,
                 exclude: Iterable[str] = ()):
        if "~" not in formula:
            raise ValueError("formula must have the form 'y ~ x1 + x2'.")
        lhs, rhs = formula.split("~", 1)
        self.text = formula.strip()
        self.response = lhs.strip() or None
        terms = _split_terms(rhs)
        self.intercept = True
        clean = []
        for t in terms:
            if t in ("1", ""):
                continue
            if t in ("0", "-1"):
                self.intercept = False
                continue
            if t.startswith("-"):
                self.intercept = not (t.replace(" ", "") == "-1") and self.intercept
                continue
            clean.append(t)
        if clean == ["."]:
            if data is None:
                raise ValueError("'.' in a formula needs data.")
            skip = set(exclude) | {self.response}
            clean = [c for c in data.columns if c not in skip]
        self.terms = clean
        self.levels: dict[str, list] = {}
        self.columns: list[str] | None = None

    # variables referenced on the right-hand side (raw column names)
    def variables(self, df: pd.DataFrame) -> list[str]:
        out = []
        for t in self.terms:
            if t in df.columns:
                out.append(t)
            else:
                for c in df.columns:
                    if isinstance(c, str) and re.search(rf"\b{re.escape(c)}\b", t):
                        out.append(c)
        return list(dict.fromkeys(out))

    def y(self, df: pd.DataFrame) -> pd.Series:
        if self.response is None:
            raise ValueError("formula has no response.")
        return _eval_term(self.response, df)

    def design(self, df: pd.DataFrame, intercept: bool | None = None) -> pd.DataFrame:
        """Model matrix with treatment-coded factors (levels learnt on first call)."""
        intercept = self.intercept if intercept is None else intercept
        cols = {}
        first = self.columns is None
        for t in self.terms:
            v = _eval_term(t, df)
            if v.dtype == object or isinstance(v.dtype, pd.CategoricalDtype) or v.dtype == bool \
                    or str(v.dtype) in ("str", "string"):
                if first or t not in self.levels:
                    lev = sorted(pd.unique(v.astype(str).dropna()))
                    self.levels[t] = lev
                lev = self.levels[t]
                vs = v.astype(str)
                for lv in lev[1:]:
                    cols[f"{t}{lv}"] = (vs == lv).astype(float).to_numpy()
            else:
                cols[t] = v.to_numpy(dtype=float)
        X = pd.DataFrame(cols, index=df.index)
        if intercept:
            X.insert(0, "(Intercept)", 1.0)
        if first:
            self.columns = list(X.columns)
        else:
            X = X.reindex(columns=self.columns, fill_value=0.0)
        return X

    def __repr__(self) -> str:
        return self.text


def as_formula(formula, data=None, exclude=()) -> Formula:
    if isinstance(formula, Formula):
        return formula
    return Formula(formula, data, exclude)


def complete_rows(df: pd.DataFrame, cols) -> np.ndarray:
    cols = [c for c in cols if c in df.columns]
    if not cols:
        return np.ones(len(df), dtype=bool)
    return df[cols].notna().all(axis=1).to_numpy()


def p_adjust(p, method="none"):
    """Holm, Bonferroni, Benjamini-Hochberg ('BH'/'fdr') or none."""
    p = np.asarray(p, dtype=float)
    if method in (None, "none"):
        return p
    n = np.sum(np.isfinite(p))
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    q = p[ok]
    o = np.argsort(q)
    if method == "bonferroni":
        r = np.minimum(1, q * n)
    elif method == "holm":
        adj = np.minimum(1, np.maximum.accumulate((n - np.arange(n)) * q[o]))
        r = np.empty(n)
        r[o] = adj
    elif method in ("BH", "fdr"):
        ps = q[o] * n / np.arange(1, n + 1)
        adj = np.minimum(1, np.minimum.accumulate(ps[::-1])[::-1])
        r = np.empty(n)
        r[o] = adj
    else:
        raise ValueError(f"unknown p_adjust method '{method}'.")
    out[ok] = r
    return out
