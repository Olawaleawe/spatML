"""Geostatistics: empirical variograms, model fitting and kriging."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy import optimize

from ._utils import as_formula, coords, dist_matrix, drop_geom, is_geo, is_longlat, is_polygonal


class Variogram(pd.DataFrame):
    """Empirical semivariogram (columns ``np``, ``dist``, ``gamma``)."""

    _metadata = ["cutoff", "width", "formula", "sample_var"]

    @property
    def _constructor(self):
        return Variogram

    def plot(self, **kw):
        from .viz import variogram_plot
        return variogram_plot(self, **kw)


def _geo_response(x, formula):
    d = drop_geom(x)
    f = as_formula(formula, d)
    y = f.y(d).to_numpy(float)
    if np.isnan(y).any():
        raise ValueError("missing values in the response are not allowed.")
    if f.terms:
        X = f.design(d).to_numpy(float)
        y = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
    return y


def variogram(x, formula: str, cutoff: float | None = None, width: float | None = None) -> Variogram:
    """Empirical semivariogram of the response (or of OLS residuals for a trend)."""
    if not is_geo(x):
        raise TypeError("'x' must be a GeoDataFrame.")
    z = _geo_response(x, formula)
    D = dist_matrix(coords(x), None, is_longlat(x))
    if cutoff is None:
        b = x.total_bounds
        cutoff = np.hypot(b[2] - b[0], b[3] - b[1]) / 3
    if width is None:
        width = cutoff / 15
    iu = np.triu_indices(len(z), 1)
    h = D[iu]
    g = ((z[:, None] - z[None, :]) ** 2)[iu] / 2
    keep = (h <= cutoff) & (h > 0)
    bins = np.ceil(h[keep] / width).astype(int)
    df = pd.DataFrame({"bin": bins, "h": h[keep], "g": g[keep]})
    agg = df.groupby("bin").agg(np=("h", "size"), dist=("h", "mean"), gamma=("g", "mean"))
    v = Variogram(agg.reset_index(drop=True).astype(float))
    v.cutoff, v.width, v.formula, v.sample_var = cutoff, width, formula, float(np.var(z, ddof=1))
    return v


def vgm(model: str, h, nugget: float, psill: float, range_: float):
    """Semivariance of an exponential, gaussian or spherical model."""
    h = np.asarray(h, float)
    hr = h / range_
    if model == "exponential":
        g = psill * (1 - np.exp(-hr))
    elif model == "gaussian":
        g = psill * (1 - np.exp(-hr ** 2))
    elif model == "spherical":
        g = np.where(hr < 1, psill * (1.5 * hr - 0.5 * hr ** 3), psill)
    else:
        raise ValueError(f"unknown variogram model '{model}'.")
    return np.where(h > 0, nugget + g, 0.0)


@dataclass
class VariogramFit:
    model: str
    params: dict
    effective_range: float
    sse: float
    variogram: Variogram = field(repr=False)
    candidates: pd.DataFrame | None = None

    def __repr__(self) -> str:
        pr = self.params
        s = (f"<spatml variogram model: {self.model}>\n"
             f"  nugget = {pr['nugget']:.4g}, partial sill = {pr['psill']:.4g}, "
             f"range = {pr['range']:.4g} (effective {self.effective_range:.4g})\n"
             f"  nugget-to-sill ratio = {pr['nugget'] / (pr['nugget'] + pr['psill']):.3f}")
        if self.candidates is not None:
            s += "\n  Candidates (weighted SSE):\n" + self.candidates.to_string(index=False)
        return s

    def covariance(self, h):
        sill = self.params["nugget"] + self.params["psill"]
        return sill - vgm(self.model, h, self.params["nugget"], self.params["psill"],
                          self.params["range"])

    def plot(self, **kw):
        from .viz import variogram_plot
        return variogram_plot(self.variogram, fit=self, **kw)


def fit_variogram(v: Variogram, model: str = "exponential", start: dict | None = None,
                  fix_nugget: float | None = None) -> VariogramFit:
    """Weighted least squares fit (Cressie weights) of a variogram model.

    ``model='auto'`` compares exponential, spherical and gaussian fits.
    """
    if model == "auto":
        fits = [fit_variogram(v, m, start, fix_nugget) for m in
                ("exponential", "spherical", "gaussian")]
        best = min(fits, key=lambda f: f.sse)
        best.candidates = pd.DataFrame({"model": [f.model for f in fits],
                                        "sse": [f.sse for f in fits]})
        return best
    h, g, npairs = v["dist"].to_numpy(), v["gamma"].to_numpy(), v["np"].to_numpy()
    st = start or {"nugget": g.min() * 0.5, "psill": max(g.max() - g.min() * 0.5, 1e-8),
                   "range": v.cutoff / 3}
    if fix_nugget is not None:
        st["nugget"] = fix_nugget

    def obj(pp):
        nug = max(np.exp(pp[0]) - 1e-12, 0) if fix_nugget is None else fix_nugget
        gm = vgm(model, h, nug, np.exp(pp[1]), np.exp(pp[2]))
        return float((npairs * ((g - gm) / gm) ** 2).sum())

    p0 = np.log([st["nugget"] + 1e-12, st["psill"], st["range"]])
    o = optimize.minimize(obj, p0, method="Nelder-Mead",
                          options={"maxiter": 5000, "xatol": 1e-10, "fatol": 1e-12})
    o = optimize.minimize(obj, o.x, method="BFGS")
    pars = {"nugget": max(np.exp(o.x[0]) - 1e-12, 0) if fix_nugget is None else fix_nugget,
            "psill": float(np.exp(o.x[1])), "range": float(np.exp(o.x[2]))}
    eff = {"exponential": 3, "gaussian": np.sqrt(3), "spherical": 1}[model] * pars["range"]
    return VariogramFit(model, pars, eff, float(o.fun), v)


def _krige_core(cc, y, F, c0, F0, fit, longlat):
    n, p = F.shape
    C = fit.covariance(dist_matrix(cc, cc, longlat))
    A = np.block([[C, F], [F.T, np.zeros((p, p))]])
    B = np.vstack([c0, F0.T])
    sol = np.linalg.solve(A, B)
    lam, mu = sol[:n], sol[n:]
    pred = lam.T @ y
    sill = fit.params["nugget"] + fit.params["psill"]
    v = sill - (lam * c0).sum(0) - (mu * F0.T).sum(0)
    return pred, np.maximum(v, 0)


def krige(x, formula: str, newdata, model: VariogramFit, block_size: int = 2000):
    """Ordinary (``z ~ 1``) or universal kriging (trend terms on the right)."""
    if not isinstance(model, VariogramFit):
        raise TypeError("'model' must be a VariogramFit.")
    d = drop_geom(x)
    f = as_formula(formula, d)
    y = f.y(d).to_numpy(float)
    F = f.design(d, intercept=True).to_numpy(float)
    F0all = f.design(drop_geom(newdata), intercept=True).to_numpy(float)
    cc, c0all = coords(x), coords(newdata)
    ll = is_longlat(x)
    m = len(c0all)
    pred, vv = np.empty(m), np.empty(m)
    for s in range(0, m, block_size):
        sl = slice(s, min(s + block_size, m))
        c0 = model.covariance(dist_matrix(cc, c0all[sl], ll))
        pred[sl], vv[sl] = _krige_core(cc, y, F, c0, F0all[sl], model, ll)
    out = newdata.copy()
    out["pred"], out["var"], out["se"] = pred, vv, np.sqrt(vv)
    out.attrs["krige_info"] = {"formula": f.text, "model": model.model,
                               "type": "ordinary" if F.shape[1] == 1 else "universal"}
    return out


def krige_cv(x, formula: str, model: VariogramFit) -> pd.DataFrame:
    """Leave-one-out kriging cross-validation (RMSE, MAE, ME, MSDR in ``.attrs``)."""
    d = drop_geom(x)
    f = as_formula(formula, d)
    y = f.y(d).to_numpy(float)
    F = f.design(d, intercept=True).to_numpy(float)
    cc, ll = coords(x), is_longlat(x)
    n = len(y)
    res = np.empty((n, 2))
    for i in range(n):
        keep = np.arange(n) != i
        c0 = model.covariance(dist_matrix(cc[keep], cc[[i]], ll))
        pr, vr = _krige_core(cc[keep], y[keep], F[keep], c0, F[[i]], model, ll)
        res[i] = pr[0], vr[0]
    out = pd.DataFrame({"observed": y, "pred": res[:, 0], "var": res[:, 1]})
    out["residual"] = out.observed - out.pred
    out["zscore"] = out.residual / np.sqrt(out["var"])
    out.attrs["metrics"] = {"RMSE": float(np.sqrt((out.residual ** 2).mean())),
                            "MAE": float(out.residual.abs().mean()),
                            "ME": float(out.residual.mean()),
                            "MSDR": float((out.zscore ** 2).mean())}
    return out


def make_grid(x, cellsize: float | None = None, clip: bool = True):
    """Regular grid of cell centres over the extent of ``x`` (optionally clipped)."""
    import geopandas as gpd
    b = x.total_bounds
    if cellsize is None:
        cellsize = max(b[2] - b[0], b[3] - b[1]) / 50
    gx = np.arange(b[0] + cellsize / 2, b[2], cellsize)
    gy = np.arange(b[1] + cellsize / 2, b[3], cellsize)
    X, Y = np.meshgrid(gx, gy)
    g = gpd.GeoDataFrame({"x": X.ravel(), "y": Y.ravel()},
                         geometry=gpd.points_from_xy(X.ravel(), Y.ravel()), crs=x.crs)
    if clip:
        area = x.union_all() if is_polygonal(x) else x.union_all().convex_hull
        g = g[g.intersects(area)].reset_index(drop=True)
    return g
