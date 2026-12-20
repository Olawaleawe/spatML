"""Point pattern analysis: intensity, Ripley's K/L, Clark-Evans, Poisson models, simulation."""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy import stats

from ._utils import coords, dist_matrix, is_geo, rng


@dataclass
class PointPattern:
    x: np.ndarray = field(repr=False)
    y: np.ndarray = field(repr=False)
    window: tuple

    @property
    def n(self) -> int:
        return len(self.x)

    @property
    def area(self) -> float:
        w = self.window
        return (w[1] - w[0]) * (w[3] - w[2])

    @property
    def intensity(self) -> float:
        return self.n / self.area

    def __repr__(self) -> str:
        w = self.window
        return (f"<spatml point pattern>\n  Points: {self.n}; window "
                f"[{w[0]:.4g}, {w[1]:.4g}] x [{w[2]:.4g}, {w[3]:.4g}]\n"
                f"  Intensity: {self.intensity:.4g} points per unit area")

    def plot(self, **kw):
        from .viz import point_pattern_plot
        return point_pattern_plot(self, **kw)


def ppp(x, coords_cols=("x", "y"), window=None) -> PointPattern:
    """Create a point pattern in a rectangular window ``(xmin, xmax, ymin, ymax)``."""
    if isinstance(x, PointPattern):
        return x
    if is_geo(x) or isinstance(x, np.ndarray):
        cc = coords(x)
    elif isinstance(x, pd.DataFrame):
        cc = x[list(coords_cols)].to_numpy(float)
    else:
        raise TypeError("unsupported input for 'x'.")
    if window is None:
        window = (cc[:, 0].min(), cc[:, 0].max(), cc[:, 1].min(), cc[:, 1].max())
    window = tuple(float(v) for v in window)
    if len(window) != 4 or window[1] <= window[0] or window[3] <= window[2]:
        raise ValueError("'window' must be (xmin, xmax, ymin, ymax).")
    inside = ((cc[:, 0] >= window[0]) & (cc[:, 0] <= window[1])
              & (cc[:, 1] >= window[2]) & (cc[:, 1] <= window[3]))
    if (~inside).any():
        warnings.warn(f"{(~inside).sum()} points outside the window were removed.", stacklevel=2)
        cc = cc[inside]
    return PointPattern(cc[:, 0], cc[:, 1], window)


def kde(x, bandwidth: float | None = None, n: int = 128, edge: bool = True) -> pd.DataFrame:
    """Gaussian kernel intensity on an ``n x n`` grid with edge correction."""
    pp = ppp(x)
    w = pp.window
    if bandwidth is None:
        bandwidth = np.mean([np.std(pp.x, ddof=1), np.std(pp.y, ddof=1)]) * pp.n ** (-1 / 6)
    gx = np.linspace(w[0], w[1], n)
    gy = np.linspace(w[2], w[3], n)
    kx = stats.norm.pdf(gx[:, None] - pp.x[None, :], scale=bandwidth)
    ky = stats.norm.pdf(gy[:, None] - pp.y[None, :], scale=bandwidth)
    lam = kx @ ky.T
    if edge:
        ex = stats.norm.cdf((w[1] - gx) / bandwidth) - stats.norm.cdf((w[0] - gx) / bandwidth)
        ey = stats.norm.cdf((w[3] - gy) / bandwidth) - stats.norm.cdf((w[2] - gy) / bandwidth)
        lam = lam / np.outer(ex, ey)
    out = pd.DataFrame({"x": np.tile(gx, n), "y": np.repeat(gy, n),
                        "intensity": lam.ravel(order="F")})
    out.attrs.update(bandwidth=bandwidth, window=w)
    out.attrs["points"] = np.column_stack([pp.x, pp.y])
    return out


def _kfun(px, py, r, w, area):
    n = len(px)
    dx = np.abs(px[:, None] - px[None, :])
    dy = np.abs(py[:, None] - py[None, :])
    d = np.sqrt(dx ** 2 + dy ** 2)
    with np.errstate(divide="ignore"):
        ew = area / (((w[1] - w[0]) - dx) * ((w[3] - w[2]) - dy))
    np.fill_diagonal(d, np.inf)
    o = np.argsort(d, axis=None, kind="stable")
    ds, es = d.ravel()[o], ew.ravel()[o]
    cs = np.cumsum(es)
    idx = np.searchsorted(ds, r, side="right")
    k = np.where(idx > 0, cs[np.maximum(idx - 1, 0)], 0.0)
    return area * k / (n * (n - 1))


def ripley(x, r=None, nsim: int = 99, seed=None) -> pd.DataFrame:
    """Ripley's K and Besag's L with translation edge correction and a CSR envelope."""
    pp = ppp(x)
    w = pp.window
    if r is None:
        r = np.arange(100) * (0.25 * min(w[1] - w[0], w[3] - w[2]) / 99)  # as R's seq()
    r = np.asarray(r, float)
    K = _kfun(pp.x, pp.y, r, w, pp.area)
    out = pd.DataFrame({"r": r, "K": K, "K_theo": np.pi * r ** 2, "L": np.sqrt(K / np.pi)})
    if nsim > 0:
        g = rng(seed)
        Ls = np.column_stack([np.sqrt(_kfun(g.uniform(w[0], w[1], pp.n), g.uniform(w[2], w[3], pp.n),
                                            r, w, pp.area) / np.pi) for _ in range(nsim)])
        out["L_lo"], out["L_hi"] = Ls.min(1), Ls.max(1)
    out.attrs.update(nsim=nsim, n=pp.n)
    return out


def clark_evans(x, alternative: str = "two.sided") -> dict:
    """Clark-Evans nearest-neighbour test of complete spatial randomness."""
    pp = ppp(x)
    D = dist_matrix(np.column_stack([pp.x, pp.y]))
    np.fill_diagonal(D, np.inf)
    nn = D.min(1)
    lam = pp.intensity
    Ed = 0.5 / np.sqrt(lam)
    se = 0.26136 / np.sqrt(pp.n * lam)
    R = nn.mean() / Ed
    z = (nn.mean() - Ed) / se
    p = {"two.sided": 2 * stats.norm.sf(abs(z)), "clustered": stats.norm.cdf(z),
         "regular": stats.norm.sf(z)}[alternative]
    return {"R": R, "z": z, "p_value": p, "mean_nn": nn.mean(), "expected_nn": Ed,
            "alternative": alternative, "nn": nn}


@dataclass
class PPMResult:
    trend: str
    coefficients: pd.DataFrame
    pattern: PointPattern = field(repr=False)
    nd: int = 64
    AIC: float = np.nan
    logLik: float = np.nan
    _beta: np.ndarray = field(default=None, repr=False)
    _design: object = field(default=None, repr=False)

    def intensity(self, x, y):
        X = self._design(np.asarray(x, float), np.asarray(y, float))
        return np.exp(X @ self._beta)

    def __repr__(self) -> str:
        return (f"<spatml Poisson point process model>\n  trend: {self.trend}; "
                f"points = {self.pattern.n}; dummy grid {self.nd} x {self.nd}\n"
                f"{self.coefficients.to_string(index=False, float_format=lambda v: f'{v:.4g}')}\n"
                f"  AIC = {self.AIC:.2f}")

    def plot(self, **kw):
        from .viz import ppm_plot
        return ppm_plot(self, **kw)


def ppm(x, trend: str = "~ x + y", covariates: dict | None = None, nd: int = 64) -> PPMResult:
    """Inhomogeneous Poisson process by Berman-Turner quadrature (log-linear trend).

    ``trend`` uses the variables ``x``, ``y`` and any functions in ``covariates``
    (``{"name": f(x, y)}``), e.g. ``"~ x + y + I(x**2)"``.
    """
    from ._utils import as_formula

    pp = ppp(x)
    w = pp.window
    gx = w[0] + (np.arange(nd) + 0.5) * (w[1] - w[0]) / nd
    gy = w[2] + (np.arange(nd) + 0.5) * (w[3] - w[2]) / nd
    DX, DY = np.meshgrid(gx, gy)
    ux = np.concatenate([pp.x, DX.ravel()])
    uy = np.concatenate([pp.y, DY.ravel()])
    z = np.concatenate([np.ones(pp.n), np.zeros(nd * nd)])
    ix = np.minimum(np.floor((ux - w[0]) / (w[1] - w[0]) * nd), nd - 1)
    iy = np.minimum(np.floor((uy - w[2]) / (w[3] - w[2]) * nd), nd - 1)
    cell = (ix + nd * iy).astype(int)
    cnt = np.bincount(cell, minlength=nd * nd)
    wt = (pp.area / nd ** 2) / cnt[cell]
    fml = as_formula(".resp " + trend.strip() if trend.strip().startswith("~") else trend)
    covariates = covariates or {}

    def design(xx, yy):
        df = pd.DataFrame({"x": xx, "y": yy})
        for nm, fn in covariates.items():
            df[nm] = fn(xx, yy)
        return fml.design(df).to_numpy(float)

    X = design(ux, uy)
    yy = z / wt
    beta = np.zeros(X.shape[1])
    beta[0] = np.log(pp.intensity) if fml.columns[0] == "(Intercept)" else 0.0
    for _ in range(100):  # weighted Poisson IRLS (Berman-Turner device)
        mu = np.exp(X @ beta)
        info = (X * (wt * mu)[:, None]).T @ X
        step = np.linalg.solve(info, X.T @ (wt * (yy - mu)))
        beta = beta + step
        if np.max(np.abs(step)) < 1e-10:
            break
    mu = np.exp(X @ beta)
    se = np.sqrt(np.diag(np.linalg.inv((X * (wt * mu)[:, None]).T @ X)))
    zz = beta / se
    coefs = pd.DataFrame({"term": fml.columns, "estimate": beta, "std_error": se,
                          "z": zz, "p_value": 2 * stats.norm.sf(np.abs(zz))})
    ll = float(np.sum(z * (X @ beta)) - np.sum(wt * mu))
    return PPMResult(trend, coefs, pp, nd, -2 * ll + 2 * X.shape[1], ll, beta, design)


def simulate(n: int = 300, range_: float = 0.15, sill: float = 1.0, nugget: float = 0.2,
             beta=(0.0, 1.0, 0.5), binary: bool = False, coords_=None, seed=None):
    """Simulate a spatial regression dataset with an exponential Gaussian random field."""
    import geopandas as gpd

    g = rng(seed)
    cc = coords_ if coords_ is not None else g.uniform(size=(n, 2))
    n = len(cc)
    if n > 3000:
        raise ValueError("simulation is limited to 3000 locations.")
    D = dist_matrix(cc)
    L = np.linalg.cholesky(sill * np.exp(-D / range_) + np.eye(n) * 1e-8)
    fld = L @ g.standard_normal(n)
    x1 = np.sin(2 * np.pi * cc[:, 0]) + np.cos(2 * np.pi * cc[:, 1]) + g.normal(0, 0.3, n)
    x2 = g.standard_normal(n)
    y = beta[0] + beta[1] * x1 + beta[2] * x2 + fld + g.normal(0, np.sqrt(nugget), n)
    if binary:
        y = np.where(y > np.median(y), "yes", "no")
    return gpd.GeoDataFrame({"y": y, "x1": x1, "x2": x2, "field": fld, "cx": cc[:, 0],
                             "cy": cc[:, 1]}, geometry=gpd.points_from_xy(cc[:, 0], cc[:, 1]))
