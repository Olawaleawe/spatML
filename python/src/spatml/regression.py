"""Spatial regression: simultaneous autoregressive models and GWR."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy import optimize, stats

from ._utils import as_formula, coords, dist_matrix, drop_geom, is_geo, is_longlat, pstars
from .autocorrelation import moran
from .weights import as_weights


@dataclass
class SARResult:
    model: str
    formula: str
    coefficients: pd.DataFrame
    spatial: dict
    sigma2: float
    logLik: float
    AIC: float
    AIC_ols: float
    LR: dict
    residuals: np.ndarray = field(repr=False)
    fitted: np.ndarray = field(repr=False)
    impacts: pd.DataFrame | None
    n: int
    vcov: np.ndarray = field(repr=False)
    residual_moran: object = field(repr=False)

    def __repr__(self) -> str:
        cf = self.coefficients.copy()
        cf["sig"] = pstars(cf.p_value)
        nm = "rho" if self.model == "lag" else "lambda"
        s = (f"<spatml spatial {self.model} model (maximum likelihood)>\n  {self.formula}   n = {self.n}\n"
             f"{cf.to_string(index=False, float_format=lambda v: f'{v:.4g}')}\n"
             f"  {nm} = {self.spatial['estimate']:.4f} (se {self.spatial['std_error']:.4f}, "
             f"z = {self.spatial['z']:.2f}, p = {self.spatial['p_value']:.3g})\n"
             f"  logLik = {self.logLik:.3f}; AIC = {self.AIC:.2f} (OLS {self.AIC_ols:.2f}); "
             f"LR test = {self.LR['statistic']:.2f}, p = {self.LR['p_value']:.3g}\n"
             f"  Residual Moran's I = {self.residual_moran.I:.4f} "
             f"(p = {self.residual_moran.p_value:.3g})")
        if self.impacts is not None:
            s += "\n  Impacts:\n" + self.impacts.to_string(index=False, float_format=lambda v: f"{v:.4g}")
        return s


def sar(formula: str, data, w=None, model: str = "lag") -> SARResult:
    """Spatial lag (``model='lag'``) or spatial error (``'error'``) model by ML.

    Uses the eigenvalue log-determinant (Ord 1975) and the analytical information
    matrix; lag models report direct, indirect and total impacts (LeSage & Pace).
    """
    if model not in ("lag", "error"):
        raise ValueError("model must be 'lag' or 'error'.")
    w = as_weights(w, data)
    d = drop_geom(data)
    f = as_formula(formula, d)
    y = f.y(d).to_numpy(float)
    Xdf = f.design(d)
    X = Xdf.to_numpy(float)
    n, p = X.shape
    if n != w.n:
        raise ValueError("data and weights differ in size.")
    W = w.dense
    eig = np.real(np.linalg.eigvals(W))
    lo, hi = 1 / eig.min() + 1e-6, 1 / eig.max() - 1e-6

    def ldet(r):
        return np.log(1 - r * eig).sum()

    Wy = W @ y
    Qx, _ = np.linalg.qr(X)

    def resid(v):
        return v - Qx @ (Qx.T @ v)

    def coef(Xm, v):
        return np.linalg.lstsq(Xm, v, rcond=None)[0]

    if model == "lag":
        e0, eL = resid(y), resid(Wy)
        conc = lambda r: n / 2 * np.log(((e0 - r * eL) ** 2).sum() / n) - ldet(r)  # noqa: E731
        r = optimize.minimize_scalar(conc, bounds=(lo, hi), method="bounded",
                                     options={"xatol": 1e-8}).x
        beta = coef(X, y) - r * coef(X, Wy)
        res = y - r * Wy - X @ beta
    else:
        WX = W @ X

        def conc(r):
            ys, Xs = y - r * Wy, X - r * WX
            e = ys - Xs @ coef(Xs, ys)
            return n / 2 * np.log((e ** 2).sum() / n) - ldet(r)

        r = optimize.minimize_scalar(conc, bounds=(lo, hi), method="bounded",
                                     options={"xatol": 1e-8}).x
        ys, Xs = y - r * Wy, X - r * WX
        beta = coef(Xs, ys)
        res = ys - Xs @ beta
    s2 = (res ** 2).sum() / n
    ll = ldet(r) - n / 2 * np.log(2 * np.pi * s2) - n / 2
    A = np.eye(n) - r * W
    if model == "lag":
        WA = W @ np.linalg.inv(A)
        WAXb = WA @ (X @ beta)
        info = np.zeros((p + 2, p + 2))
        info[:p, :p] = X.T @ X / s2
        info[:p, p] = info[p, :p] = X.T @ WAXb / s2
        info[p, p] = np.trace(WA @ WA) + (WA * WA).sum() + (WAXb ** 2).sum() / s2
        info[p, p + 1] = info[p + 1, p] = np.trace(WA) / s2
        info[p + 1, p + 1] = n / (2 * s2 ** 2)
        V = np.linalg.inv(info)
    else:
        B = W @ np.linalg.inv(A)
        AX = A @ X
        Vb = s2 * np.linalg.inv(AX.T @ AX)
        il = np.array([[np.trace(B @ B) + (B * B).sum(), np.trace(B) / s2],
                       [np.trace(B) / s2, n / (2 * s2 ** 2)]])
        V = np.zeros((p + 2, p + 2))
        V[:p, :p] = Vb
        V[p:, p:] = np.linalg.inv(il)
    se = np.sqrt(np.maximum(np.diag(V), 0))
    ols_res = y - X @ coef(X, y)
    s2o = (ols_res ** 2).sum() / n
    ll0 = -n / 2 * np.log(2 * np.pi * s2o) - n / 2
    coefs = pd.DataFrame({"term": Xdf.columns, "estimate": beta, "std_error": se[:p]})
    coefs["z"] = coefs.estimate / coefs.std_error
    coefs["p_value"] = 2 * stats.norm.sf(np.abs(coefs.z))
    impacts = None
    if model == "lag":
        keep = np.array([c != "(Intercept)" for c in Xdf.columns])
        dm = np.mean(1 / (1 - r * eig))
        tm = np.mean(np.linalg.solve(A, np.ones(n)))
        impacts = pd.DataFrame({"term": Xdf.columns[keep], "direct": beta[keep] * dm,
                                "indirect": beta[keep] * (tm - dm),
                                "total": beta[keep] * tm})
    zsp = r / se[p]
    LRs = 2 * (ll - ll0)
    return SARResult(model, f.text, coefs,
                     {"estimate": r, "std_error": se[p], "z": zsp,
                      "p_value": 2 * stats.norm.sf(abs(zsp))},
                     s2, ll, -2 * ll + 2 * (p + 2), -2 * ll0 + 2 * (p + 1),
                     {"statistic": LRs, "p_value": stats.chi2.sf(LRs, 1)},
                     res, y - res, impacts, n, V, moran(res, w, nsim=0))


# ------------------------------------------------------------------- GWR ----

def _gwr_kernel(d, h, kernel):
    if kernel == "bisquare":
        return np.where(d < h, (1 - (d / h) ** 2) ** 2, 0.0)
    if kernel == "gaussian":
        return np.exp(-0.5 * (d / h) ** 2)
    if kernel == "exponential":
        return np.exp(-d / h)
    if kernel == "tricube":
        return np.where(d < h, (1 - (d / h) ** 3) ** 3, 0.0)
    raise ValueError(f"unknown kernel '{kernel}'.")


def _gwr_weights(D, bw, adaptive, kernel):
    if adaptive:
        k = int(min(max(round(bw), 2), D.shape[1]))
        h = np.sort(D, axis=1)[:, k - 1]
        h = h * (1 + 1e-10) + 1e-12
    else:
        h = np.full(D.shape[0], bw)
    return _gwr_kernel(D, h[:, None], kernel)


def _gwr_core(X, y, Wm, loo=False):
    n, p = X.shape
    B = np.empty((n, p))
    S = np.zeros((n, n))
    for i in range(n):
        wi = Wm[i].copy()
        if loo:
            wi[i] = 0
        XtW = (X * wi[:, None]).T
        try:
            Am = np.linalg.solve(XtW @ X, XtW)
        except np.linalg.LinAlgError:
            return None
        B[i] = Am @ y
        S[i] = X[i] @ Am
    return B, S


@dataclass
class GWRResult:
    formula: str
    local: object
    terms: list
    bandwidth: float
    adaptive: bool
    kernel: str
    criterion: str
    enp: float
    sigma2: float
    rss: float
    AICc: float
    AICc_ols: float
    R2: float
    global_coef: pd.Series
    n: int

    def __repr__(self) -> str:
        loc = self.local[self.terms]
        sm = loc.quantile([0, .25, .5, .75, 1]).T
        sm.columns = ["min", "q1", "median", "q3", "max"]
        sm["global"] = self.global_coef.values
        bw = f"{int(self.bandwidth)} neighbours" if self.adaptive else f"{self.bandwidth:.4g}"
        return (f"<spatml geographically weighted regression>\n  {self.formula}   n = {self.n}\n"
                f"  Kernel: {self.kernel} ({'adaptive' if self.adaptive else 'fixed'}), "
                f"bandwidth = {bw} (by {self.criterion})\n"
                f"  Effective parameters = {self.enp:.2f}; R2 = {self.R2:.3f}; "
                f"AICc = {self.AICc:.2f} (global OLS {self.AICc_ols:.2f})\n"
                f"  Local coefficient summary:\n{sm.to_string(float_format=lambda v: f'{v:.4g}')}")

    def plot(self, terms=None, **kw):
        from .viz import gwr_coefficient_maps
        return gwr_coefficient_maps(self, terms=terms, **kw)


def gwr(formula: str, data, bandwidth=None, kernel: str = "bisquare", adaptive: bool = True,
        criterion: str = "CV") -> GWRResult:
    """Geographically weighted regression with CV or AICc bandwidth selection."""
    if not is_geo(data):
        raise TypeError("'data' must be a GeoDataFrame.")
    d = drop_geom(data)
    f = as_formula(formula, d)
    y = f.y(d).to_numpy(float)
    Xdf = f.design(d)
    X = Xdf.to_numpy(float)
    n, p = X.shape
    D = dist_matrix(coords(data), None, is_longlat(data))

    def aicc(rss, trS):
        return n * np.log(rss / n) + n * np.log(2 * np.pi) + n * (n + trS) / (n - 2 - trS)

    def score(bw):
        Wm = _gwr_weights(D, bw, adaptive, kernel)
        r = _gwr_core(X, y, Wm, loo=(criterion == "CV"))
        if r is None:
            return np.inf
        rss = ((y - (X * r[0]).sum(1)) ** 2).sum()
        return rss if criterion == "CV" else aicc(rss, np.trace(r[1]))

    if bandwidth is None:
        if adaptive:
            lo, hi = p + 2, n
        else:
            dd = D[np.triu_indices(n, 1)]
            lo, hi = np.quantile(dd, 0.02), dd.max()
        gr = (np.sqrt(5) - 1) / 2
        a, b = lo, hi
        c1, c2 = b - gr * (b - a), a + gr * (b - a)
        f1, f2 = score(c1), score(c2)
        tol = 1 if adaptive else (hi - lo) * 1e-4
        while abs(b - a) > tol:
            if f1 < f2:
                b, c2, f2 = c2, c1, f1
                c1 = b - gr * (b - a)
                f1 = score(c1)
            else:
                a, c1, f1 = c1, c2, f2
                c2 = a + gr * (b - a)
                f2 = score(c2)
        bandwidth = (a + b) / 2
        if adaptive:
            # R's round() rounds halves to even, like Python's round()
            cand = sorted(set(int(min(max(round(bandwidth) + k, lo), hi)) for k in range(-2, 3)))
            bandwidth = cand[int(np.argmin([score(c) for c in cand]))]
    Wm = _gwr_weights(D, bandwidth, adaptive, kernel)
    r = _gwr_core(X, y, Wm)
    if r is None:
        raise np.linalg.LinAlgError("singular local regressions: increase the bandwidth.")
    Bm, S = r
    yhat = (X * Bm).sum(1)
    res = y - yhat
    rss = (res ** 2).sum()
    trS, trStS = np.trace(S), (S ** 2).sum()
    sigma2 = rss / (n - 2 * trS + trStS)
    se = np.empty((n, p))
    for i in range(n):
        XtW = (X * Wm[i][:, None]).T
        Ci = np.linalg.solve(XtW @ X, XtW)
        se[i] = np.sqrt((Ci ** 2).sum(1) * sigma2)
    local_r2 = np.empty(n)
    for i in range(n):
        wi = Wm[i]
        ybar = (wi * y).sum() / wi.sum()
        local_r2[i] = 1 - (wi * res ** 2).sum() / (wi * (y - ybar) ** 2).sum()
    nm = ["Intercept" if c == "(Intercept)" else c for c in Xdf.columns]
    local = data[[data.geometry.name]].copy()
    for j, c in enumerate(nm):
        local[c] = Bm[:, j]
    for j, c in enumerate(nm):
        local[f"{c}_se"] = se[:, j]
    for j, c in enumerate(nm):
        local[f"{c}_t"] = Bm[:, j] / se[:, j]
    local["local_r2"] = local_r2
    local["fitted"] = yhat
    local["residual"] = res
    gcoef = np.linalg.lstsq(X, y, rcond=None)[0]
    rss_ols = ((y - X @ gcoef) ** 2).sum()
    return GWRResult(f.text, local, nm, bandwidth, adaptive, kernel, criterion, trS, sigma2,
                     rss, aicc(rss, trS), aicc(rss_ols, p), 1 - rss / ((y - y.mean()) ** 2).sum(),
                     pd.Series(gcoef, index=nm), n)
