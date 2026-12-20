"""SPDE (Matern) geostatistical models on a finite-element mesh (Lindgren et al. 2011)."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy import optimize, stats

from ._utils import as_formula, coords, drop_geom, is_geo


@dataclass
class Mesh:
    loc: np.ndarray = field(repr=False)
    tv: np.ndarray = field(repr=False)
    C: sp.spmatrix = field(repr=False)
    G: sp.spmatrix = field(repr=False)
    grid: dict
    max_edge: float
    offset: float
    data_coords: np.ndarray = field(repr=False)
    crs: object = None

    @property
    def n(self) -> int:
        return len(self.loc)

    def __repr__(self) -> str:
        return (f"<spatml SPDE mesh>\n  Nodes: {self.n}; triangles: {len(self.tv)}\n"
                f"  Max edge: {self.max_edge:.4g}; offset: {self.offset:.4g}")

    def project(self, pts) -> sp.csr_matrix:
        """Sparse barycentric projection matrix from mesh nodes to points."""
        g = self.grid
        pts = coords(pts) if not isinstance(pts, np.ndarray) else pts
        u = (pts[:, 0] - g["x0"]) / g["h"]
        v = (pts[:, 1] - g["y0"]) / g["h"]
        if ((u < 0) | (v < 0) | (u > g["nx"] - 1) | (v > g["ny"] - 1)).any():
            raise ValueError("some locations fall outside the mesh; rebuild it with a larger offset.")
        i = np.minimum(np.floor(u), g["nx"] - 2).astype(int)
        j = np.minimum(np.floor(v), g["ny"] - 2).astype(int)
        fu, fv = u - i, v - j
        node = lambda a, b: b * g["nx"] + a  # noqa: E731
        lower = fu + fv <= 1
        n00, n10, n01, n11 = node(i, j), node(i + 1, j), node(i, j + 1), node(i + 1, j + 1)
        w1 = np.where(lower, 1 - fu - fv, fu + fv - 1)
        w2 = np.where(lower, fu, 1 - fu)
        w3 = np.where(lower, fv, 1 - fv)
        a1 = np.where(lower, n00, n11)
        a2 = np.where(lower, n10, n01)
        a3 = np.where(lower, n01, n10)
        m = len(pts)
        return sp.csr_matrix((np.concatenate([w1, w2, w3]),
                              (np.tile(np.arange(m), 3), np.concatenate([a1, a2, a3]))),
                             shape=(m, self.n))

    def plot(self, **kw):
        from .viz import mesh_plot
        return mesh_plot(self, **kw)


def _fem(loc, tv):
    p1, p2, p3 = loc[tv[:, 0]], loc[tv[:, 1]], loc[tv[:, 2]]
    area = np.abs((p2[:, 0] - p1[:, 0]) * (p3[:, 1] - p1[:, 1])
                  - (p3[:, 0] - p1[:, 0]) * (p2[:, 1] - p1[:, 1])) / 2
    b = np.column_stack([p2[:, 1] - p3[:, 1], p3[:, 1] - p1[:, 1], p1[:, 1] - p2[:, 1]])
    c = np.column_stack([p3[:, 0] - p2[:, 0], p1[:, 0] - p3[:, 0], p2[:, 0] - p1[:, 0]])
    I, J, X = [], [], []
    for a in range(3):
        for bb in range(3):
            I.append(tv[:, a]); J.append(tv[:, bb])
            X.append((b[:, a] * b[:, bb] + c[:, a] * c[:, bb]) / (4 * area))
    n = len(loc)
    G = sp.csr_matrix((np.concatenate(X), (np.concatenate(I), np.concatenate(J))), shape=(n, n))
    G = (G + G.T) / 2
    cdiag = np.zeros(n)
    for a in range(3):
        np.add.at(cdiag, tv[:, a], area / 3)
    return sp.diags(cdiag).tocsr(), G.tocsr()


def mesh(x, max_edge: float | None = None, offset: float | None = None) -> Mesh:
    """Structured triangular mesh covering the data with an outer buffer."""
    cc = coords(x)
    rx, ry = (cc[:, 0].min(), cc[:, 0].max()), (cc[:, 1].min(), cc[:, 1].max())
    side = max(rx[1] - rx[0], ry[1] - ry[0])
    max_edge = max_edge or side / 40
    offset = offset if offset is not None else 0.2 * side
    x0, y0 = rx[0] - offset, ry[0] - offset
    nx = int(np.ceil((rx[1] - rx[0] + 2 * offset) / max_edge)) + 1
    ny = int(np.ceil((ry[1] - ry[0] + 2 * offset) / max_edge)) + 1
    if nx * ny > 40000:
        raise ValueError("mesh would have more than 40000 nodes; increase 'max_edge'.")
    gx = x0 + np.arange(nx) * max_edge
    gy = y0 + np.arange(ny) * max_edge
    loc = np.column_stack([np.tile(gx, ny), np.repeat(gy, nx)])
    node = lambda i, j: j * nx + i  # noqa: E731
    ii = np.tile(np.arange(nx - 1), ny - 1)
    jj = np.repeat(np.arange(ny - 1), nx - 1)
    tv = np.vstack([np.column_stack([node(ii, jj), node(ii + 1, jj), node(ii, jj + 1)]),
                    np.column_stack([node(ii + 1, jj + 1), node(ii, jj + 1), node(ii + 1, jj)])])
    C, G = _fem(loc, tv)
    return Mesh(loc, tv, C, G, {"x0": x0, "y0": y0, "h": max_edge, "nx": nx, "ny": ny},
                max_edge, offset, cc, getattr(x, "crs", None))


def _logdet_lu(lu) -> float:
    return float(np.log(np.abs(lu.U.diagonal())).sum() + np.log(np.abs(lu.L.diagonal())).sum())


def spde_precision(m: Mesh, range_: float, sigma: float, GCG=None):
    kappa = np.sqrt(8) / range_
    tau = 1 / (np.sqrt(4 * np.pi) * kappa * sigma)
    if GCG is None:
        Cinv = sp.diags(1 / m.C.diagonal())
        GCG = m.G @ Cinv @ m.G
    return (tau ** 2 * (kappa ** 4 * m.C + 2 * kappa ** 2 * m.G + GCG)).tocsc()


@dataclass
class SPDEResult:
    formula: str
    params: pd.DataFrame
    fixed: pd.DataFrame
    logLik: float
    AIC: float
    fitted: np.ndarray = field(repr=False)
    residuals: np.ndarray = field(repr=False)
    field_mesh: np.ndarray = field(repr=False)
    prediction: object = field(repr=False)
    mesh: Mesh = field(repr=False)
    n: int = 0

    def __repr__(self) -> str:
        fmt = lambda v: f"{v:.4g}"  # noqa: E731
        return (f"<spatml SPDE (Matern, nu = 1) model, native ML engine>\n"
                f"  {self.formula}   n = {self.n}; mesh nodes = {self.mesh.n}\n"
                f"  Spatial parameters:\n{self.params.to_string(index=False, float_format=fmt)}\n"
                f"  Fixed effects:\n{self.fixed.to_string(index=False, float_format=fmt)}\n"
                f"  logLik = {self.logLik:.3f}; AIC = {self.AIC:.2f}")

    def plot(self, what: str = "pred", **kw):
        from .viz import surface_map
        if self.prediction is None:
            raise ValueError("refit with 'newdata' to map predictions.")
        return surface_map(self.prediction, column=what, **kw)


def spde(formula: str, data, mesh_: Mesh | None = None, newdata=None) -> SPDEResult:
    """Gaussian SPDE model ``y = X b + u(s) + e`` by profile maximum likelihood.

    Sparse precision ``Q = tau^2 (k^4 C + 2 k^2 G + G C^-1 G)`` (lumped mass matrix),
    practical range ``sqrt(8)/kappa``. Same estimator as ``spat_spde(engine='native')``.
    """
    if not is_geo(data):
        raise TypeError("'data' must be a GeoDataFrame of points.")
    m = mesh_ or mesh(data)
    d = drop_geom(data)
    f = as_formula(formula, d)
    y = f.y(d).to_numpy(float)
    Xdf = f.design(d)
    X = Xdf.to_numpy(float)
    cc = coords(data)
    Aobs = m.project(cc)
    n, p = X.shape
    Cinv = sp.diags(1 / m.C.diagonal())
    GCG = (m.G @ Cinv @ m.G).tocsr()
    AtA = (Aobs.T @ Aobs).tocsc()
    AtX = Aobs.T @ X
    Aty = Aobs.T @ y

    def prof(th, full=False):
        rng_, sg, se2 = np.exp(th[0]), np.exp(th[1]), np.exp(2 * th[2])
        Q = spde_precision(m, rng_, sg, GCG)
        Qp = (Q + AtA / se2).tocsc()
        try:
            lu = spla.splu(Qp, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0,
                           options={"SymmetricMode": True})
            luQ = spla.splu(Q, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0,
                            options={"SymmetricMode": True})
        except RuntimeError:
            return 1e10

        def sinv(M, AtM):
            sol = lu.solve(np.asarray(AtM))
            return M / se2 - Aobs @ sol / se2 ** 2

        SX = sinv(X, AtX)
        Sy = sinv(y, Aty)
        XtSX = X.T @ SX
        beta = np.linalg.solve(XtSX, X.T @ Sy)
        r = y - X @ beta
        Sr = Sy - SX @ beta
        ldS = _logdet_lu(lu) - _logdet_lu(luQ) + n * np.log(se2)
        nll = 0.5 * (ldS + r @ Sr + n * np.log(2 * np.pi))
        if full:
            return {"nll": nll, "beta": beta, "vbeta": np.linalg.inv(XtSX), "lu": lu,
                    "se2": se2, "r": r}
        return nll

    side = max(np.ptp(cc[:, 0]), np.ptp(cc[:, 1]))
    res0 = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
    s0 = np.std(res0, ddof=1)
    th0 = np.array([np.log(side / 4), np.log(s0 * 0.8), np.log(s0 * 0.5)])
    o = optimize.minimize(prof, th0, method="Nelder-Mead",
                          options={"maxiter": 2000, "xatol": 1e-8, "fatol": 1e-10})
    o = optimize.minimize(prof, o.x, method="BFGS")
    fit = prof(o.x, full=True)
    try:
        from .disease import _num_hessian
        Vth = np.linalg.inv(_num_hessian(prof, o.x))
    except np.linalg.LinAlgError:
        Vth = np.full((3, 3), np.nan)
    seth = np.sqrt(np.maximum(np.diag(Vth), 0))
    q = stats.norm.ppf(0.975)
    est = np.exp(o.x)
    params = pd.DataFrame({"parameter": ["range (practical, correlation about 0.13)",
                                         "sigma (marginal SD of spatial field)", "nugget SD"],
                           "estimate": est, "lower": np.exp(o.x - q * seth),
                           "upper": np.exp(o.x + q * seth)})
    sb = np.sqrt(np.diag(fit["vbeta"]))
    fixed = pd.DataFrame({"term": Xdf.columns, "estimate": fit["beta"], "std_error": sb,
                          "z": fit["beta"] / sb,
                          "p_value": 2 * stats.norm.sf(np.abs(fit["beta"] / sb))})
    uhat = fit["lu"].solve(Aobs.T @ fit["r"] / fit["se2"])
    fitted = X @ fit["beta"] + Aobs @ uhat
    pred = None
    if newdata is not None:
        Xn = f.design(drop_geom(newdata)).to_numpy(float)
        An = m.project(coords(newdata))
        mu = Xn @ fit["beta"] + An @ uhat
        vv = np.empty(len(Xn))
        for s0_ in range(0, len(Xn), 500):
            Ai = An[s0_:s0_ + 500]
            S = fit["lu"].solve(Ai.T.toarray())
            vv[s0_:s0_ + 500] = np.asarray(Ai.multiply(S.T).sum(1)).ravel()
        pred = newdata.copy()
        pred["pred"] = mu
        pred["se"] = np.sqrt(np.maximum(vv, 0))
    return SPDEResult(f.text, params, fixed, -o.fun, 2 * o.fun + 2 * (p + 3), fitted,
                      y - fitted, uhat, pred, m, n)
