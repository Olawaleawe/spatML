"""Explainable spatial AI: permutation importance, spatial Shapley values, spatial LIME
and geographically weighted local importance."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from ._utils import coords, dist_matrix, drop_geom, is_geo, is_longlat, rng
from .ml import SpatialML, _loss_metric, evaluate


def _yvec(m: SpatialML, df):
    y = m.formula.y(df)
    if m.task == "classification":
        return (y.astype(str) == m.classes[1]).to_numpy(int)
    return y.to_numpy(float)


def importance(model: SpatialML, data=None, nsim: int = 10, metric: str | None = None,
               seed=None) -> pd.DataFrame:
    """Permutation importance: increase in loss when a predictor is shuffled."""
    metric = metric or _loss_metric(model.task)
    g = rng(seed)
    d = drop_geom(model.data if data is None else data).reset_index(drop=True)
    y = _yvec(model, d)

    def loss(dd):
        p = model.learner.predict(model.model, model.design(dd))
        return evaluate(y, p, model.task, [metric]).iloc[0]

    base = loss(d)
    rows = []
    for v in model.predictors:
        s = []
        for _ in range(nsim):
            dd = d.copy()
            dd[v] = dd[v].to_numpy()[g.permutation(len(dd))]
            s.append(loss(dd) - base)
        rows.append({"variable": v, "importance": np.mean(s), "sd": np.std(s, ddof=1)})
    out = pd.DataFrame(rows).sort_values("importance", ascending=False, ignore_index=True)
    out.attrs.update(metric=metric, baseline=base)
    return out


@dataclass
class Explanation:
    shap: pd.DataFrame
    values: pd.DataFrame = field(repr=False)
    prediction: np.ndarray = field(repr=False)
    baseline: object = field(repr=False)
    geometry: object = field(repr=False)
    features: list = field(default_factory=list)
    complete: bool = True
    background: str = "global"
    measure: str = "Shapley value"
    nsim: int = 0
    algorithm: str = ""
    fidelity: np.ndarray | None = field(default=None, repr=False)

    def __repr__(self) -> str:
        s = (f"<spatml {self.measure} explanation>\n  Model: {self.algorithm}; "
             f"observations: {len(self.shap)}; features: {', '.join(self.features)}\n"
             f"  Background: {self.background}; samples: {self.nsim}")
        if self.complete and self.measure == "Shapley value":
            gap = np.mean(np.abs(self.shap.sum(1).to_numpy() + np.asarray(self.baseline) - self.prediction))
            s += f"\n  Mean |efficiency gap| (sum phi + baseline - prediction): {gap:.3g}"
        if self.fidelity is not None:
            s += f"\n  Median local fidelity (weighted R2): {np.median(self.fidelity):.3f}"
        return s

    def summary(self, w=None) -> pd.DataFrame:
        """Mean |phi| and the spatial autocorrelation (Moran's I) of each feature's contributions."""
        from .autocorrelation import moran
        from .weights import as_weights
        wt = None
        if self.geometry is not None:
            import geopandas as gpd
            wt = as_weights(w, gpd.GeoDataFrame(geometry=self.geometry.reset_index(drop=True)))
        rows = []
        for v in self.shap.columns:
            phi = self.shap[v].to_numpy()
            mi = moran(phi, wt, nsim=0) if wt is not None and phi.std() > 0 else None
            rows.append({"feature": v, "mean_abs": np.abs(phi).mean(), "mean": phi.mean(),
                         "sd": phi.std(ddof=1), "moran_I": mi.I if mi else np.nan,
                         "moran_p": mi.p_value if mi else np.nan})
        return pd.DataFrame(rows).sort_values("mean_abs", ascending=False, ignore_index=True)

    def plot(self, type: str = "summary", feature=None, **kw):
        from . import viz
        if type == "summary":
            return viz.shap_beeswarm(self, **kw)
        if type == "dependence":
            return viz.shap_dependence(self, feature=feature, **kw)
        if type == "map":
            return viz.shap_maps(self, features=feature, **kw)
        raise ValueError("type must be 'summary', 'dependence' or 'map'.")


def explain(model: SpatialML, newdata=None, features=None, nsim: int = 50,
            background="global", n_background: int = 200, k_local: int = 30,
            seed=None) -> Explanation:
    """Monte-Carlo Shapley values (Strumbelj & Kononenko) for each observation.

    ``background='local'`` draws reference rows from the ``k_local`` nearest
    training locations, giving spatially conditioned (geographic) Shapley values.
    """
    g = rng(seed)
    X = model.data if newdata is None else newdata
    local = isinstance(background, str) and background == "local"
    bg = model.data if isinstance(background, str) else background
    if local and not (is_geo(X) and is_geo(model.data)):
        raise ValueError("a local background requires GeoDataFrames with locations.")
    vars_ = model.predictors
    features = features or vars_
    bad = set(features) - set(vars_)
    if bad:
        raise ValueError(f"unknown features: {', '.join(sorted(bad))}")
    Xd = drop_geom(X)[vars_].reset_index(drop=True)
    Bd = drop_geom(bg)[vars_].reset_index(drop=True)
    n, p = len(Xd), len(vars_)
    nbr = None
    if local:
        k_local = min(k_local, len(Bd))
        Dl = dist_matrix(coords(X), coords(model.data), is_longlat(X))
        nbr = np.argsort(Dl, axis=1, kind="stable")[:, :k_local]
    elif len(Bd) > n_background:
        Bd = Bd.iloc[g.choice(len(Bd), n_background, replace=False)].reset_index(drop=True)

    def pf(dd):
        return model.learner.predict(model.model, model.design(dd))

    chunk = max(1, int(2e5 // (2 * n)))
    phi = np.zeros((n, len(features)))
    cols = [Xd[c].to_numpy() for c in vars_]
    bcols = [Bd[c].to_numpy() for c in vars_]
    for jj, jn in enumerate(features):
        j = vars_.index(jn)
        acc = np.zeros(n)
        done = 0
        while done < nsim:
            m = min(chunk, nsim - done)
            xi = np.tile(np.arange(n), m)
            brow = (nbr[xi, g.integers(0, k_local, n * m)] if local
                    else g.integers(0, len(Bd), n * m))
            U = g.random((n * m, p))
            before = U < U[:, [j]]
            plus, minus = {}, {}
            for k, c in enumerate(vars_):
                b = bcols[k][brow].copy()
                xv = cols[k][xi]
                if k == j:
                    plus[c], minus[c] = xv, b
                else:
                    sel = before[:, k]
                    b[sel] = xv[sel]
                    plus[c] = minus[c] = b
            both = pd.concat([pd.DataFrame(plus), pd.DataFrame(minus)], ignore_index=True)
            pr = pf(both)
            diffm = pr[: n * m] - pr[n * m:]
            acc += np.bincount(xi, weights=diffm, minlength=n)
            done += m
        phi[:, jj] = acc / nsim
    pred = pf(Xd)
    pb = pf(Bd)
    base = pb[nbr].mean(1) if local else float(pb.mean())
    geom = X.geometry.reset_index(drop=True) if is_geo(X) else None
    return Explanation(pd.DataFrame(phi, columns=features), Xd[features], pred, base, geom,
                       list(features), set(features) == set(vars_),
                       f"local ({k_local} nearest locations)" if local else "global",
                       "Shapley value", nsim, model.algorithm)


def lime(model: SpatialML, newdata=None, n_samples: int = 300, k_local: int | None = None,
         kernel_width: float | None = None, seed=None) -> Explanation:
    """Local surrogate (LIME) coefficients; ``k_local`` draws perturbations from the
    nearest training locations (spatial LIME)."""
    g = rng(seed)
    X = model.data if newdata is None else newdata
    vars_ = model.predictors
    Xd = drop_geom(X)[vars_].reset_index(drop=True)
    Td = drop_geom(model.data)[vars_].reset_index(drop=True)
    n, p, nt = len(Xd), len(vars_), len(Td)
    isnum = np.array([pd.api.types.is_numeric_dtype(Td[c]) for c in vars_])
    sds = np.array([Td[c].std() if isnum[k] else 1.0 for k, c in enumerate(vars_)])
    sds[sds == 0] = 1
    kw = kernel_width or 0.75 * np.sqrt(p)
    nbr = None
    if k_local is not None:
        if not (is_geo(X) and is_geo(model.data)):
            raise ValueError("spatial LIME requires GeoDataFrames with locations.")
        k_local = min(k_local, nt)
        nbr = np.argsort(dist_matrix(coords(X), coords(model.data), is_longlat(X)), axis=1)[:, :k_local]

    def pf(dd):
        return model.learner.predict(model.model, model.design(dd))

    coefs = np.zeros((n, p))
    fid = np.zeros(n)
    chunk = max(1, int(1e5 // n_samples))
    for s0 in range(0, n, chunk):
        idx_rows = np.arange(s0, min(s0 + chunk, n))
        m = len(idx_rows)
        xi = np.repeat(idx_rows, n_samples)
        Z = {}
        for k, c in enumerate(vars_):
            rows = (g.integers(0, nt, m * n_samples) if nbr is None
                    else nbr[xi, g.integers(0, k_local, m * n_samples)])
            Z[c] = Td[c].to_numpy()[rows]
        Zd = pd.DataFrame(Z)
        pr = pf(Zd)
        for a, i in enumerate(idx_rows):
            sl = slice(a * n_samples, (a + 1) * n_samples)
            Fm = np.column_stack([
                (Zd[c].to_numpy()[sl].astype(float) - float(Xd[c].iloc[i])) / sds[k] if isnum[k]
                else (Zd[c].astype(str).to_numpy()[sl] == str(Xd[c].iloc[i])).astype(float)
                for k, c in enumerate(vars_)])
            dist = np.sqrt(np.where(isnum[None, :], Fm ** 2, 1 - Fm).sum(1))
            wt = np.exp(-dist ** 2 / kw ** 2)
            A = np.column_stack([np.ones(n_samples), Fm]) * np.sqrt(wt)[:, None]
            yy = pr[sl]
            beta = np.linalg.lstsq(A, yy * np.sqrt(wt), rcond=None)[0]
            coefs[i] = np.nan_to_num(beta[1:])
            res = yy - np.column_stack([np.ones(n_samples), Fm]) @ beta
            ybar = (wt * yy).sum() / wt.sum()
            fid[i] = 1 - (wt * res ** 2).sum() / max((wt * (yy - ybar) ** 2).sum(), 1e-12)
    geom = X.geometry.reset_index(drop=True) if is_geo(X) else None
    return Explanation(pd.DataFrame(coefs, columns=vars_), Xd, pf(Xd), np.nan, geom, list(vars_),
                       False, "global" if k_local is None else f"local ({k_local} nearest locations)",
                       "Local effect", n_samples, model.algorithm, fid)


def local_importance(explanation: Explanation, k: int = 30):
    """Geographically weighted mean |contribution| per feature, shares and the
    locally dominant feature (bisquare kernel, adaptive ``k`` neighbours)."""
    import geopandas as gpd
    if explanation.geometry is None:
        raise ValueError("no locations stored in the explanation.")
    A = np.abs(explanation.shap.to_numpy())
    gs = gpd.GeoDataFrame(geometry=explanation.geometry)
    cc = coords(gs)
    n = len(A)
    k = min(k, n)
    D = dist_matrix(cc, None, is_longlat(gs))
    h = np.sort(D, axis=1)[:, k - 1] * (1 + 1e-9) + 1e-12
    Wm = np.where(D < h[:, None], (1 - (D / h[:, None]) ** 2) ** 2, 0)
    L = (Wm @ A) / Wm.sum(1, keepdims=True)
    S = L / L.sum(1, keepdims=True)
    names = list(explanation.shap.columns)
    out = gs.copy()
    for j, c in enumerate(names):
        out[f"imp_{c}"] = L[:, j]
    for j, c in enumerate(names):
        out[f"share_{c}"] = S[:, j]
    out["dominant"] = pd.Categorical(np.array(names)[L.argmax(1)], categories=names)
    out.attrs.update(k=k, measure=explanation.measure, features=names)
    return out
