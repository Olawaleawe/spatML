"""Responsible geospatial AI: spatial conformal prediction, area of applicability,
forward feature selection, fairness auditing, residual diagnostics and a one-call audit."""

from __future__ import annotations

from dataclasses import dataclass, field
from itertools import combinations

import numpy as np
import pandas as pd
from scipy import stats

from ._utils import coords, dist_matrix, drop_geom, is_geo, is_longlat
from .ml import SpatialML, _loss_metric, evaluate, folds, spatial_ml


def _wquantile(s, w, level):
    o = np.argsort(s, kind="stable")
    s, w = s[o], w[o]
    cw = np.cumsum(w)
    i = np.flatnonzero(cw >= level)
    return np.inf if len(i) == 0 else s[i[0]]


def conformal(model: SpatialML, newdata=None, level: float = 0.9, method: str = "local",
              k: int = 50, group=None):
    """Split-conformal intervals from spatial-CV residuals.

    ``method='local'`` weights calibration scores by a Gaussian kernel in geographic
    space (adaptive bandwidth = distance to the ``k``-th calibration point), giving
    intervals that widen where the model is locally less accurate. Without
    ``newdata`` the intervals are evaluated out-of-sample (leave-one-out over
    calibration scores) and coverage is reported in ``.attrs``.
    """
    if model.task != "regression":
        raise ValueError("conformal intervals are for regression.")
    if (model.cv.fold < 0).all():
        raise ValueError("the model has no cross-validation; refit with spatial validation.")
    sc = np.abs(model.cv.observed - model.cv.predicted).to_numpy()
    ncal = len(sc)
    geo = is_geo(model.data)
    if method == "local" and not geo:
        raise ValueError("local conformal intervals need GeoDataFrame data.")
    ev = newdata is None
    target = model.data if ev else newdata
    fit = model.cv.predicted.to_numpy() if ev else model.predict(target)
    m = len(fit)
    q = np.empty(m)
    if method == "global":
        for i in range(m):
            s = np.delete(sc, i) if ev else sc
            q[i] = _wquantile(s, np.full(len(s), 1 / (len(s) + 1)), level)
    else:
        D = dist_matrix(coords(target), coords(model.data), is_longlat(model.data))
        kk = min(k, ncal - int(ev))
        for i in range(m):
            d, s = D[i], sc
            if ev:
                d, s = np.delete(d, i), np.delete(s, i)
            h = np.sort(d)[kk - 1] + 1e-12
            w = np.exp(-0.5 * (d / h) ** 2)
            q[i] = _wquantile(s, w / (w.sum() + 1), level)
    out = pd.DataFrame({"fit": fit, "lwr": fit - q, "upr": fit + q, "width": 2 * q})
    if ev:
        out["observed"] = model.cv.observed.to_numpy()
        out["covered"] = (out.observed >= out.lwr) & (out.observed <= out.upr)
    if is_geo(target):
        import geopandas as gpd
        out = gpd.GeoDataFrame(out, geometry=target.geometry.reset_index(drop=True).values,
                               crs=target.crs)
    if ev:
        out.attrs["coverage"] = float(out.covered.mean())
        out.attrs["mean_width"] = float(out.width[np.isfinite(out.width)].mean())
        if group is not None:
            gv = (drop_geom(model.data)[group].astype(str).to_numpy()
                  if isinstance(group, str) else np.asarray(group).astype(str))
            gc = pd.DataFrame({"g": gv, "c": out.covered.to_numpy()}).groupby("g")["c"]
            out.attrs["group_coverage"] = pd.DataFrame({"group": gc.mean().index, "n": gc.size().values,
                                                        "coverage": gc.mean().values})
    out.attrs.update(level=level, method=method)
    return out


@dataclass
class AOAResult:
    result: object = field(repr=False)
    threshold: float = 0.0
    train_DI: np.ndarray = field(default=None, repr=False)
    share_inside: float = 0.0
    weights: pd.Series = field(default=None, repr=False)

    def __repr__(self) -> str:
        return (f"<spatml area of applicability>\n  Threshold DI = {self.threshold:.4f}; "
                f"{100 * self.share_inside:.1f}% of {len(self.result)} locations inside the AOA")

    def plot(self, type: str = "aoa", **kw):
        from .viz import aoa_map
        return aoa_map(self, type=type, **kw)


def aoa(model: SpatialML, newdata, weights=None) -> AOAResult:
    """Dissimilarity index and area of applicability (Meyer & Pebesma 2021).

    ``weights='importance'`` scales predictors by permutation importance.
    """
    from .xai import importance

    Xt = model.design(model.data).to_numpy(float)
    Xn = model.design(newdata).to_numpy(float)
    mu, s = Xt.mean(0), Xt.std(0, ddof=1)
    s[s == 0] = 1
    Xt, Xn = (Xt - mu) / s, (Xn - mu) / s
    cols = list(model.formula.columns)
    wv = np.ones(Xt.shape[1])
    if weights is not None:
        if isinstance(weights, str) and weights == "importance":
            imp = importance(model, nsim=5)
            weights = dict(zip(imp.variable, np.maximum(imp.importance, 0)))
        wv = np.array([next((weights[v] for v in weights if c == v or c.startswith(v)), 0.0)
                       for c in cols], float)
        if (wv == 0).all():
            wv = np.ones(len(cols))
    Xt, Xn = Xt * wv, Xn * wv
    sq =lambda A, B: np.maximum((A ** 2).sum(1)[:, None] + (B ** 2).sum(1)[None, :] - 2 * A @ B.T, 0)  # noqa: E731
    Dt = np.sqrt(sq(Xt, Xt))
    dbar = Dt[np.triu_indices(len(Xt), 1)].mean()
    fo = model.folds
    di_train = np.empty(len(Xt))
    for i in range(len(Xt)):
        other = (np.arange(len(Xt)) != i) if fo is None else (fo != fo[i])
        di_train[i] = Dt[i, other].min()
    di_train /= dbar
    q1, q3 = np.quantile(di_train, [0.25, 0.75])
    thr = min(di_train.max(), q3 + 1.5 * (q3 - q1))
    di = np.empty(len(Xn))
    for s0 in range(0, len(Xn), 2000):
        di[s0:s0 + 2000] = np.sqrt(sq(Xn[s0:s0 + 2000], Xt).min(1)) / dbar
    out = newdata.copy()
    out["DI"] = di
    out["AOA"] = di <= thr
    return AOAResult(out, float(thr), di_train, float(out.AOA.mean()), pd.Series(wv, index=cols))


@dataclass
class FFSResult:
    selected: list
    dropped: list
    loss: float
    metric: str
    history: pd.DataFrame = field(repr=False)
    model: SpatialML = field(repr=False)

    def __repr__(self) -> str:
        return (f"<spatml forward feature selection>\n  Selected: {', '.join(self.selected)}\n"
                f"  Dropped : {', '.join(self.dropped) or '(none)'}\n"
                f"  Spatial CV {self.metric} = {self.loss:.4f}")

    def plot(self, **kw):
        from .viz import ffs_plot
        return ffs_plot(self, **kw)


def ffs(formula: str, data, algorithm="lm", folds_=None, k: int = 5, metric=None, seed=None,
        **kw) -> FFSResult:
    """Forward feature selection under spatial cross-validation (Meyer et al. 2018)."""
    from ._utils import as_formula
    df = drop_geom(data)
    f = as_formula(formula, df, exclude=[data.geometry.name] if is_geo(data) else ())
    cand = f.variables(df)
    if len(cand) < 2:
        raise ValueError("at least two candidate predictors are needed.")
    fo = folds_ if folds_ is not None else folds(data, k=k, method="cluster", seed=seed)

    def fitf(v):
        mm = spatial_ml(f"{f.response} ~ {' + '.join(v)}", data, algorithm, folds_=fo, seed=seed, **kw)
        return mm, evaluate(mm.cv.observed, mm.cv.predicted, mm.task,
                            [metric or _loss_metric(mm.task)]).iloc[0]

    hist, best, best_loss, best_model = [], None, np.inf, None
    for pv in combinations(cand, 2):
        mm, ls = fitf(list(pv))
        hist.append({"step": 1, "variables": ", ".join(pv), "loss": ls, "selected": False})
        if ls < best_loss:
            best, best_loss, best_model = list(pv), ls, mm
    hist[int(np.argmin([h["loss"] for h in hist]))]["selected"] = True
    step = 1
    while True:
        rest = [c for c in cand if c not in best]
        if not rest:
            break
        step += 1
        trials = [fitf(best + [v]) for v in rest]
        losses = [t[1] for t in trials]
        for v, ls in zip(rest, losses):
            hist.append({"step": step, "variables": ", ".join(best + [v]), "loss": ls, "selected": False})
        j = int(np.argmin(losses))
        if losses[j] >= best_loss:
            break
        best, best_loss, best_model = best + [rest[j]], losses[j], trials[j][0]
        hist[len(hist) - len(rest) + j]["selected"] = True
    return FFSResult(best, [c for c in cand if c not in best], best_loss,
                     metric or _loss_metric(best_model.task), pd.DataFrame(hist), best_model)


@dataclass
class FairnessResult:
    table: pd.DataFrame
    disparity: dict
    tests: dict | None
    loss: str
    task: str
    overall: pd.Series
    min_n: int

    def __repr__(self) -> str:
        s = (f"<spatml spatial fairness audit>\n{self.table.round(4).to_string(index=False)}\n"
             f"  {self.loss} ratio (worst/best group) = {self.disparity['loss_ratio']:.3f}; "
             f"gap = {self.disparity['loss_gap']:.4g}")
        if self.tests:
            s += (f"\n  Kruskal-Wallis: errors p = {self.tests['bias'].pvalue:.3g}; "
                  f"|errors| p = {self.tests['abs_error'].pvalue:.3g}")
        return s

    def plot(self, metric=None, **kw):
        from .viz import fairness_plot
        return fairness_plot(self, metric=metric, **kw)


def fairness(model: SpatialML, group, group_col: str | None = None, min_n: int = 5) -> FairnessResult:
    """Compare cross-validated performance across groups or regions.

    ``group``: a column name, a vector, or a polygon GeoDataFrame (with ``group_col``)
    whose regions are assigned to observations by spatial join.
    """
    n = model.n
    if is_geo(group):
        if group_col is None:
            raise ValueError("'group_col' is required for a polygon layer.")
        import geopandas as gpd
        reg = group[[group_col, group.geometry.name]].to_crs(model.data.crs)
        pts = gpd.GeoDataFrame(geometry=model.data.geometry.reset_index(drop=True))
        j = gpd.sjoin(pts, reg, how="left", predicate="intersects")
        j = j[~j.index.duplicated()]
        g = j[group_col].astype(object).where(j[group_col].notna(), None).to_numpy()
    elif isinstance(group, str):
        g = drop_geom(model.data)[group].astype(str).to_numpy()
    else:
        if len(group) != n:
            raise ValueError("'group' must have one value per observation.")
        g = np.asarray(group).astype(str)
    cv = model.cv.copy()
    cv["group"] = g
    cv = cv[cv.group.notna() & cv.predicted.notna()]
    cv["error"] = cv.predicted - cv.observed
    mets = (["RMSE", "MAE", "bias", "R2"] if model.task == "regression"
            else ["AUC", "Brier", "accuracy", "sensitivity", "specificity", "bias"])
    loss = _loss_metric(model.task)
    tab = pd.DataFrame([{"group": k, "n": len(d), **evaluate(d.observed, d.predicted, model.task, mets)}
                        for k, d in cv.groupby("group")])
    ok = tab.n >= min_n
    if ok.sum() >= 2:
        disp = {"loss_ratio": tab.loc[ok, loss].max() / tab.loc[ok, loss].min(),
                "loss_gap": tab.loc[ok, loss].max() - tab.loc[ok, loss].min(),
                "bias_range": tab.loc[ok, "bias"].max() - tab.loc[ok, "bias"].min()}
    else:
        disp = {"loss_ratio": np.nan, "loss_gap": np.nan, "bias_range": np.nan}
    keep = cv.group.isin(tab.group[ok])
    tests = None
    if cv.group[keep].nunique() >= 2:
        grp = [d for _, d in cv[keep].groupby("group")]
        tests = {"bias": stats.kruskal(*[d.error for d in grp]),
                 "abs_error": stats.kruskal(*[d.error.abs() for d in grp])}
    return FairnessResult(tab, disp, tests, loss, model.task, model.metrics, min_n)


@dataclass
class Diagnostics:
    residuals: np.ndarray = field(repr=False)
    moran: object = None
    calibration: dict = None
    metrics: pd.Series = None
    geometry: object = field(default=None, repr=False)

    def __repr__(self) -> str:
        s = (f"<spatml model diagnostics>\n  Calibration: intercept = {self.calibration['intercept']:.4f}, "
             f"slope = {self.calibration['slope']:.4f}")
        if self.moran is not None:
            s += (f"\n  Residual Moran's I = {self.moran.I:.4f} (z = {self.moran.z:.2f}, "
                  f"p = {self.moran.p_value:.3g})")
            s += ("\n  Residual spatial structure remains: consider spatial features, a spatial model, "
                  "or kriging the residuals." if self.moran.p_value < 0.05 else
                  "\n  No significant residual spatial autocorrelation.")
        return s

    def plot(self, **kw):
        from .viz import residual_map
        return residual_map(self, **kw)


def diagnostics(model: SpatialML, w=None, nsim: int = 499, seed=None) -> Diagnostics:
    """Residual spatial autocorrelation and calibration of the CV predictions."""
    from .autocorrelation import moran
    from .weights import as_weights
    cv = model.cv
    res = (cv.observed - cv.predicted).to_numpy()
    mt = None
    if is_geo(model.data) or w is not None:
        mt = moran(res, as_weights(w, model.data), nsim=nsim, seed=seed, var="CV residuals")
    b = np.polyfit(cv.predicted, cv.observed, 1)
    return Diagnostics(res, mt, {"intercept": b[1], "slope": b[0]}, model.metrics,
                       model.data.geometry if is_geo(model.data) else None)


@dataclass
class AuditResult:
    scorecard: pd.DataFrame
    diagnostics: Diagnostics = field(repr=False)
    fairness: FairnessResult | None = field(repr=False, default=None)
    conformal: object = field(repr=False, default=None)
    aoa: AOAResult | None = field(repr=False, default=None)

    @property
    def n_flags(self) -> int:
        return int((self.scorecard.status == "FLAG").sum())

    def __repr__(self) -> str:
        return (f"<spatml responsible-AI audit: {self.n_flags} flag(s)>\n"
                f"{self.scorecard.to_string(index=False)}")

    def plot(self, **kw):
        from .viz import audit_dashboard
        return audit_dashboard(self, **kw)


def audit(model: SpatialML, group=None, group_col=None, newdata=None, level: float = 0.9,
          nsim: int = 199, seed=None) -> AuditResult:
    """One-call responsible-AI scorecard: validation design, skill, residual
    autocorrelation, calibration, fairness, conformal coverage and applicability."""
    rows = []

    def add(check, value, criterion, ok):
        rows.append({"check": check, "value": value, "criterion": criterion,
                     "status": "INFO" if ok is None else ("PASS" if ok else "FLAG")})

    add("Validation design", model.validation, "spatial (block/cluster/environmental/buffered)",
        model.validation in ("block", "cluster", "environmental", "buffer_loo"))
    if model.task == "regression":
        add("Predictive skill (CV R2)", f"{model.metrics['R2']:.3f}", "> 0", model.metrics["R2"] > 0)
    else:
        add("Discrimination (CV AUC)", f"{model.metrics['AUC']:.3f}", ">= 0.7", model.metrics["AUC"] >= 0.7)
    dg = diagnostics(model, nsim=nsim, seed=seed)
    if dg.moran is not None:
        add("Residual spatial autocorrelation", f"I = {dg.moran.I:.3f}, p = {dg.moran.p_value:.2g}",
            "p >= 0.05", dg.moran.p_value >= 0.05)
    if model.task == "regression":
        sl = dg.calibration["slope"]
    else:
        from sklearn.linear_model import LogisticRegression
        pc = np.clip(model.cv.predicted.to_numpy(), 1e-6, 1 - 1e-6)
        lg = np.log(pc / (1 - pc))[:, None]
        sl = LogisticRegression(C=1e8, max_iter=1000).fit(lg, model.cv.observed.astype(int)).coef_[0, 0]
    add("Calibration slope", f"{sl:.3f}", "0.8 to 1.2", 0.8 <= sl <= 1.2)
    fa = None
    if group is not None:
        fa = fairness(model, group, group_col=group_col)
        add(f"Fairness: {fa.loss} ratio across groups", f"{fa.disparity['loss_ratio']:.2f}", "<= 1.5",
            fa.disparity["loss_ratio"] <= 1.5)
        if fa.tests:
            pv = fa.tests["abs_error"].pvalue
            add("Fairness: error differences (Kruskal-Wallis)", f"p = {pv:.2g}", "p >= 0.05", pv >= 0.05)
    cf = None
    if model.task == "regression" and (model.cv.fold >= 0).any() and is_geo(model.data):
        gvec = group if group is not None and not is_geo(group) else None
        cf = conformal(model, level=level, group=gvec)
        cov = cf.attrs["coverage"]
        add("Conformal interval coverage", f"{cov:.3f}", f"within 0.05 of {level:.2f}", abs(cov - level) <= 0.05)
        gc = cf.attrs.get("group_coverage")
        if gc is not None:
            okg = gc[gc.n >= 5]
            if len(okg):
                worst = okg.loc[okg.coverage.idxmin()]
                add("Coverage: worst group", f"{worst.coverage:.3f} ({worst.group})", f">= {level - 0.1:.2f}",
                    worst.coverage >= level - 0.1)
    ao = None
    if newdata is not None:
        ao = aoa(model, newdata)
        add("Area of applicability", f"{100 * ao.share_inside:.1f}% inside", ">= 90%", ao.share_inside >= 0.9)
    return AuditResult(pd.DataFrame(rows), dg, fa, cf, ao)
