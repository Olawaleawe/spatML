"""Spatial machine learning: learners, spatial cross-validation and model objects."""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from ._utils import as_formula, complete_rows, coords, dist_matrix, drop_geom, is_geo, is_longlat, rng

# ----------------------------------------------------------------- learners --

_LEARNERS = pd.DataFrame([
    ("rf", "scikit-learn", "Random forest", True, True, "n_estimators, max_features, min_samples_leaf"),
    ("extra_trees", "scikit-learn", "Extremely randomised trees", True, True, "n_estimators, max_features"),
    ("gbm", "scikit-learn", "Gradient boosting (histogram)", True, True, "max_iter, learning_rate, max_depth"),
    ("xgboost", "xgboost", "Gradient boosting", True, True, "n_estimators, learning_rate, max_depth, subsample"),
    ("lightgbm", "lightgbm", "Gradient boosting", True, True, "n_estimators, learning_rate, num_leaves"),
    ("glmnet", "scikit-learn", "Penalised regression (elastic net)", True, True, "l1_ratio, cv"),
    ("svm", "scikit-learn", "Support vector machine", True, True, "kernel, C, gamma, epsilon"),
    ("nnet", "scikit-learn", "Neural network (MLP)", True, True, "hidden_layer_sizes, alpha, max_iter"),
    ("gam", "scikit-learn", "Additive spline model", True, True, "n_knots, degree, alpha"),
    ("tree", "scikit-learn", "Regression/classification tree", True, True, "max_depth, min_samples_leaf, ccp_alpha"),
    ("knn", "scikit-learn", "Nearest neighbours", True, True, "n_neighbors, weights"),
    ("lm", "scikit-learn", "Linear model", True, False, "(none)"),
    ("glm", "scikit-learn", "Generalised linear model (logistic)", False, True, "C"),
], columns=["learner", "package", "family", "regression", "classification", "key_arguments"])

_ALIASES = {"ranger": "rf", "randomForest": "rf", "random_forest": "rf", "boosting": "gbm",
            "rpart": "tree", "logistic": "glm", "mlp": "nnet"}


def learners() -> pd.DataFrame:
    """Table of available algorithms and whether their package is installed."""
    out = _LEARNERS.copy()

    def ok(pkg):
        try:
            __import__({"scikit-learn": "sklearn"}.get(pkg, pkg))
            return True
        except ImportError:
            return False

    out["installed"] = [ok(p) for p in out.package]
    return out


def _make_estimator(algorithm, task: str, seed=None, **kw):
    from sklearn import ensemble, linear_model, neighbors, neural_network, preprocessing, svm, tree
    from sklearn.pipeline import make_pipeline

    if not isinstance(algorithm, str):  # any scikit-learn compatible estimator
        from sklearn.base import clone
        est = clone(algorithm)
        return est, type(algorithm).__name__
    alg = _ALIASES.get(algorithm, algorithm)
    row = _LEARNERS[_LEARNERS.learner == alg]
    if row.empty:
        raise ValueError(f"unknown algorithm '{algorithm}'. See spatml.learners().")
    cls = task == "classification"
    if cls and not row.classification.iloc[0]:
        raise ValueError(f"algorithm '{algorithm}' does not support classification.")
    if not cls and not row.regression.iloc[0]:
        raise ValueError(f"algorithm '{algorithm}' does not support regression.")
    rs = None if seed is None else int(seed)
    sc = preprocessing.StandardScaler
    if alg == "rf":
        kw.setdefault("n_estimators", 500)
        kw.setdefault("max_features", "sqrt" if cls else 1 / 3)
        est = (ensemble.RandomForestClassifier if cls else ensemble.RandomForestRegressor)(random_state=rs, **kw)
    elif alg == "extra_trees":
        kw.setdefault("n_estimators", 500)
        est = (ensemble.ExtraTreesClassifier if cls else ensemble.ExtraTreesRegressor)(random_state=rs, **kw)
    elif alg == "gbm":
        kw.setdefault("max_iter", 300)
        kw.setdefault("learning_rate", 0.05)
        est = (ensemble.HistGradientBoostingClassifier if cls
               else ensemble.HistGradientBoostingRegressor)(random_state=rs, **kw)
    elif alg == "xgboost":
        import xgboost as xgb
        kw = {"n_estimators": 200, "learning_rate": 0.05, "max_depth": 4, "subsample": 0.8,
              "colsample_bytree": 0.8, "n_jobs": 1, **kw}
        est = (xgb.XGBClassifier if cls else xgb.XGBRegressor)(random_state=rs or 0, **kw)
    elif alg == "lightgbm":
        import lightgbm as lgb
        kw = {"n_estimators": 300, "learning_rate": 0.05, "verbose": -1, "n_jobs": 1, **kw}
        est = (lgb.LGBMClassifier if cls else lgb.LGBMRegressor)(random_state=rs or 0, **kw)
    elif alg == "glmnet":
        kw.setdefault("l1_ratio", 0.5)
        if cls:
            est = make_pipeline(sc(), linear_model.LogisticRegressionCV(
                penalty="elasticnet", solver="saga", l1_ratios=[kw.pop("l1_ratio")],
                max_iter=5000, **kw))
        else:
            est = make_pipeline(sc(), linear_model.ElasticNetCV(random_state=rs, **kw))
    elif alg == "svm":
        est = make_pipeline(sc(), svm.SVC(probability=True, random_state=rs, **kw) if cls
                            else svm.SVR(**kw))
    elif alg == "nnet":
        kw = {"hidden_layer_sizes": (16,), "alpha": 0.3, "max_iter": 2000, **kw}
        est = make_pipeline(sc(), (neural_network.MLPClassifier if cls
                                   else neural_network.MLPRegressor)(random_state=rs, **kw))
    elif alg == "gam":
        nk, dg, al = kw.pop("n_knots", 6), kw.pop("degree", 3), kw.pop("alpha", 1.0)
        spl = preprocessing.SplineTransformer(n_knots=nk, degree=dg)
        est = make_pipeline(sc(), spl, linear_model.LogisticRegression(C=1 / al, max_iter=5000)
                            if cls else linear_model.Ridge(alpha=al))
    elif alg == "tree":
        kw.setdefault("min_samples_leaf", 5)
        est = (tree.DecisionTreeClassifier if cls else tree.DecisionTreeRegressor)(random_state=rs, **kw)
    elif alg == "knn":
        kw.setdefault("n_neighbors", 7)
        est = make_pipeline(sc(), (neighbors.KNeighborsClassifier if cls
                                   else neighbors.KNeighborsRegressor)(**kw))
    elif alg == "lm":
        est = linear_model.LinearRegression(**kw)
    elif alg == "glm":
        est = linear_model.LogisticRegression(C=kw.pop("C", 1e6), max_iter=5000, **kw)
    return est, alg


class Learner:
    """Wraps an estimator with the formula's design-matrix builder."""

    def __init__(self, algorithm, task, formula, seed=None, **kw):
        self.algorithm, self.task, self.formula, self.seed, self.kw = algorithm, task, formula, seed, kw
        _, self.label = _make_estimator(algorithm, task, seed, **kw)

    def fit(self, X: pd.DataFrame, y: np.ndarray):
        est, _ = _make_estimator(self.algorithm, self.task, self.seed, **self.kw)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            est.fit(X.to_numpy(float), y)
        return est

    def predict(self, est, X: pd.DataFrame) -> np.ndarray:
        A = X.to_numpy(float)
        if self.task == "classification":
            return est.predict_proba(A)[:, 1]
        return np.asarray(est.predict(A), float).ravel()


# -------------------------------------------------------------------- folds --

def folds(x, k: int = 5, method: str = "block", block_size: float | None = None,
          covariates=None, seed=None) -> np.ndarray:
    """Spatial cross-validation folds (0-based labels).

    ``method``: ``block`` (spatial tiles balanced across folds), ``cluster``
    (k-means on coordinates), ``environmental`` (k-means on standardised
    covariates) or ``random``.
    """
    from sklearn.cluster import KMeans

    cc = coords(x) if method != "random" or is_geo(x) else np.zeros((len(x), 2))
    n = len(cc)
    if k < 2 or k > n:
        raise ValueError("'k' must be between 2 and n.")
    g = rng(seed)
    rs = int(g.integers(0, 2 ** 31 - 1))
    if method == "random":
        f = g.permutation(np.resize(np.arange(k), n))
    elif method == "cluster":
        f = KMeans(k, n_init=10, random_state=rs).fit_predict(cc)
    elif method == "environmental":
        if covariates is None:
            raise ValueError("'covariates' are required for environmental blocking.")
        if isinstance(covariates, (list, tuple)):
            covariates = drop_geom(x)[list(covariates)]
        E = pd.get_dummies(pd.DataFrame(covariates), drop_first=True).to_numpy(float)
        sd = E.std(0, ddof=1)
        sd[sd == 0] = 1
        f = KMeans(k, n_init=10, random_state=rs).fit_predict((E - E.mean(0)) / sd)
    elif method == "block":
        rx, ry = np.ptp(cc[:, 0]), np.ptp(cc[:, 1])
        if block_size is None:
            block_size = np.sqrt(rx * ry / (4 * k))
            if not np.isfinite(block_size) or block_size <= 0:
                block_size = max(rx, ry) / (4 * k)
        bx = np.floor((cc[:, 0] - cc[:, 0].min()) / block_size).astype(int)
        by = np.floor((cc[:, 1] - cc[:, 1].min()) / block_size).astype(int)
        bid = bx * 100003 + by
        ub, inv, cnt = np.unique(bid, return_inverse=True, return_counts=True)
        if len(ub) < k:
            raise ValueError(f"only {len(ub)} non-empty blocks for k = {k}; use a smaller 'block_size'.")
        load = np.zeros(k)
        assign = np.zeros(len(ub), int)
        for b in g.permutation(len(ub)):
            cand = np.flatnonzero(load == load.min())
            fo = g.choice(cand)
            assign[b] = fo
            load[fo] += cnt[b]
        f = assign[inv]
    else:
        raise ValueError("method must be 'block', 'cluster', 'environmental' or 'random'.")
    f = np.asarray(f, int)
    out = pd.Series(f, name="fold").to_numpy()
    return Folds(out, method, k, block_size if method == "block" else None, cc)


class Folds(np.ndarray):
    """Fold labels with the design that produced them (a NumPy integer array)."""

    def __new__(cls, arr, method, k, block_size, cc):
        obj = np.asarray(arr).view(cls)
        obj.method, obj.k, obj.block_size, obj.coords = method, k, block_size, cc
        return obj

    def __array_finalize__(self, obj):
        if obj is None:
            return
        for a in ("method", "k", "block_size", "coords"):
            setattr(self, a, getattr(obj, a, None))

    def plot(self, **kw):
        from .viz import folds_map
        return folds_map(self, **kw)


# ------------------------------------------------------------------ metrics --

def _auc(y, p):
    from scipy.stats import rankdata
    n1, n0 = (y == 1).sum(), (y == 0).sum()
    if n1 == 0 or n0 == 0:
        return np.nan
    r = rankdata(p)
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def evaluate(observed, predicted, task: str = "regression", metrics=None,
             threshold: float = 0.5) -> pd.Series:
    """Regression (RMSE, MAE, R2, bias, r, CCC) or classification metrics."""
    o = np.asarray(observed, float)
    p = np.asarray(predicted, float)
    ok = np.isfinite(o) & np.isfinite(p)
    o, p = o[ok], p[ok]
    if task == "classification":
        pc = np.clip(p, 1e-15, 1 - 1e-15)
        cls = (p >= threshold).astype(int)
        vals = {"AUC": _auc(o, p), "Brier": np.mean((p - o) ** 2),
                "logloss": -np.mean(o * np.log(pc) + (1 - o) * np.log(1 - pc)),
                "accuracy": np.mean(cls == o),
                "sensitivity": np.mean(cls[o == 1] == 1) if (o == 1).any() else np.nan,
                "specificity": np.mean(cls[o == 0] == 0) if (o == 0).any() else np.nan,
                "bias": p.mean() - o.mean()}
        default = ["AUC", "Brier", "logloss", "accuracy", "sensitivity", "specificity"]
    else:
        e = p - o
        so, sp_ = np.mean((o - o.mean()) ** 2), np.mean((p - p.mean()) ** 2)
        vals = {"RMSE": np.sqrt(np.mean(e ** 2)), "MAE": np.mean(np.abs(e)),
                "R2": 1 - (e ** 2).sum() / ((o - o.mean()) ** 2).sum(), "bias": e.mean(),
                "r": np.corrcoef(o, p)[0, 1] if len(o) > 2 and p.std() > 0 else np.nan,
                "CCC": 2 * np.mean((o - o.mean()) * (p - p.mean())) / (so + sp_ + (o.mean() - p.mean()) ** 2)}
        default = ["RMSE", "MAE", "R2", "bias", "r", "CCC"]
    keys = metrics or default
    return pd.Series({k: vals[k] for k in keys if k in vals}, dtype=float)


def _loss_metric(task):
    return "Brier" if task == "classification" else "RMSE"


# ----------------------------------------------------------- spatial model --

@dataclass
class SpatialML:
    """A cross-validated spatial machine-learning model (see :func:`spatial_ml`)."""

    formula: object
    algorithm: str
    learner: Learner = field(repr=False)
    task: str
    classes: list | None
    validation: str
    k: int
    buffer: float
    folds: np.ndarray | None = field(repr=False)
    cv: pd.DataFrame = field(repr=False)
    metrics: pd.Series
    fold_metrics: pd.DataFrame | None = field(repr=False)
    model: object = field(repr=False)
    data: object = field(repr=False)
    response: str
    predictors: list
    n: int
    mean_train_size: float
    seed: object = None

    def design(self, df) -> pd.DataFrame:
        return self.formula.design(drop_geom(df), intercept=False)

    def __repr__(self) -> str:
        ev = f" (event = '{self.classes[1]}')" if self.task == "classification" else ""
        val = ("none (training-set fit)" if self.validation == "none" else
               f"{self.validation}, {self.k} folds" + (f", buffer {self.buffer:.4g}" if self.buffer > 0 else ""))
        m = "  ".join(f"{k} = {v:.4f}" for k, v in self.metrics.items())
        return (f"<spatml spatial ML model>\n  Algorithm : {self.algorithm} ({self.task}{ev})\n"
                f"  Formula   : {self.formula.text}\n  n = {self.n}; predictors: {', '.join(self.predictors)}\n"
                f"  Validation: {val}\n  CV metrics: {m}")

    def summary(self):
        print(self)
        if self.fold_metrics is not None:
            print("  Per-fold metrics:")
            print(self.fold_metrics.round(4).to_string(index=False))

    def predict(self, newdata=None, interval: str = "none", level: float = 0.9,
                type: str = "prob", threshold: float = 0.5, **kw):
        """Predictions; ``interval='conformal'`` gives spatial conformal intervals."""
        newdata = self.data if newdata is None else newdata
        fit = self.learner.predict(self.model, self.design(newdata))
        if self.task == "classification":
            if interval != "none":
                raise ValueError("intervals are available for regression only.")
            if type == "class":
                return np.where(fit >= threshold, self.classes[1], self.classes[0])
            return fit
        if interval == "none":
            return fit
        if interval == "conformal":
            from .responsible import conformal
            return conformal(self, newdata=newdata, level=level, **kw)
        raise ValueError("interval must be 'none' or 'conformal'.")

    def plot(self, **kw):
        from .viz import cv_plot
        return cv_plot(self, **kw)


def _response(f, df, positive=None):
    resp = f.y(df)
    if pd.api.types.is_numeric_dtype(resp) and resp.dtype != bool:
        return "regression", resp.to_numpy(float), None
    lev = sorted(pd.unique(resp.astype(str)))
    if len(lev) != 2:
        raise ValueError(f"classification requires exactly two classes; found {len(lev)}.")
    positive = positive or lev[1]
    if positive not in lev:
        raise ValueError("'positive' is not a class of the response.")
    classes = [c for c in lev if c != positive] + [positive]
    return "classification", (resp.astype(str) == positive).to_numpy(int), classes


def spatial_ml(formula: str, data, algorithm="rf", validation: str = "block", k: int = 5,
               folds_=None, buffer: float = 0.0, block_size: float | None = None,
               positive: str | None = None, seed=None, **kwargs) -> SpatialML:
    """Fit a machine-learning model with spatially honest cross-validation.

    ``validation``: ``block``, ``cluster``, ``environmental``, ``random``,
    ``buffer_loo`` (leave-one-out with a spatial exclusion buffer) or ``none``.
    ``algorithm`` is a name from :func:`learners` or any scikit-learn estimator.
    Mirrors ``spat_ml()`` in the R package.
    """
    df = drop_geom(data)
    f = as_formula(formula, df, exclude=[data.geometry.name] if is_geo(data) else ())
    resp_cols = [c for c in df.columns if c == f.response]
    vars_ = f.variables(df)
    ok = complete_rows(df, resp_cols + vars_)
    if (~ok).any():
        warnings.warn(f"{(~ok).sum()} rows with missing values in model variables were removed.",
                      stacklevel=2)
        data = data[ok].copy()
        df = df[ok].copy()
    data = data.reset_index(drop=True) if hasattr(data, "reset_index") else data
    df = df.reset_index(drop=True)
    n = len(df)
    task, y, classes = _response(f, df, positive)
    learner = Learner(algorithm, task, f, seed, **kwargs)
    X = f.design(df, intercept=False)
    has_geom = is_geo(data)
    if folds_ is not None:
        if len(folds_) != n:
            raise ValueError("'folds_' must have one entry per row.")
        fo = np.asarray(folds_)
        validation = getattr(folds_, "method", None) or "user"
    elif validation == "none":
        fo = None
    elif validation == "buffer_loo":
        fo = np.arange(n)
    else:
        if not has_geom and validation in ("block", "cluster"):
            raise ValueError("spatial validation requires a GeoDataFrame; supply 'folds_' otherwise.")
        fo = folds(data if has_geom else np.column_stack([np.arange(n), np.zeros(n)]), k=k,
                   method=validation, block_size=block_size, seed=seed,
                   covariates=df[vars_] if validation == "environmental" else None)
    if buffer > 0 and not has_geom:
        raise ValueError("'buffer' requires a GeoDataFrame.")
    cc = coords(data) if has_geom else None
    ll = has_geom and is_longlat(data)
    cvpred = np.full(n, np.nan)
    ntrain = []
    if fo is not None:
        for fl in np.unique(fo):
            te = np.flatnonzero(fo == fl)
            tr = np.flatnonzero(fo != fl)
            if buffer > 0:
                dmin = dist_matrix(cc[tr], cc[te], ll).min(1)
                tr = tr[dmin > buffer]
            if len(tr) < 3:
                raise ValueError(f"too few training observations in fold {fl}; reduce 'buffer'.")
            if task == "classification" and len(np.unique(y[tr])) < 2:
                raise ValueError(f"fold {fl} leaves only one class for training; use fewer folds.")
            est = learner.fit(X.iloc[tr], y[tr])
            cvpred[te] = learner.predict(est, X.iloc[te])
            ntrain.append(len(tr))
    model = learner.fit(X, y)
    cv = pd.DataFrame({"observed": y, "predicted": cvpred,
                       "fold": fo if fo is not None else np.full(n, -1)})
    if fo is None:
        cv["predicted"] = learner.predict(model, X)
    metrics = evaluate(cv.observed, cv.predicted, task)
    fm = None
    if fo is not None and validation != "buffer_loo":
        sub = ["RMSE", "MAE", "bias"] if task == "regression" else ["Brier", "accuracy"]
        rows = []
        for fl, d in cv.groupby("fold"):
            rows.append({"fold": fl, "n": len(d), **evaluate(d.observed, d.predicted, task, sub)})
        fm = pd.DataFrame(rows)
    return SpatialML(f, learner.label, learner, task, classes, validation,
                     len(np.unique(fo)) if fo is not None else 0, buffer, fo, cv, metrics, fm,
                     model, data, f.response, vars_, n, float(np.mean(ntrain)) if ntrain else n, seed)


def compare(*models, metrics=None, names=None) -> pd.DataFrame:
    """Side-by-side cross-validated metrics of several :class:`SpatialML` models."""
    if len(models) == 1 and isinstance(models[0], (list, tuple, dict)):
        models = models[0]
    if isinstance(models, dict):
        names, models = list(models.keys()), list(models.values())
    tasks = {m.task for m in models}
    if len(tasks) > 1:
        raise ValueError("all models must share the same task.")
    task = tasks.pop()
    metrics = metrics or (["AUC", "Brier", "logloss", "accuracy"] if task == "classification"
                          else ["RMSE", "MAE", "R2", "bias"])
    names = names or [f"{m.algorithm}/{m.validation}" for m in models]
    rows = [{"model": nm, "algorithm": m.algorithm, "validation": m.validation,
             **evaluate(m.cv.observed, m.cv.predicted, m.task, metrics)}
            for nm, m in zip(names, models)]
    return pd.DataFrame(rows)


def features(x, coords_: bool = True, rotations=None, lag_vars=None, w=None,
             dist_to: dict | None = None, density_radius: float | None = None):
    """Spatial feature engineering: coordinates, rotated axes, spatial lags,
    distances to target layers and local point density."""
    from .weights import as_weights

    if not is_geo(x):
        raise TypeError("'x' must be a GeoDataFrame.")
    x = x.copy()
    cc = coords(x)
    if coords_:
        x["coord_x"], x["coord_y"] = cc[:, 0], cc[:, 1]
    for a in rotations or []:
        th = np.deg2rad(a)
        x[f"coord_rot{a}"] = cc[:, 0] * np.cos(th) + cc[:, 1] * np.sin(th)
    if lag_vars:
        w = as_weights(w, x)
        for v in lag_vars:
            if x[v].isna().any():
                raise ValueError(f"variable '{v}' has missing values.")
            x[f"lag_{v}"] = w.lag(x[v].to_numpy(float))
    for nm, tg in (dist_to or {}).items():
        tg = tg.to_crs(x.crs) if tg.crs is not None and x.crs is not None else tg
        tu = tg.union_all()
        x[f"dist_{nm}"] = x.geometry.distance(tu).to_numpy()
    if density_radius is not None:
        D = dist_matrix(cc, None, is_longlat(x))
        x["local_density"] = (D <= density_radius).sum(1) - 1
    return x
