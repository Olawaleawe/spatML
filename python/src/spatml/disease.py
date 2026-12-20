"""Disease mapping: SMRs, empirical Bayes smoothing and Bayesian BYM2 models."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy import optimize, special, stats

from ._utils import as_formula, drop_geom, is_geo, rng
from .weights import Neighbors, Weights, as_weights, neighbors


def smooth(observed, expected, w=None, method: str = "global") -> dict:
    """Empirical Bayes (method-of-moments, Marshall 1991) relative risks."""
    O = np.asarray(observed, float)
    E = np.asarray(expected, float)
    r = O / E

    def mom(idx):
        b = O[idx].sum() / E[idx].sum()
        s2 = (E[idx] * (r[idx] - b) ** 2).sum() / E[idx].sum()
        a = max(0.0, s2 - b / E[idx].mean())
        return b, a

    if method == "global":
        b0, a0 = mom(np.arange(len(O)))
        b = np.full(len(O), b0)
        a = np.full(len(O), a0)
    elif method == "local":
        if w is None:
            raise ValueError("'w' is required for local smoothing.")
        w = as_weights(w)
        pr = np.array([mom(np.array([i] + list(w.neighbours[i]))) for i in range(len(O))])
        b, a = pr[:, 0], pr[:, 1]
    else:
        raise ValueError("method must be 'global' or 'local'.")
    with np.errstate(divide="ignore", invalid="ignore"):
        shrink = np.where(a > 0, a / (a + b / E), 0.0)
    return {"rr": b + shrink * (r - b), "raw": r, "shrinkage": shrink,
            "prior_mean": b, "prior_var": a}


def disease(x, observed: str, expected: str | None = None, population: str | None = None,
            smooth_method: str = "global", w=None, conf_level: float = 0.95):
    """Standardised morbidity ratios with exact Poisson intervals and EB smoothing."""
    d = drop_geom(x)
    O = d[observed].to_numpy(float)
    if (O < 0).any():
        raise ValueError("observed counts must be non-negative.")
    if expected is not None:
        E = d[expected].to_numpy(float)
    elif population is not None:
        P = d[population].to_numpy(float)
        E = P * O.sum() / P.sum()
    else:
        raise ValueError("supply either 'expected' or 'population'.")
    if (E <= 0).any():
        raise ValueError("expected counts must be positive.")
    a = 1 - conf_level
    smr = O / E
    lo = np.where(O == 0, 0, stats.chi2.ppf(a / 2, np.maximum(2 * O, 1e-12)) / 2) / E
    hi = stats.chi2.ppf(1 - a / 2, 2 * (O + 1)) / 2 / E
    pl = stats.poisson.cdf(O, E)
    pu = stats.poisson.sf(O - 1, E)
    pv = np.minimum(1, 2 * np.minimum(pl, pu))
    res = pd.DataFrame({"observed": O, "expected": E, "smr": smr, "smr_lower": lo,
                        "smr_upper": hi, "p_value": pv}, index=x.index)
    if smooth_method != "none":
        if smooth_method == "local":
            w = as_weights(w, x)
        eb = smooth(O, E, w=w, method=smooth_method)
        res["eb_rr"] = eb["rr"]
        res["shrinkage"] = eb["shrinkage"]
    out = x.copy().drop(columns=[c for c in res.columns if c in x.columns])
    for c in res.columns:
        out[c] = res[c].values
    out.attrs["disease_info"] = {"observed": observed, "smooth": smooth_method,
                                 "conf_level": conf_level}
    return out


# ------------------------------------------------------------------ BYM2 ----

def _adjacency(w, n):
    nbl = w.neighbours if isinstance(w, (Weights, Neighbors)) else w
    A = np.zeros((n, n))
    for i, v in enumerate(nbl):
        if len(v):
            A[i, list(v)] = 1
    A = np.maximum(A, A.T)
    np.fill_diagonal(A, 0)
    return A


def _components(A):
    n = len(A)
    comp = np.zeros(n, int)
    k = 0
    for s in range(n):
        if comp[s]:
            continue
        k += 1
        queue = [s]
        comp[s] = k
        while queue:
            v = queue.pop(0)
            nbr = np.flatnonzero((A[v] > 0) & (comp == 0))
            comp[nbr] = k
            queue.extend(nbr.tolist())
    return comp


def scaled_icar(A):
    """ICAR precision scaled to unit generalised variance per component (Sorbye & Rue)."""
    n = len(A)
    Q = np.diag(A.sum(1)) - A
    comp = _components(A)
    Qs = np.zeros((n, n))
    scale = {}
    for k in np.unique(comp):
        idx = np.flatnonzero(comp == k)
        if len(idx) == 1:
            Qs[idx[0], idx[0]] = 1
            scale[k] = np.nan
            continue
        sub = Q[np.ix_(idx, idx)]
        ev, V = np.linalg.eigh(sub)
        keep = ev > 1e-8 * ev.max()
        ginv = (V[:, keep] / ev[keep]) @ V[:, keep].T
        scale[k] = np.exp(np.mean(np.log(np.diag(ginv))))
        Qs[np.ix_(idx, idx)] = sub * scale[k]
    return Qs, comp, scale


def _loglik(family, y, eta, N):
    if family == "poisson":
        mu = np.exp(eta)
        ll = stats.poisson.logpmf(y, mu).sum()
        return ll, y - mu, mu
    p = special.expit(eta)
    ll = stats.binom.logpmf(y, N, p).sum()
    return ll, y - N * p, N * p * (1 - p)


def _num_hessian(f, x, eps=1e-3):
    x = np.asarray(x, float)
    k = len(x)
    H = np.zeros((k, k))
    for i in range(k):
        for j in range(i, k):
            ei = np.zeros(k); ej = np.zeros(k)
            ei[i] = eps; ej[j] = eps
            H[i, j] = (f(x + ei + ej) - f(x + ei - ej) - f(x - ei + ej) + f(x - ei - ej)) / (4 * eps ** 2)
            H[j, i] = H[i, j]
    return H


@dataclass
class BYM2Result:
    fixed: pd.DataFrame
    hyper: pd.DataFrame
    areas: object
    mlik: float
    waic: float
    p_waic: float
    dic: float
    p_dic: float
    model: str
    family: str
    formula: str
    threshold: float
    n: int
    n_components: int
    linear_predictor: pd.DataFrame = field(repr=False, default=None)

    def __repr__(self) -> str:
        lab = {"bym2": "BYM2", "besag": "Besag (ICAR)", "iid": "iid"}[self.model]
        with pd.option_context("display.width", 120, "display.precision", 4):
            return (f"<spatml {lab} {self.family} model (native Laplace engine)>\n"
                    f"  Formula: {self.formula}   n = {self.n}, components = {self.n_components}\n"
                    f"  Fixed effects (posterior mean, sd, 95% interval):\n{self.fixed.to_string(index=False)}\n"
                    f"  Hyperparameters (posterior mode and approximate 95% interval):\n"
                    f"{self.hyper.to_string(index=False)}\n"
                    f"  log marginal likelihood = {self.mlik:.2f}; DIC = {self.dic:.2f} "
                    f"(pD = {self.p_dic:.2f}); WAIC = {self.waic:.2f} (pW = {self.p_waic:.2f})\n"
                    f"  Areas with P(exceed {self.threshold}) > 0.8: "
                    f"{int((self.areas['prob_exceed'] > 0.8).sum())}")

    def plot(self, type: str = "rr", **kw):
        from .viz import bym2_map
        return bym2_map(self, type=type, **kw)


def bym2(formula: str, data, expected: str | None = None, population: str | None = None,
         trials: str | None = None, model: str = "bym2", family: str = "poisson", w=None,
         pc_sigma=(1.0, 0.01), threshold: float = 1.0, nsamp: int = 1000,
         seed=None) -> BYM2Result:
    """Bayesian areal model (BYM2, Besag ICAR or iid) fitted by a Laplace approximation.

    The hyperparameters (total SD ``sigma`` with a PC prior, spatial share ``phi``)
    are set at their posterior mode; latent effects are Gaussian-approximated.
    Equivalent to ``spat_bym2(engine = "native")`` in the R package.
    """
    if not is_geo(data):
        raise TypeError("'data' must be a GeoDataFrame of areas.")
    d = drop_geom(data)
    f = as_formula(formula, d)
    y = f.y(d).to_numpy(float)
    Xdf = f.design(d)
    X = Xdf.to_numpy(float)
    n, p = X.shape
    if family == "poisson":
        if expected is not None:
            E = d[expected].to_numpy(float)
        elif population is not None:
            E = d[population].to_numpy(float) * y.sum() / d[population].sum()
        else:
            raise ValueError("supply 'expected' or 'population' for the Poisson family.")
        off = np.log(E)
        N = None
    else:
        if trials is None:
            raise ValueError("supply 'trials' for the binomial family.")
        N = d[trials].to_numpy(float)
        off = np.zeros(n)
        E = None
    A = None
    if model != "iid":
        w = w if w is not None else neighbors(data, "queen")
        A = _adjacency(w, n)
    g = rng(seed)
    has_v = model in ("bym2", "iid")
    has_u = model in ("bym2", "besag")
    blocks = [np.eye(p) * 1e-3]
    if has_v:
        blocks.append(np.eye(n))
    if has_u:
        Qu, comp, _ = scaled_icar(A)
        Qu = Qu.copy()
        for k in np.unique(comp):
            idx = np.flatnonzero(comp == k)
            if len(idx) > 1:
                Qu[np.ix_(idx, idx)] += 1e4 / len(idx)
        blocks.append(Qu)
    dims = [b.shape[0] for b in blocks]
    m = sum(dims)
    P = np.zeros((m, m))
    st = np.cumsum([0] + dims)
    for b, blk in enumerate(blocks):
        P[st[b]:st[b + 1], st[b]:st[b + 1]] = blk
    logdetP = np.linalg.slogdet(P)[1]

    def Mfun(sigma, phi):
        parts = [X]
        if model == "bym2":
            parts += [np.eye(n) * sigma * np.sqrt(1 - phi), np.eye(n) * sigma * np.sqrt(phi)]
        else:
            parts += [np.eye(n) * sigma]
        return np.hstack(parts)

    z_start = np.zeros(m)
    init = np.log(y.sum() / np.exp(off).sum()) if family == "poisson" else special.logit(y.sum() / N.sum())
    if Xdf.columns[0] == "(Intercept)":
        z_start[0] = init

    def mode_fit(M, z):
        obj_old = -np.inf
        for _ in range(100):
            eta = off + M @ z
            ll, gr, W = _loglik(family, y, eta, N)
            H = (M * W[:, None]).T @ M + P
            grad = M.T @ gr - P @ z
            step = np.linalg.solve(H, grad)
            obj = ll - 0.5 * z @ P @ z
            t = 1.0
            while True:
                zn = z + t * step
                on = _loglik(family, y, off + M @ zn, N)[0] - 0.5 * zn @ P @ zn
                if np.isfinite(on) and on >= obj - 1e-10:
                    break
                t /= 2
                if t < 1e-8:
                    zn, on = z, obj
                    break
            z = zn
            if abs(on - obj_old) < 1e-9:
                break
            obj_old = on
        eta = off + M @ z
        ll, gr, W = _loglik(family, y, eta, N)
        H = (M * W[:, None]).T @ M + P
        return z, H, ll, ll - 0.5 * z @ P @ z

    lam = -np.log(pc_sigma[1]) / pc_sigma[0]
    state = {"z": z_start}

    def lmarg(th):
        sigma = np.exp(th[0])
        phi = special.expit(th[1]) if model == "bym2" else 1.0
        M = Mfun(sigma, phi)
        z, H, ll, obj = mode_fit(M, state["z"])
        state["z"] = z
        ldH = np.linalg.slogdet(H)[1]
        lp = np.log(lam) - lam * sigma + th[0]
        if model == "bym2":
            lp += np.log(phi) + np.log(1 - phi)
        return obj - 0.5 * ldH + 0.5 * logdetP + lp

    neg = lambda t: -lmarg(np.atleast_1d(t))  # noqa: E731
    if model == "bym2":
        opt = optimize.minimize(neg, np.array([np.log(0.5), 0.0]), method="Nelder-Mead",
                                options={"xatol": 1e-6, "fatol": 1e-10, "maxiter": 1000})
        th, fval = opt.x, opt.fun
    else:
        o1 = optimize.minimize_scalar(neg, bounds=(-8, 3), method="bounded",
                                      options={"xatol": 1e-6})
        th, fval = np.array([o1.x]), o1.fun
    try:
        Vth = np.linalg.inv(_num_hessian(neg, th))
    except np.linalg.LinAlgError:
        Vth = np.full((len(th), len(th)), np.nan)
    sigma = np.exp(th[0])
    phi = special.expit(th[1]) if model == "bym2" else np.nan
    M = Mfun(sigma, phi if model == "bym2" else 1.0)
    z, H, _, _ = mode_fit(M, state["z"])
    V = np.linalg.inv(H)
    beta = z[:p]
    sdb = np.sqrt(np.diag(V)[:p])
    q = stats.norm.ppf(0.975)
    fixed = pd.DataFrame({"term": Xdf.columns, "mean": beta, "sd": sdb,
                          "lower": beta - q * sdb, "upper": beta + q * sdb,
                          "exp_mean": np.exp(beta)})
    se_th = np.sqrt(np.maximum(np.diag(Vth), 0))
    hyper = [["sigma (total SD of area effects)", sigma, np.exp(th[0] - q * se_th[0]),
              np.exp(th[0] + q * se_th[0])]]
    hyper.append(["precision (1/sigma^2)", 1 / sigma ** 2, 1 / hyper[0][3] ** 2,
                  1 / hyper[0][2] ** 2])
    if model == "bym2":
        hyper.append(["phi (spatial share of variance)", phi,
                      special.expit(th[1] - q * se_th[1]), special.expit(th[1] + q * se_th[1])])
    hyper = pd.DataFrame(hyper, columns=["parameter", "mode", "lower", "upper"])
    lp_mean = M @ z
    lp_sd = np.sqrt(np.maximum(((M @ V) * M).sum(1), 0))
    B = M[:, p:]
    re_mean = B @ z[p:]
    re_sd = np.sqrt(np.maximum(((B @ V[p:, p:]) * B).sum(1), 0))
    if family == "poisson":
        trans, lthr = np.exp, np.log(threshold)
        rr_mean = np.exp(lp_mean + lp_sd ** 2 / 2)
    else:
        trans = special.expit
        lthr = special.logit(min(max(threshold, 1e-9), 1 - 1e-9))
        rr_mean = trans(lp_mean)
    pre = "rr" if family == "poisson" else "prob"
    areas = pd.DataFrame({f"{pre}_mean": rr_mean, f"{pre}_median": trans(lp_mean),
                          f"{pre}_lower": trans(lp_mean - q * lp_sd),
                          f"{pre}_upper": trans(lp_mean + q * lp_sd),
                          "prob_exceed": stats.norm.cdf((lp_mean - lthr) / lp_sd),
                          "re_mean": re_mean, "re_sd": re_sd})
    L = np.linalg.cholesky(V)
    Z = z[:, None] + L @ g.standard_normal((len(z), nsamp))
    Eta = off[:, None] + M @ Z
    if family == "poisson":
        pll = stats.poisson.logpmf(y[:, None], np.exp(Eta))
    else:
        pll = stats.binom.logpmf(y[:, None], N[:, None], special.expit(Eta))
    lppd = np.log(np.exp(pll).mean(1)).sum()
    pwaic = pll.var(1, ddof=1).sum()
    dev = -2 * pll.sum(0)
    dmean = -2 * _loglik(family, y, off + lp_mean, N)[0]
    out = data.copy()
    out["observed"] = y
    out["expected"] = E if E is not None else np.nan
    for c in areas.columns:
        out[c] = areas[c].values
    ncomp = n if A is None else int(_components(A).max())
    return BYM2Result(fixed, hyper, out, -fval, -2 * (lppd - pwaic), pwaic,
                      2 * dev.mean() - dmean, dev.mean() - dmean, model, family,
                      f.text, threshold, n, ncomp,
                      pd.DataFrame({"mean": lp_mean, "sd": lp_sd}))
