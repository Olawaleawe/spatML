"""Global and local spatial autocorrelation."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy import stats

from ._utils import p_adjust, resolve_var, rng
from .weights import as_weights


@dataclass
class MoranResult:
    I: float
    expected: float
    variance: float
    z: float
    p_value: float
    p_sim: float
    nsim: int
    n: int
    alternative: str
    assumption: str
    var: str | None = None
    sim: np.ndarray | None = field(default=None, repr=False)

    def __repr__(self) -> str:
        s = (f"<Global Moran's I>\n  Variable      : {self.var or 'x'} (n = {self.n})\n"
             f"  Moran's I     : {self.I:.4f}   E[I] = {self.expected:.4f}   "
             f"Var[I] = {self.variance:.6f}\n"
             f"  z ({self.assumption}) = {self.z:.3f}, p = {self.p_value:.4g} "
             f"({self.alternative})")
        if self.nsim > 0:
            s += f"\n  Permutation test: p = {self.p_sim:.4g} ({self.nsim} simulations)"
        return s

    def plot(self, **kw):
        from .viz import moran_permutation_plot
        return moran_permutation_plot(self, **kw)


def _pvalue(z, alternative):
    if alternative == "greater":
        return stats.norm.sf(z)
    if alternative == "less":
        return stats.norm.cdf(z)
    return 2 * stats.norm.sf(abs(z))


def moran(x, w=None, var=None, nsim: int = 999, alternative: str = "greater",
          assumption: str = "randomisation", seed=None) -> MoranResult:
    """Global Moran's I with analytical and permutation inference."""
    z0, parent = resolve_var(x, var)
    w = as_weights(w, parent if parent is not None else None)
    n = len(z0)
    if n != w.n:
        raise ValueError("length of 'x' does not match 'w'.")
    if np.isnan(z0).any():
        raise ValueError("missing values are not allowed.")
    W = w.sparse
    z = z0 - z0.mean()
    S0 = W.sum()

    def stat(zz):
        return (n / S0) * float(zz @ (W @ zz)) / float(zz @ zz)

    I = stat(z)
    EI = -1.0 / (n - 1)
    Wsym = W + W.T
    S1 = 0.5 * Wsym.multiply(Wsym).sum()
    rs = np.asarray(W.sum(axis=1)).ravel()
    cs = np.asarray(W.sum(axis=0)).ravel()
    S2 = float(((rs + cs) ** 2).sum())
    if assumption == "normality":
        VI = (n ** 2 * S1 - n * S2 + 3 * S0 ** 2) / ((n ** 2 - 1) * S0 ** 2) - EI ** 2
    else:
        b2 = n * (z ** 4).sum() / (z ** 2).sum() ** 2
        VI = ((n * ((n ** 2 - 3 * n + 3) * S1 - n * S2 + 3 * S0 ** 2)
               - b2 * ((n ** 2 - n) * S1 - 2 * n * S2 + 6 * S0 ** 2))
              / ((n - 1) * (n - 2) * (n - 3) * S0 ** 2) - EI ** 2)
    zs = (I - EI) / np.sqrt(VI)
    p = _pvalue(zs, alternative)
    sim, p_sim = None, np.nan
    if nsim > 0:
        g = rng(seed)
        sim = np.array([stat(g.permutation(z)) for _ in range(nsim)])
        ge, le = (sim >= I).sum(), (sim <= I).sum()
        p_sim = {"greater": (1 + ge) / (nsim + 1), "less": (1 + le) / (nsim + 1),
                 "two.sided": min(1.0, 2 * (1 + min(ge, le)) / (nsim + 1))}[alternative]
    return MoranResult(I, EI, VI, zs, p, p_sim, nsim, n, alternative, assumption, var, sim)


LISA_LEVELS = ["High-High", "Low-Low", "High-Low", "Low-High", "Not significant"]
HOTSPOT_LEVELS = ["Hot spot (99%)", "Hot spot (95%)", "Hot spot (90%)", "Not significant",
                  "Cold spot (90%)", "Cold spot (95%)", "Cold spot (99%)"]


def local_moran(x, w=None, var=None, nsim: int = 499, alpha: float = 0.05,
                p_adjust_method: str = "none", variance: str = "total", seed=None):
    """Local Moran's I (LISA) with conditional-permutation inference.

    Returns a (Geo)DataFrame with columns ``Ii``, ``E_Ii``, ``Var_Ii``, ``Z_Ii``,
    ``p_value``, ``p_sim``, ``p_used``, ``quadrant`` and ``cluster``.
    """
    v, parent = resolve_var(x, var)
    w = as_weights(w, parent)
    n = len(v)
    if n != w.n:
        raise ValueError("length of 'x' does not match 'w'.")
    z = v - v.mean()
    m2 = (z ** 2).sum() / n
    lag = w.lag(z)
    Ii = z / m2 * lag
    wi = np.array([s.sum() for s in w.weights])
    wi2 = np.array([(s ** 2).sum() for s in w.weights])
    b2 = ((z ** 4).sum() / n) / m2 ** 2
    if variance == "total":
        EIi = -wi / (n - 1)
        VIi = (wi2 * (n - b2) / (n - 1) + (wi ** 2 - wi2) * (2 * b2 - n)
               / ((n - 1) * (n - 2)) - EIi ** 2)
    else:
        EIi = -(z ** 2 * wi) / ((n - 1) * m2)
        VIi = (z / m2) ** 2 * (n / (n - 2)) * (wi2 - wi ** 2 / (n - 1)) * (m2 - z ** 2 / (n - 1))
    with np.errstate(divide="ignore", invalid="ignore"):
        ZIi = (Ii - EIi) / np.sqrt(VIi)
    p = 2 * stats.norm.sf(np.abs(ZIi))
    p_sim = np.full(n, np.nan)
    if nsim > 0:
        g = rng(seed)
        for i in range(n):
            nbi = w.neighbours[i]
            ki = len(nbi)
            if ki == 0:
                continue
            pool = np.delete(z, i)
            idx = np.argsort(g.random((nsim, n - 1)), axis=1)[:, :ki]
            sims = (pool[idx] * w.weights[i]).sum(axis=1) * z[i] / m2
            ge, le = (sims >= Ii[i]).sum(), (sims <= Ii[i]).sum()
            p_sim[i] = (min(ge, le) + 1) / (nsim + 1)
    p_use = p_adjust(p_sim if nsim > 0 else p, p_adjust_method)
    quad = np.where((z >= 0) & (lag >= 0), "High-High",
                    np.where((z < 0) & (lag < 0), "Low-Low",
                             np.where((z >= 0) & (lag < 0), "High-Low", "Low-High")))
    cl = np.where(np.isfinite(p_use) & (p_use < alpha), quad, "Not significant")
    res = pd.DataFrame({"Ii": Ii, "E_Ii": EIi, "Var_Ii": VIi, "Z_Ii": ZIi, "p_value": p,
                        "p_sim": p_sim, "p_used": p_use, "quadrant": quad,
                        "cluster": pd.Categorical(cl, categories=LISA_LEVELS)})
    out = _attach(parent, res)
    out.attrs["lisa_info"] = {"alpha": alpha, "nsim": nsim, "p_adjust": p_adjust_method,
                              "var": var}
    return out


def _attach(parent, res: pd.DataFrame):
    if parent is None:
        return res
    out = parent.copy()
    out = out.drop(columns=[c for c in res.columns if c in out.columns])
    res.index = out.index
    for c in res.columns:
        out[c] = res[c].values if not isinstance(res[c].dtype, pd.CategoricalDtype) \
            else res[c].values
    return out


def getis_ord(x, w=None, var=None, star: bool = True, p_adjust_method: str = "none"):
    """Getis-Ord Gi / Gi* hot-spot statistics."""
    xx, parent = resolve_var(x, var)
    w = as_weights(w, parent)
    n = len(xx)
    if n != w.n:
        raise ValueError("length of 'x' does not match 'w'.")
    nb = w.neighbours
    if star:
        nb = [sorted(set([i] + list(nb[i]))) for i in range(n)]
        wts = [np.full(len(v), 1.0 / len(v)) if w.style == "W" else np.ones(len(v))
               for v in nb]
    else:
        wts = w.weights
    Gz = np.full(n, np.nan)
    for i in range(n):
        xs = xx if star else np.delete(xx, i)
        nn = n if star else n - 1
        xbar = xs.mean()
        s = np.sqrt((xs ** 2).sum() / nn - xbar ** 2)
        wi = wts[i]
        if len(wi) == 0:
            continue
        Wi, S1i = wi.sum(), (wi ** 2).sum()
        num = (wi * xx[nb[i]]).sum() - xbar * Wi
        den = s * np.sqrt((nn * S1i - Wi ** 2) / (nn - 1))
        Gz[i] = num / den
    p = p_adjust(2 * stats.norm.sf(np.abs(Gz)), p_adjust_method)
    hs = np.full(n, "Not significant", dtype=object)
    for lvl, cond in [("99%", 0.01), ("95%", 0.05), ("90%", 0.10)][::-1]:
        hs[(Gz > 0) & (p < cond)] = f"Hot spot ({lvl})"
        hs[(Gz < 0) & (p < cond)] = f"Cold spot ({lvl})"
    res = pd.DataFrame({"Gi_z": Gz, "p_value": p,
                        "hotspot": pd.Categorical(hs, categories=HOTSPOT_LEVELS)})
    out = _attach(parent, res)
    out.attrs["getis_info"] = {"star": star, "var": var}
    return out


def moran_scatter_data(x, w=None, var=None) -> pd.DataFrame:
    """Standardised values and their spatial lag (for a Moran scatterplot)."""
    v, parent = resolve_var(x, var)
    w = as_weights(w, parent)
    z = (v - v.mean()) / v.std(ddof=1)
    return pd.DataFrame({"z": z, "lag": w.lag(z)})
