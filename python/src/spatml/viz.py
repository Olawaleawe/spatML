"""Advanced visualisation for spatial statistics and geospatial AI.

All static figures use matplotlib and return ``(fig, ax)`` or ``(fig, axes)``;
interactive maps use plotly (``pip install spatml[interactive]``).

Highlights beyond the R package:

* classified choropleths (quantiles, equal intervals, Fisher-Jenks natural breaks,
  standard deviations, head/tail breaks) with a histogram legend;
* bivariate choropleths and value-by-alpha uncertainty maps;
* LISA dashboards (cluster map, significance map and Moran scatterplot);
* funnel plots for disease mapping and four-panel BYM2 summaries;
* GWR coefficient maps with significance masking;
* kriging/SPDE surfaces with contours and hillshade, and 3-D surfaces;
* SHAP beeswarm, dependence, waterfall and small-multiple maps, local
  dominant-feature maps;
* conformal interval-width maps, area-of-applicability maps, fairness plots and
  a one-page responsible-AI audit dashboard.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from ._utils import coords, is_geo, is_polygonal

# --------------------------------------------------------------- theme ------

PALETTE = {
    "blue": "#2166AC", "red": "#B2182B", "grey": "#8C8C8C", "light": "#F0F0F0",
    "accent": "#1B9E77", "gold": "#E6AB02",
}
LISA_COLOURS = {"High-High": "#D7191C", "Low-Low": "#2C7BB6", "High-Low": "#FDAE61",
                "Low-High": "#ABD9E9", "Not significant": "#EEEEEE"}
HOTSPOT_COLOURS = {"Hot spot (99%)": "#B2182B", "Hot spot (95%)": "#EF8A62",
                   "Hot spot (90%)": "#FDDBC7", "Not significant": "#EEEEEE",
                   "Cold spot (90%)": "#D1E5F0", "Cold spot (95%)": "#67A9CF",
                   "Cold spot (99%)": "#2166AC"}
BIVARIATE = {  # Stevens-style 3 x 3 (rows: y low->high, cols: x low->high)
    "blue_pink": [["#e8e8e8", "#e4acac", "#c85a5a"],
                  ["#b0d5df", "#ad9ea5", "#985356"],
                  ["#64acbe", "#627f8c", "#574249"]],
    "green_purple": [["#e8e8e8", "#dfb0d6", "#be64ac"],
                     ["#ace4e4", "#a5add3", "#8c62aa"],
                     ["#5ac8c8", "#5698b9", "#3b4994"]],
}


def _plt():
    import matplotlib.pyplot as plt
    return plt


def set_theme(font_size: float = 10):
    """Apply the spatml figure style (clean, light grid, colour-blind friendly)."""
    plt = _plt()
    plt.rcParams.update({
        "figure.dpi": 110, "savefig.dpi": 300, "savefig.bbox": "tight",
        "font.size": font_size, "axes.titlesize": font_size + 2, "axes.titleweight": "bold",
        "axes.titlelocation": "left", "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.color": "#E5E5E5", "grid.linewidth": 0.6,
        "axes.edgecolor": "#808080", "legend.frameon": False,
        "axes.prop_cycle": plt.cycler(color=["#1B9E77", "#D95F02", "#7570B3", "#E7298A",
                                             "#66A61E", "#E6AB02", "#A6761D", "#666666"]),
    })


def _ax(ax=None, figsize=(6.5, 5)):
    plt = _plt()
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure
    return fig, ax


def _map_axes(ax, title=None, subtitle=None):
    ax.set_axis_off()
    ax.set_aspect("equal")
    if title:
        ax.set_title(title + (f"\n{subtitle}" if subtitle else ""), loc="left")


def _north_scale(ax, gdf=None):
    """Add a north arrow and a scale bar (projected CRS only)."""
    ax.annotate("N", xy=(0.97, 0.16), xytext=(0.97, 0.06), xycoords="axes fraction",
                ha="center", va="center", fontsize=9, fontweight="bold",
                arrowprops=dict(arrowstyle="-|>", color="#333333", lw=1.2))
    if gdf is None or gdf.crs is None or gdf.crs.is_geographic:
        return
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    span = (x1 - x0) * 0.2
    mag = 10 ** np.floor(np.log10(span))
    length = max(m * mag for m in (1, 2, 5) if m * mag <= span)
    unit, div = ("km", 1000) if length >= 1000 else ("m", 1)
    xs, ys = x0 + 0.04 * (x1 - x0), y0 + 0.04 * (y1 - y0)
    ax.plot([xs, xs + length], [ys, ys], color="#333333", lw=3, solid_capstyle="butt")
    ax.text(xs + length / 2, ys + 0.015 * (y1 - y0), f"{length / div:g} {unit}",
            ha="center", va="bottom", fontsize=8)


def _plot_geo(gdf, ax, column=None, color=None, cmap=None, norm=None, categorical=False,
              edgecolor="#555555", linewidth=0.15, markersize=18, **kw):
    pts = not is_polygonal(gdf)
    args = dict(ax=ax, cmap=cmap, norm=norm, **kw)
    if pts:
        args.update(markersize=markersize, edgecolor="white", linewidth=0.3)
    else:
        args.update(edgecolor=edgecolor, linewidth=linewidth)
    if column is None:
        gdf.plot(color=color or "#BBBBBB", **{k: v for k, v in args.items() if k not in ("cmap", "norm")})
    elif color is not None:
        gdf.plot(color=color, **{k: v for k, v in args.items() if k not in ("cmap", "norm")})
    else:
        gdf.plot(column=column, categorical=categorical, **args)
    return ax


# --------------------------------------------------------- classification ---

def _fisher_jenks(values, k):
    x = np.sort(values)
    n = len(x)
    if n > 2000:  # sample for speed, keep extremes
        idx = np.linspace(0, n - 1, 2000).astype(int)
        x = x[idx]
        n = len(x)
    cs = np.concatenate([[0], np.cumsum(x)])
    cs2 = np.concatenate([[0], np.cumsum(x * x)])

    def ssd(i, j):  # inclusive i..j (0-based)
        s = cs[j + 1] - cs[i]
        return cs2[j + 1] - cs2[i] - s * s / (j - i + 1)

    cost = np.full((k + 1, n), np.inf)
    back = np.zeros((k + 1, n), int)
    for j in range(n):
        cost[1, j] = ssd(0, j)
    for m in range(2, k + 1):
        for j in range(m - 1, n):
            best, arg = np.inf, m - 1
            for i in range(m - 1, j + 1):
                c = cost[m - 1, i - 1] + ssd(i, j)
                if c < best:
                    best, arg = c, i
            cost[m, j], back[m, j] = best, arg
    cuts, j = [], n - 1
    for m in range(k, 1, -1):
        i = back[m, j]
        cuts.append(x[i - 1])
        j = i - 1
    return sorted(cuts)


def classify(values, scheme: str = "quantiles", k: int = 5) -> np.ndarray:
    """Class break points (upper bounds, including the maximum).

    ``scheme``: ``quantiles``, ``equal``, ``natural`` (Fisher-Jenks), ``std``
    (mean +/- standard deviations), ``headtail`` (head/tail breaks for heavy tails)
    or a list of explicit breaks.
    """
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    if not isinstance(scheme, str):
        b = np.asarray(scheme, float)
        return np.unique(np.append(b[b < v.max()], v.max()))
    if scheme == "quantiles":
        b = np.quantile(v, np.linspace(0, 1, k + 1)[1:])
    elif scheme == "equal":
        b = np.linspace(v.min(), v.max(), k + 1)[1:]
    elif scheme == "natural":
        b = np.append(_fisher_jenks(v, k), v.max())
    elif scheme == "std":
        m, s = v.mean(), v.std(ddof=1)
        half = (k - 1) / 2
        b = m + s * (np.arange(k) - half + 0.5)
        b = np.append(b[(b > v.min()) & (b < v.max())], v.max())
    elif scheme == "headtail":
        b, cur = [], v
        while len(cur) > 1 and len(b) < k - 1:
            m = cur.mean()
            b.append(m)
            head = cur[cur > m]
            if len(head) / len(cur) > 0.4 or len(head) < 2:
                break
            cur = head
        b = np.append(b, v.max())
    else:
        raise ValueError("unknown classification scheme.")
    return np.unique(b)


def _class_index(v, breaks):
    return np.clip(np.searchsorted(breaks, v, side="left"), 0, len(breaks) - 1)


def choropleth(gdf, column: str, scheme: str | None = "quantiles", k: int = 5,
               cmap: str = "YlOrRd", title: str | None = None, histogram_legend: bool = True,
               diverging_at: float | None = None, ax=None, figsize=(8, 5.5), north: bool = False):
    """Classified (or continuous if ``scheme=None``) choropleth / point map.

    With ``histogram_legend=True`` the legend is a histogram of the values coloured by
    class, so readers see both the classes and the distribution.
    ``diverging_at`` centres a continuous diverging palette (e.g. 1 for relative risks).
    """
    import matplotlib as mpl
    plt = _plt()
    fig, ax = _ax(ax, figsize)
    v = gdf[column].to_numpy(float)
    if scheme is None:
        if diverging_at is not None:
            span = np.nanmax(np.abs(v - diverging_at))
            norm = mpl.colors.TwoSlopeNorm(diverging_at, diverging_at - span, diverging_at + span)
            cmap = cmap if cmap != "YlOrRd" else "RdBu_r"
        else:
            norm = mpl.colors.Normalize(np.nanmin(v), np.nanmax(v))
        _plot_geo(gdf, ax, column, cmap=cmap, norm=norm)
        sm = mpl.cm.ScalarMappable(norm=norm, cmap=cmap)
        fig.colorbar(sm, ax=ax, shrink=0.6, label=column)
    else:
        br = classify(v, scheme, k)
        cols = mpl.colormaps[cmap](np.linspace(0.12, 0.95, len(br)))
        idx = _class_index(v, br)
        colours = [mpl.colors.to_hex(cols[i]) if np.isfinite(vv) else "#FFFFFF"
                   for i, vv in zip(idx, v)]
        _plot_geo(gdf, ax, column, color=colours)
        lo = np.concatenate([[np.nanmin(v)], br[:-1]])
        if histogram_legend:
            ins = ax.inset_axes([1.06, 0.0, 0.34, 0.36])
            bins = np.linspace(np.nanmin(v), np.nanmax(v), 30)
            cnt, edges = np.histogram(v[np.isfinite(v)], bins)
            mids = (edges[:-1] + edges[1:]) / 2
            ins.bar(mids, cnt, width=np.diff(edges), color=[cols[_class_index(m, br)] for m in mids],
                    edgecolor="white", linewidth=0.3)
            for b in br[:-1]:
                ins.axvline(b, color="#333333", lw=0.6, ls=":")
            ins.set_title(f"{column}\n({scheme}, {len(br)} classes)", fontsize=8, loc="left")
            ins.tick_params(labelsize=7)
            ins.grid(False)
            ins.spines[["top", "right"]].set_visible(False)
        handles = [mpl.patches.Patch(color=cols[i], label=f"{lo[i]:.3g} – {br[i]:.3g}")
                   for i in range(len(br))]
        ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=8,
                  title=None if histogram_legend else column)
    _map_axes(ax, title or column)
    if north:
        _north_scale(ax, gdf)
    return fig, ax


def bivariate_choropleth(gdf, x: str, y: str, palette: str = "blue_pink", title=None,
                         ax=None, figsize=(8, 6)):
    """Bivariate (3 x 3 tertile) choropleth with a square legend."""
    fig, ax = _ax(ax, figsize)
    pal = BIVARIATE[palette]
    qx = _class_index(gdf[x].to_numpy(float), np.quantile(gdf[x], [1 / 3, 2 / 3, 1]))
    qy = _class_index(gdf[y].to_numpy(float), np.quantile(gdf[y], [1 / 3, 2 / 3, 1]))
    colours = [pal[j][i] for i, j in zip(qx, qy)]
    _plot_geo(gdf, ax, x, color=colours)
    _map_axes(ax, title or f"{x} and {y}")
    leg = ax.inset_axes([0.0, 0.02, 0.2, 0.2])
    for i in range(3):
        for j in range(3):
            leg.add_patch(_plt().Rectangle((i, j), 1, 1, color=pal[j][i]))
    leg.set_xlim(0, 3); leg.set_ylim(0, 3)
    leg.set_xticks([]); leg.set_yticks([])
    leg.set_xlabel(f"{x} →", fontsize=8); leg.set_ylabel(f"{y} →", fontsize=8)
    leg.set_aspect("equal"); leg.grid(False)
    for s in leg.spines.values():
        s.set_visible(False)
    return fig, ax


def value_by_alpha(gdf, value: str, uncertainty: str, cmap: str = "viridis", k_alpha: int = 4,
                   title=None, ax=None, figsize=(8.5, 5.5), points=None, center: float | None = None,
                   log: bool = False):
    """Value-by-alpha map: colour shows the estimate, opacity its certainty.

    Areas (or grid cells) with large ``uncertainty`` fade towards white, so precise
    estimates dominate visually (Roth, Woodruff & Johnson 2010). A 2-D legend
    crosses value classes with uncertainty classes.
    """
    import matplotlib as mpl
    fig, ax = _ax(ax, figsize)
    raw = gdf[value].to_numpy(float)
    v = np.log(raw) if log else raw
    u = gdf[uncertainty].to_numpy(float)
    if center is not None:
        c0 = np.log(center) if log else center
        span = np.nanmax(np.abs(v - c0))
        norm = mpl.colors.TwoSlopeNorm(c0, c0 - span, c0 + span)
    else:
        norm = mpl.colors.Normalize(np.nanmin(v), np.nanmax(v))
    base = mpl.colormaps[cmap](norm(v))
    ub = np.quantile(u, np.linspace(0, 1, k_alpha + 1)[1:])
    alpha_levels = np.linspace(1.0, 0.18, k_alpha)
    a = alpha_levels[_class_index(u, ub)]
    rgba = base.copy()
    rgba[:, :3] = rgba[:, :3] * a[:, None] + (1 - a[:, None])
    rgba[:, 3] = 1
    if is_polygonal(gdf) or not _is_regular_grid(gdf):
        _plot_geo(gdf, ax, value, color=[mpl.colors.to_hex(c) for c in rgba])
    else:
        img, ext = _to_raster(gdf, None, rgba=rgba)
        ax.imshow(img, extent=ext, origin="lower", interpolation="nearest")
    if points is not None:
        cc = coords(points)
        ax.scatter(cc[:, 0], cc[:, 1], s=7, c="white", edgecolor="black", lw=0.4)
    _map_axes(ax, title or f"{value} (opacity = certainty)")
    leg = ax.inset_axes([1.03, 0.1, 0.28, 0.55])
    vb = np.linspace(norm.vmin, norm.vmax, 5)
    for i in range(4):
        for j in range(k_alpha):
            c = np.array(mpl.colormaps[cmap](norm((vb[i] + vb[i + 1]) / 2)))
            c[:3] = c[:3] * alpha_levels[j] + (1 - alpha_levels[j])
            leg.add_patch(_plt().Rectangle((i, j), 1, 1, color=c))
    leg.set_xlim(0, 4); leg.set_ylim(k_alpha, 0)
    leg.set_xticks([0, 4]); leg.set_xticklabels([f"{np.exp(vb[0]) if log else vb[0]:.3g}",
                                         f"{np.exp(vb[-1]) if log else vb[-1]:.3g}"], fontsize=7)
    leg.set_yticks([0, k_alpha]); leg.set_yticklabels([f"{u.min():.2g}", f"{u.max():.2g}"], fontsize=7)
    leg.set_xlabel(value, fontsize=8); leg.set_ylabel(uncertainty, fontsize=8)
    leg.grid(False)
    return fig, ax


# ------------------------------------------------------- autocorrelation ----

def moran_permutation_plot(m, ax=None):
    fig, ax = _ax(ax, (6, 4))
    if m.sim is None:
        raise ValueError("no permutations stored; rerun with nsim > 0.")
    ax.hist(m.sim, bins=30, color="#BDBDBD", edgecolor="white")
    ax.axvline(m.I, color=PALETTE["red"], lw=2)
    ax.axvline(m.expected, color="#555555", lw=1, ls="--")
    ax.set_title(f"Moran's I permutation distribution\nObserved I = {m.I:.3f}, pseudo p = {m.p_sim:.3g}")
    ax.set_xlabel("Moran's I under spatial randomness")
    ax.set_ylabel("Count")
    return fig, ax


def moran_scatter(x, w=None, var=None, labels=None, ax=None):
    """Moran scatterplot coloured by quadrant with the regression slope (= Moran's I)."""
    from .autocorrelation import moran_scatter_data
    d = moran_scatter_data(x, w, var)
    fig, ax = _ax(ax, (5.5, 5))
    quad = np.where((d.z >= 0) & (d.lag >= 0), "High-High",
                    np.where((d.z < 0) & (d.lag < 0), "Low-Low",
                             np.where(d.z >= 0, "High-Low", "Low-High")))
    ax.axhline(0, color="#999999", lw=0.8)
    ax.axvline(0, color="#999999", lw=0.8)
    for q, c in LISA_COLOURS.items():
        if q == "Not significant":
            continue
        s = quad == q
        ax.scatter(d.z[s], d.lag[s], s=22, color=c, edgecolor="white", lw=0.4, label=q)
    b = np.polyfit(d.z, d.lag, 1)
    xs = np.linspace(d.z.min(), d.z.max(), 10)
    ax.plot(xs, np.polyval(b, xs), color="#333333", lw=1.4)
    ax.set_xlabel(f"Standardised {var or 'x'}")
    ax.set_ylabel("Spatial lag")
    ax.set_title(f"Moran scatterplot (slope = {b[0]:.3f})")
    ax.legend(fontsize=8, loc="upper left")
    return fig, ax


def lisa_map(lisa, ax=None, title=None, figsize=(8, 5)):
    """LISA cluster map from :func:`spatml.local_moran`."""
    import matplotlib as mpl
    fig, ax = _ax(ax, figsize)
    cl = lisa["cluster"].astype(str)
    _plot_geo(lisa, ax, "cluster", color=[LISA_COLOURS[c] for c in cl])
    info = lisa.attrs.get("lisa_info", {})
    handles = [mpl.patches.Patch(color=c, label=f"{q} ({(cl == q).sum()})") for q, c in LISA_COLOURS.items()]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=3, fontsize=8)
    sub = f"alpha = {info.get('alpha', 0.05)}" + (
        f", {info['p_adjust']} adjusted" if info.get("p_adjust", "none") != "none" else "")
    _map_axes(ax, title or "Local Moran's I cluster map", sub)
    return fig, ax


def lisa_dashboard(lisa, x=None, w=None, var=None, figsize=(18, 5.6)):
    """Three panels: LISA clusters, significance levels and the Moran scatterplot."""
    import matplotlib as mpl
    plt = _plt()
    fig, axes = plt.subplots(1, 3, figsize=figsize, gridspec_kw={"width_ratios": [1.3, 1.3, 1]})
    lisa_map(lisa, ax=axes[0], title="Cluster map")
    p = lisa["p_used"].to_numpy()
    lev = np.select([p < 0.001, p < 0.01, p < 0.05], ["p < 0.001", "p < 0.01", "p < 0.05"], "n.s.")
    pc = {"p < 0.001": "#00441B", "p < 0.01": "#238B45", "p < 0.05": "#74C476", "n.s.": "#EEEEEE"}
    _plot_geo(lisa, axes[1], "p_used", color=[pc[v] for v in lev])
    axes[1].legend(handles=[mpl.patches.Patch(color=c, label=f"{k} ({(lev == k).sum()})")
                            for k, c in pc.items()], loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=2, fontsize=8)
    _map_axes(axes[1], "Significance map")
    moran_scatter(x if x is not None else lisa, w, var or lisa.attrs.get("lisa_info", {}).get("var"),
                  ax=axes[2])
    fig.tight_layout()
    return fig, axes


def hotspot_map(getis, ax=None, title=None, figsize=(8, 5)):
    """Getis-Ord Gi* hot- and cold-spot map."""
    import matplotlib as mpl
    fig, ax = _ax(ax, figsize)
    hs = getis["hotspot"].astype(str)
    _plot_geo(getis, ax, "hotspot", color=[HOTSPOT_COLOURS[h] for h in hs])
    ax.legend(handles=[mpl.patches.Patch(color=c, label=f"{k} ({(hs == k).sum()})")
                       for k, c in HOTSPOT_COLOURS.items()],
              loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=4, fontsize=8)
    star = getis.attrs.get("getis_info", {}).get("star", True)
    _map_axes(ax, title or f"Getis-Ord {'Gi*' if star else 'Gi'} hot spots")
    return fig, ax


# ------------------------------------------------------- disease mapping ----

def funnel_plot(dm, ax=None, conf=(0.95, 0.998), label: str | None = None, n_label: int = 5):
    """Funnel plot of SMRs against expected counts with exact Poisson control limits."""
    from scipy import stats
    fig, ax = _ax(ax, (6.5, 4.8))
    E = dm["expected"].to_numpy(float)
    smr = dm["smr"].to_numpy(float)
    e = np.linspace(max(E.min() * 0.8, 1e-3), E.max() * 1.05, 300)
    styles = ["--", ":"]
    for c, ls in zip(conf, styles):
        a = 1 - c
        lo = stats.poisson.ppf(a / 2, e) / e
        hi = stats.poisson.ppf(1 - a / 2, e) / e
        ax.plot(e, lo, color="#555555", ls=ls, lw=1)
        ax.plot(e, hi, color="#555555", ls=ls, lw=1, label=f"{100 * c:g}% limits")
    out = np.zeros(len(E), bool)
    a = 1 - conf[0]
    out = (smr < stats.poisson.ppf(a / 2, E) / E) | (smr > stats.poisson.ppf(1 - a / 2, E) / E)
    ax.axhline(1, color="#333333", lw=1)
    ax.scatter(E[~out], smr[~out], s=18, color="#9E9E9E", edgecolor="white", lw=0.4)
    ax.scatter(E[out], smr[out], s=24, color=PALETTE["red"], edgecolor="white", lw=0.4,
               label="outside inner limits")
    if label is not None:
        extreme = np.argsort(-np.abs(np.log(np.maximum(smr, 1e-3))) * out)[:n_label]
        for i in extreme:
            if out[i]:
                ax.annotate(str(dm[label].iloc[i]), (E[i], smr[i]), fontsize=7,
                            xytext=(3, 3), textcoords="offset points")
    ax.set_xlabel("Expected count")
    ax.set_ylabel("SMR")
    ax.set_title("Funnel plot of standardised ratios")
    ax.legend(fontsize=8)
    return fig, ax


def disease_maps(dm, figsize=(14, 9.5), label=None):
    """Raw SMR and empirical-Bayes RR on a common log-diverging scale, plus a funnel plot."""
    import matplotlib as mpl
    plt = _plt()
    has_eb = "eb_rr" in dm
    if has_eb:
        fig, ax = plt.subplot_mosaic("AB;CC", figsize=figsize, height_ratios=[1, 1.05])
        map_axes, fax = [ax["A"], ax["B"]], ax["C"]
    else:
        fig, ax = plt.subplot_mosaic("AC", figsize=(figsize[0], figsize[1] / 2))
        map_axes, fax = [ax["A"]], ax["C"]
    vals = np.r_[dm["smr"], dm["eb_rr"]] if has_eb else dm["smr"].to_numpy()
    lv = np.log(np.clip(vals, 0.05, None))
    span = np.nanmax(np.abs(lv))
    norm = mpl.colors.TwoSlopeNorm(0, -span, span)
    for a, col, ttl in zip(map_axes, ["smr", "eb_rr"], ["Raw SMR", "Empirical Bayes RR"]):
        dd = dm.copy()
        dd["_l"] = np.log(np.clip(dd[col], 0.05, None))
        _plot_geo(dd, a, "_l", cmap="RdBu_r", norm=norm)
        _map_axes(a, ttl)
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap="RdBu_r"), ax=map_axes, shrink=0.5,
                      orientation="horizontal", pad=0.02, aspect=40)
    ticks = np.array([0.1, 0.25, 0.5, 1, 2, 4, 8])
    ticks = ticks[np.abs(np.log(ticks)) <= span]
    cb.set_ticks(np.log(ticks)); cb.set_ticklabels([f"{t:g}" for t in ticks]); cb.set_label("Relative risk")
    funnel_plot(dm, ax=fax, label=label)
    return fig, ax


def bym2_map(res, type: str = "rr", ax=None, figsize=(8, 5)):
    """Map a BYM2 result: ``rr``, ``exceedance``, ``effect`` or ``uncertainty``."""
    import matplotlib as mpl
    fig, ax = _ax(ax, figsize)
    a = res.areas.copy()
    pre = "rr" if res.family == "poisson" else "prob"
    if type == "rr":
        a["_v"] = a[f"{pre}_median"]
        if res.family == "poisson":
            lv = np.log(a["_v"])
            span = np.abs(lv).max()
            norm = mpl.colors.TwoSlopeNorm(0, -span, span)
            a["_v"] = lv
            cmap, lab = "RdBu_r", "RR (log scale)"
        else:
            norm, cmap, lab = None, "viridis", "probability"
        ttl = "Smoothed relative risk" if res.family == "poisson" else "Smoothed probability"
    elif type == "exceedance":
        a["_v"] = a["prob_exceed"]
        norm = mpl.colors.TwoSlopeNorm(0.5, 0, 1)
        cmap, lab, ttl = "PuOr_r", f"P({'RR' if res.family == 'poisson' else 'p'} > {res.threshold})", \
            "Exceedance probability"
    elif type == "effect":
        a["_v"] = a["re_mean"]
        span = np.abs(a["_v"]).max()
        norm = mpl.colors.TwoSlopeNorm(0, -span, span)
        cmap, lab, ttl = "RdBu_r", "log-scale effect", "Area random effect"
    elif type == "uncertainty":
        a["_v"] = a[f"{pre}_upper"] - a[f"{pre}_lower"]
        norm, cmap, lab, ttl = None, "magma_r", "95% interval width", "Posterior uncertainty"
    else:
        raise ValueError("type must be 'rr', 'exceedance', 'effect' or 'uncertainty'.")
    _plot_geo(a, ax, "_v", cmap=cmap, norm=norm)
    norm = norm or mpl.colors.Normalize(a["_v"].min(), a["_v"].max())
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax, shrink=0.6, label=lab)
    if type == "rr" and res.family == "poisson":
        t = np.array([0.5, 0.67, 0.8, 1, 1.25, 1.5, 2])
        t = t[np.abs(np.log(t)) <= span]
        cb.set_ticks(np.log(t)); cb.set_ticklabels([f"{v:g}" for v in t])
    if type == "exceedance":
        hi = a["prob_exceed"] > 0.8
        if hi.any():
            a[hi].boundary.plot(ax=ax, color="black", linewidth=1.1)
    _map_axes(ax, ttl, f"{res.model.upper()} {res.family} model")
    return fig, ax


def bym2_panel(res, figsize=(14, 8)):
    """Four-panel BYM2 summary: risk, exceedance, random effect and uncertainty."""
    plt = _plt()
    fig, axes = plt.subplots(2, 2, figsize=figsize)
    for a, t in zip(axes.ravel(), ["rr", "exceedance", "effect", "uncertainty"]):
        bym2_map(res, t, ax=a)
    fig.tight_layout()
    return fig, axes


# -------------------------------------------------------- regression --------

def gwr_coefficient_maps(res, terms=None, mask_insignificant: bool = True, t_crit: float = 1.96,
                         figsize=None):
    """Small-multiple maps of local GWR coefficients; non-significant locations
    (|t| < ``t_crit``) are hatched/greyed so readers do not over-interpret them."""
    import matplotlib as mpl
    plt = _plt()
    terms = terms or [t for t in res.terms if t != "Intercept"]
    if isinstance(terms, str):
        terms = [terms]
    n = len(terms) + 1
    fig, axes = plt.subplots(1, n, figsize=figsize or (4.4 * n, 6.2))
    loc = res.local
    for a, t in zip(axes, terms):
        v = loc[t].to_numpy()
        lo_, hi_ = np.quantile(v, [0.02, 0.98])  # robust limits: outliers do not wash out the map
        v = np.clip(v, lo_, hi_)
        span = np.abs(v).max()
        norm = mpl.colors.TwoSlopeNorm(0, -span, span) if v.min() < 0 < v.max() else \
            mpl.colors.Normalize(v.min(), v.max())
        _plot_geo(loc.assign(**{t: v}), a, t, cmap="RdBu_r", norm=norm, markersize=26)
        if mask_insignificant:
            ns = loc[f"{t}_t"].abs() < t_crit
            if ns.any():
                sub = loc[ns]
                if is_polygonal(sub):
                    sub.plot(ax=a, facecolor="#DDDDDD", edgecolor="#999999", hatch="///", linewidth=0.2)
                else:
                    cc = coords(sub)
                    a.scatter(cc[:, 0], cc[:, 1], s=26, facecolor="white", edgecolor="#777777", lw=0.6)
        fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap="RdBu_r"), ax=a, shrink=0.6,
                     orientation="horizontal", pad=0.02)
        _map_axes(a, f"Local coefficient: {t}",
                  f"open/hatched: |t| < {t_crit}" if mask_insignificant else None)
    _plot_geo(loc, axes[-1], "local_r2", cmap="viridis", markersize=26)
    fig.colorbar(mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(loc.local_r2.min(), loc.local_r2.max()),
                                       cmap="viridis"), ax=axes[-1], shrink=0.6,
                 orientation="horizontal", pad=0.02)
    _map_axes(axes[-1], "Local R²", f"bandwidth = {res.bandwidth:g}")
    return fig, axes


# ------------------------------------------------------- geostatistics ------

def variogram_plot(v, fit=None, ax=None):
    """Empirical variogram (point size = number of pairs) with the fitted model,
    nugget, sill and effective range marked."""
    from .geostat import vgm
    fig, ax = _ax(ax, (6.5, 4.5))
    s = 15 + 120 * v["np"] / v["np"].max()
    ax.scatter(v["dist"], v["gamma"], s=s, color=PALETTE["blue"], alpha=0.8, edgecolor="white",
               label="empirical (size = pairs)")
    ax.axhline(v.sample_var, color="#999999", ls=":", lw=1, label="sample variance")
    if fit is not None:
        hh = np.linspace(1e-6, v.cutoff, 300)
        pr = fit.params
        ax.plot(hh, vgm(fit.model, hh, pr["nugget"], pr["psill"], pr["range"]), color=PALETTE["red"],
                lw=2, label=f"{fit.model} model")
        sill = pr["nugget"] + pr["psill"]
        ax.axhline(sill, color=PALETTE["red"], ls="--", lw=0.8)
        ax.axvline(min(fit.effective_range, v.cutoff), color=PALETTE["red"], ls="--", lw=0.8)
        ax.annotate("nugget", (0, pr["nugget"]), xytext=(5, -12), textcoords="offset points", fontsize=8)
        ax.annotate(f"effective range\n{fit.effective_range:.4g}", (min(fit.effective_range, v.cutoff), 0),
                    xytext=(4, 6), textcoords="offset points", fontsize=8)
    ax.set_xlim(0, v.cutoff * 1.02)
    ax.set_ylim(0, None)
    ax.set_xlabel("Distance")
    ax.set_ylabel("Semivariance")
    ax.set_title(f"Semivariogram: {v.formula}")
    ax.legend(fontsize=8, loc="lower right")
    return fig, ax


def _is_regular_grid(gdf) -> bool:
    if is_polygonal(gdf) or len(gdf) < 16:
        return False
    cc = coords(gdf)
    ux, uy = np.unique(np.round(cc[:, 0], 6)), np.unique(np.round(cc[:, 1], 6))
    if len(ux) < 4 or len(uy) < 4:
        return False
    dx, dy = np.diff(ux), np.diff(uy)
    return np.allclose(dx, dx.min(), rtol=1e-3) or np.allclose(np.mod(dx, dx.min()), 0, atol=1e-6 * dx.min())


def _to_raster(gdf, column, rgba=None):
    cc = coords(gdf)
    ux, uy = np.unique(np.round(cc[:, 0], 6)), np.unique(np.round(cc[:, 1], 6))
    h = min(np.diff(ux).min(), np.diff(uy).min())
    nx = int(round((ux.max() - ux.min()) / h)) + 1
    ny = int(round((uy.max() - uy.min()) / h)) + 1
    ix = np.round((cc[:, 0] - ux.min()) / h).astype(int)
    iy = np.round((cc[:, 1] - uy.min()) / h).astype(int)
    ext = (ux.min() - h / 2, ux.max() + h / 2, uy.min() - h / 2, uy.max() + h / 2)
    if rgba is not None:
        img = np.ones((ny, nx, 4))
        img[..., 3] = 0
        img[iy, ix] = rgba
        return img, ext
    img = np.full((ny, nx), np.nan)
    img[iy, ix] = gdf[column].to_numpy(float)
    return img, ext


def surface_map(grid, column: str = "pred", points=None, contours: int = 8, hillshade: bool = False,
                cmap: str | None = None, title=None, ax=None, figsize=(7, 6), label=None):
    """Raster map of predictions on a regular grid with contours, optional
    hillshade relief and observation points."""
    import matplotlib as mpl
    fig, ax = _ax(ax, figsize)
    cmap = cmap or ("magma_r" if column in ("se", "var", "width") else "viridis")
    if _is_regular_grid(grid):
        img, ext = _to_raster(grid, column)
        im = ax.imshow(img, extent=ext, origin="lower", cmap=cmap, interpolation="nearest")
        if hillshade:
            ls = mpl.colors.LightSource(azdeg=315, altdeg=40)
            filled = np.where(np.isnan(img), np.nanmean(img), img)
            shade = ls.hillshade(filled, vert_exag=2 / max(np.nanstd(img), 1e-9),
                                 dx=1, dy=1)
            ax.imshow(np.where(np.isnan(img), np.nan, shade), extent=ext, origin="lower",
                      cmap="gray", alpha=0.25, interpolation="bilinear")
        if contours:
            X = np.linspace(ext[0], ext[1], img.shape[1])
            Y = np.linspace(ext[2], ext[3], img.shape[0])
            cs = ax.contour(X, Y, img, levels=contours, colors="white", linewidths=0.5, alpha=0.8)
            ax.clabel(cs, fontsize=6, fmt="%.3g")
    else:
        cc = coords(grid)
        im = ax.scatter(cc[:, 0], cc[:, 1], c=grid[column], s=8, cmap=cmap)
    if points is not None:
        pc = coords(points)
        ax.scatter(pc[:, 0], pc[:, 1], s=7, facecolor="white", edgecolor="black", lw=0.4, label="observations")
    fig.colorbar(im, ax=ax, shrink=0.65, label=label or column)
    info = grid.attrs.get("krige_info", {})
    _map_axes(ax, title or (f"{info.get('type', '').title()} kriging: {column}" if info else column),
              info.get("formula"))
    return fig, ax


def kriging_panel(pred, points=None, figsize=(13, 5.2)):
    """Side-by-side prediction and standard-error surfaces."""
    plt = _plt()
    fig, axes = plt.subplots(1, 2, figsize=figsize)
    surface_map(pred, "pred", points=points, ax=axes[0], title="Prediction", hillshade=True)
    surface_map(pred, "se", points=points, ax=axes[1], title="Standard error", contours=5)
    fig.tight_layout()
    return fig, axes


def surface_3d(grid, column: str = "pred", interactive: bool = True, cmap: str = "viridis",
               z_exaggeration: float = 1.0, title=None):
    """3-D surface of a gridded prediction (plotly if available, else matplotlib)."""
    img, ext = _to_raster(grid, column)
    X = np.linspace(ext[0], ext[1], img.shape[1])
    Y = np.linspace(ext[2], ext[3], img.shape[0])
    if interactive:
        try:
            import plotly.graph_objects as go
            fig = go.Figure(go.Surface(x=X, y=Y, z=img * z_exaggeration, colorscale=cmap.capitalize()
                                       if cmap in ("viridis", "magma", "cividis") else cmap,
                                       colorbar=dict(title=column)))
            fig.update_layout(title=title or f"3-D surface: {column}", scene=dict(
                aspectmode="manual", aspectratio=dict(x=1, y=(ext[3] - ext[2]) / (ext[1] - ext[0]), z=0.45),
                xaxis_title="x", yaxis_title="y", zaxis_title=column), margin=dict(l=0, r=0, t=40, b=0))
            return fig
        except ImportError:
            pass
    plt = _plt()
    fig = plt.figure(figsize=(8, 6))
    ax = fig.add_subplot(projection="3d")
    XX, YY = np.meshgrid(X, Y)
    ax.plot_surface(XX, YY, np.ma.masked_invalid(img) * z_exaggeration, cmap=cmap, linewidth=0,
                    antialiased=True)
    ax.set_title(title or f"3-D surface: {column}")
    return fig, ax


def mesh_plot(m, ax=None, figsize=(6.5, 6)):
    """SPDE mesh edges with the data locations."""
    from matplotlib.collections import LineCollection
    fig, ax = _ax(ax, figsize)
    tv, loc = m.tv, m.loc
    seg = np.vstack([tv[:, [0, 1]], tv[:, [1, 2]], tv[:, [2, 0]]])
    seg = np.unique(np.sort(seg, 1), axis=0)
    ax.add_collection(LineCollection(loc[seg], colors="#B0B0B0", linewidths=0.25))
    ax.scatter(m.data_coords[:, 0], m.data_coords[:, 1], s=5, color=PALETTE["red"])
    ax.autoscale()
    _map_axes(ax, "SPDE mesh", f"{m.n} nodes, max edge {m.max_edge:.4g}")
    return fig, ax


# ------------------------------------------------------- point patterns -----

def point_pattern_plot(pp, ax=None):
    fig, ax = _ax(ax, (5.5, 5.5))
    w = pp.window
    ax.add_patch(_plt().Rectangle((w[0], w[2]), w[1] - w[0], w[3] - w[2], fill=False, ec="#666666"))
    ax.scatter(pp.x, pp.y, s=14, color=PALETTE["blue"])
    _map_axes(ax, "Point pattern", f"n = {pp.n}")
    return fig, ax


def kde_map(k, points: bool = True, contours: int = 6, ax=None, cmap="inferno"):
    """Kernel intensity surface with contours and the points."""
    fig, ax = _ax(ax, (6, 5.5))
    n = int(np.sqrt(len(k)))
    Z = k["intensity"].to_numpy().reshape(n, n)
    gx, gy = np.unique(k.x), np.unique(k.y)
    im = ax.pcolormesh(gx, gy, Z, cmap=cmap, shading="gouraud")
    if contours:
        ax.contour(gx, gy, Z, levels=contours, colors="white", linewidths=0.5, alpha=0.7)
    if points and "points" in k.attrs:
        p = k.attrs["points"]
        ax.scatter(p[:, 0], p[:, 1], s=8, c="white", edgecolor="black", lw=0.3)
    fig.colorbar(im, ax=ax, shrink=0.7, label="intensity")
    _map_axes(ax, "Kernel intensity", f"Gaussian kernel, bandwidth = {k.attrs['bandwidth']:.3g}")
    return fig, ax


def ripley_plot(rk, ax=None):
    """Besag's centred L function, L(r) - r, with the CSR envelope."""
    fig, ax = _ax(ax, (6.5, 4.5))
    if "L_lo" in rk:
        ax.fill_between(rk.r, rk.L_lo - rk.r, rk.L_hi - rk.r, color="#DDDDDD",
                        label=f"CSR envelope ({rk.attrs.get('nsim')} sims)")
    ax.axhline(0, color="#555555", ls="--", lw=1, label="CSR")
    ax.plot(rk.r, rk.L - rk.r, color=PALETTE["red"], lw=2, label="observed")
    if "L_hi" in rk:
        above = (rk.L > rk.L_hi).to_numpy()
        if above.any():
            ax.fill_between(rk.r, rk.L_hi - rk.r, rk.L - rk.r, where=above, color=PALETTE["red"], alpha=0.15,
                            label="clustering beyond envelope")
    ax.set_xlabel("Distance r")
    ax.set_ylabel("L(r) − r")
    ax.set_title("Ripley's L function")
    ax.legend(fontsize=8)
    return fig, ax


def ppm_plot(res, ax=None, n: int = 100):
    fig, ax = _ax(ax, (6, 5.5))
    w = res.pattern.window
    gx, gy = np.linspace(w[0], w[1], n), np.linspace(w[2], w[3], n)
    X, Y = np.meshgrid(gx, gy)
    Z = res.intensity(X.ravel(), Y.ravel()).reshape(n, n)
    im = ax.pcolormesh(gx, gy, Z, cmap="viridis", shading="gouraud")
    ax.scatter(res.pattern.x, res.pattern.y, s=9, c="white", edgecolor="black", lw=0.3)
    fig.colorbar(im, ax=ax, shrink=0.7, label="fitted intensity")
    _map_axes(ax, "Fitted Poisson intensity", res.trend)
    return fig, ax


# -------------------------------------------------------------- spatial ML --

def folds_map(f, gdf=None, ax=None, figsize=(6.5, 5.5)):
    """Map of cross-validation folds (pass ``gdf`` to draw polygons)."""
    fig, ax = _ax(ax, figsize)
    labels = np.asarray(f)
    cmap = _plt().get_cmap("tab10" if labels.max() < 10 else "tab20")
    if gdf is not None and is_polygonal(gdf):
        _plot_geo(gdf, ax, None, color=[cmap(int(v) % cmap.N) for v in labels])
    else:
        cc = f.coords if getattr(f, "coords", None) is not None else coords(gdf)
        for k in np.unique(labels):
            s = labels == k
            ax.scatter(cc[s, 0], cc[s, 1], s=18, color=cmap(int(k) % cmap.N), label=f"fold {k + 1}",
                       edgecolor="white", lw=0.3)
        ax.legend(fontsize=8, loc="upper left", bbox_to_anchor=(1, 1))
    bs = getattr(f, "block_size", None)
    _map_axes(ax, "Spatial cross-validation folds",
              f"{getattr(f, 'method', 'user')}" + (f", block size {bs:.4g}" if bs else ""))
    return fig, ax


def cv_plot(m, ax=None):
    """Observed vs cross-validated predictions (hexbin for large n) or, for
    classification, predicted-probability distributions by class plus calibration."""
    plt = _plt()
    cv = m.cv
    if m.task == "classification":
        fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
        for c, lab, col in [(0, m.classes[0], PALETTE["blue"]), (1, m.classes[1], PALETTE["red"])]:
            axes[0].hist(cv.predicted[cv.observed == c], bins=25, alpha=0.6, color=col, label=lab)
        axes[0].set_xlabel(f"P({m.classes[1]})"); axes[0].legend()
        axes[0].set_title(f"{m.algorithm}, {m.validation} CV: AUC = {m.metrics['AUC']:.3f}")
        bins = np.linspace(0, 1, 11)
        idx = np.clip(np.digitize(cv.predicted, bins) - 1, 0, 9)
        g = pd.DataFrame({"b": idx, "p": cv.predicted, "o": cv.observed}).groupby("b").mean()
        axes[1].plot([0, 1], [0, 1], ls="--", color="#777777")
        axes[1].plot(g.p, g.o, marker="o", color=PALETTE["accent"])
        axes[1].set_xlabel("Mean predicted probability"); axes[1].set_ylabel("Observed frequency")
        axes[1].set_title(f"Calibration (Brier = {m.metrics['Brier']:.3f})")
        return fig, axes
    fig, ax = _ax(ax, (5.5, 5.2))
    lim = [np.nanmin(cv[["observed", "predicted"]].values), np.nanmax(cv[["observed", "predicted"]].values)]
    if len(cv) > 1500:
        hb = ax.hexbin(cv.predicted, cv.observed, gridsize=40, cmap="Blues", mincnt=1)
        fig.colorbar(hb, ax=ax, label="count")
    else:
        sc = ax.scatter(cv.predicted, cv.observed, c=cv.fold, cmap="tab10", s=18, alpha=0.85,
                        edgecolor="white", lw=0.3)
    ax.plot(lim, lim, ls="--", color="#555555")
    b = np.polyfit(cv.predicted, cv.observed, 1)
    ax.plot(lim, np.polyval(b, lim), color=PALETTE["red"], lw=1.2, label=f"calibration slope {b[0]:.2f}")
    ax.set_xlabel("Cross-validated prediction"); ax.set_ylabel("Observed")
    ax.set_title(f"{m.algorithm}, {m.validation} CV\nRMSE = {m.metrics['RMSE']:.3f}, R² = {m.metrics['R2']:.3f}")
    ax.legend(fontsize=8)
    return fig, ax


def compare_plot(table, metric: str | None = None, ax=None):
    """Dot plot comparing models from :func:`spatml.compare`."""
    fig, ax = _ax(ax, (6.5, 0.5 * len(table) + 1.8))
    metric = metric or table.columns[3]
    higher_better = metric in ("R2", "r", "CCC", "AUC", "accuracy", "sensitivity", "specificity")
    t = table.sort_values(metric, ascending=higher_better)  # best model at the top
    vals = t.validation.unique()
    cols = dict(zip(vals, ["#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E"]))
    ax.hlines(range(len(t)), t[metric].min() * 0.98, t[metric], color="#DDDDDD")
    for i, (_, r) in enumerate(t.iterrows()):
        ax.scatter(r[metric], i, s=60, color=cols[r.validation], zorder=3,
                   label=r.validation if r.validation not in ax.get_legend_handles_labels()[1] else None)
    ax.set_yticks(range(len(t))); ax.set_yticklabels(t.model)
    ax.set_xlabel(metric); ax.set_title("Model comparison (spatial CV)")
    ax.legend(fontsize=8, title="validation", loc="lower right")
    return fig, ax


def importance_plot(imp, ax=None):
    fig, ax = _ax(ax, (6, 0.45 * len(imp) + 1.6))
    d = imp.iloc[::-1]
    ax.barh(d.variable, d.importance, xerr=d["sd"], color=PALETTE["accent"], alpha=0.85,
            error_kw=dict(ecolor="#555555", lw=1))
    ax.axvline(0, color="#555555", lw=0.8)
    ax.set_xlabel(f"Increase in {imp.attrs.get('metric', 'loss')} when permuted")
    ax.set_title("Permutation importance")
    return fig, ax


def shap_beeswarm(e, max_features: int = 12, ax=None):
    """SHAP summary (beeswarm): each dot one location, colour = feature value."""
    fig, ax = _ax(ax, (7, 0.45 * min(max_features, e.shap.shape[1]) + 1.8))
    order = e.shap.abs().mean().sort_values().index[-max_features:]
    g = np.random.default_rng(0)
    for i, f in enumerate(order):
        phi = e.shap[f].to_numpy()
        val = e.values[f]
        if pd.api.types.is_numeric_dtype(val) and val.std() > 0:
            c = (val.rank().to_numpy() - 1) / (len(val) - 1)
        else:
            c = np.full(len(val), 0.5)
        # density-based jitter
        hist, edges = np.histogram(phi, 40)
        dens = hist[np.clip(np.digitize(phi, edges) - 1, 0, 39)] / hist.max()
        y = i + g.uniform(-0.38, 0.38, len(phi)) * dens
        sc = ax.scatter(phi, y, c=c, cmap="coolwarm", s=10, alpha=0.8, lw=0, vmin=0, vmax=1)
    ax.axvline(0, color="#777777", lw=0.8)
    ax.set_yticks(range(len(order))); ax.set_yticklabels(order)
    ax.set_xlabel(e.measure); ax.set_title(f"{e.measure}s ({e.background} background)")
    cb = fig.colorbar(sc, ax=ax, ticks=[0, 1], shrink=0.6)
    cb.set_ticklabels(["low", "high"]); cb.set_label("feature value")
    return fig, ax


def shap_dependence(e, feature=None, colour_by: str | None = "auto", ax=None):
    """Dependence plot coloured by the most interacting feature (largest |corr| of phi
    with that feature's values)."""
    fig, ax = _ax(ax, (6, 4.5))
    feature = feature or e.shap.abs().mean().idxmax()
    x = e.values[feature]
    phi = e.shap[feature]
    if colour_by == "auto":
        cands = [c for c in e.values.columns if c != feature and pd.api.types.is_numeric_dtype(e.values[c])]
        colour_by = max(cands, key=lambda c: abs(np.corrcoef(phi, e.values[c])[0, 1])
                        if e.values[c].std() > 0 else 0) if cands else None
    if colour_by:
        sc = ax.scatter(x, phi, c=e.values[colour_by], cmap="coolwarm", s=16, alpha=0.85, lw=0)
        fig.colorbar(sc, ax=ax, shrink=0.7, label=colour_by)
    else:
        ax.scatter(x, phi, s=16, color=PALETTE["blue"], alpha=0.85)
    ax.axhline(0, color="#777777", lw=0.8)
    ax.set_xlabel(feature); ax.set_ylabel(f"{e.measure} for {feature}")
    ax.set_title(f"Dependence: {feature}")
    return fig, ax


def shap_waterfall(e, i: int = 0, max_features: int = 10, ax=None):
    """Waterfall of one location's Shapley decomposition, from the baseline to the prediction."""
    fig, ax = _ax(ax, (7.5, 0.5 * min(max_features + 1, e.shap.shape[1] + 1) + 1.6))
    phi = e.shap.iloc[i]
    order = list(phi.abs().sort_values(ascending=False).index)
    top, rest = order[:max_features], order[max_features:]
    vals = [phi[f] for f in top] + ([phi[rest].sum()] if rest else [])

    def lab(f):
        v = e.values[f].iloc[i]
        return f"{f} = {v:.4g}" if isinstance(v, (int, float, np.number)) else f"{f} = {v}"

    labs = [lab(f) for f in top] + ([f"{len(rest)} other features"] if rest else [])
    base_ = float(np.asarray(e.baseline).ravel()[i] if np.ndim(e.baseline) else e.baseline)
    gap = float(e.prediction[i]) - base_ - sum(vals)
    if abs(gap) > 1e-9 * max(1.0, abs(base_)):  # Monte-Carlo Shapley values are not exactly efficient
        vals.append(gap)
        labs.append("Monte-Carlo remainder")
    base = float(np.asarray(e.baseline).ravel()[i] if np.ndim(e.baseline) else e.baseline)
    starts, cur = [], base
    for v in vals:
        starts.append(cur)
        cur += v
    yy = np.arange(len(vals))[::-1]
    for y, st, v in zip(yy, starts, vals):
        ax.barh(y, v, left=st, height=0.62, color=PALETTE["red"] if v > 0 else PALETTE["blue"])
        ax.annotate(f"{v:+.3g}", (st + v, y), xytext=(4 if v >= 0 else -4, 0), textcoords="offset points",
                    va="center", ha="left" if v >= 0 else "right", fontsize=8)
    for y, st in zip(yy[1:], starts[1:]):
        ax.plot([st, st], [y + 0.31, y + 0.69], color="#999999", lw=0.7)
    lo = min(starts + [cur]); hi = max(starts + [cur])
    pad = 0.18 * (hi - lo + 1e-9)
    ax.set_xlim(lo - pad, hi + pad)
    ax.axvline(base, color="#777777", ls="--", lw=0.8)
    ax.axvline(cur, color="#333333", lw=0.9)
    ax.set_yticks(yy); ax.set_yticklabels(labs, fontsize=8)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("model output")
    ax.set_title(f"Explanation for observation {i}\nbaseline {base:.3g} (dashed) → prediction "
                 f"{e.prediction[i]:.3g} (solid)")
    return fig, ax


def shap_maps(e, features=None, k: int | None = None, figsize=None):
    """Small-multiple maps of Shapley contributions (shared diverging scale)."""
    import geopandas as gpd
    import matplotlib as mpl
    plt = _plt()
    if e.geometry is None:
        raise ValueError("no locations stored; explain a GeoDataFrame to map contributions.")
    features = features or list(e.shap.abs().mean().sort_values(ascending=False).index[: (k or 4)])
    if isinstance(features, str):
        features = [features]
    n = len(features)
    ncol = min(n, 3)
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=figsize or (4.4 * ncol, 5.6 * nrow), squeeze=False)
    span = np.abs(e.shap[features].to_numpy()).max()
    norm = mpl.colors.TwoSlopeNorm(0, -span, span)
    g = gpd.GeoDataFrame(e.shap[features].copy(), geometry=e.geometry)
    for a, f in zip(axes.ravel(), features):
        _plot_geo(g, a, f, cmap="RdBu_r", norm=norm, markersize=24)
        _map_axes(a, f)
    for a in axes.ravel()[n:]:
        a.set_visible(False)
    fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap="RdBu_r"), ax=axes.ravel().tolist(),
                 shrink=0.6, label=e.measure)
    fig.suptitle(f"Spatial {e.measure.lower()}s ({e.background} background)", x=0.02, y=1.0,
                 ha="left", fontweight="bold")
    return fig, axes


def local_importance_map(li, feature=None, ax=None, figsize=(8, 5.5)):
    """Dominant feature per location (categorical) or one feature's local share."""
    import matplotlib as mpl
    fig, ax = _ax(ax, figsize)
    if feature is None:
        names = li.attrs["features"]
        cmap = _plt().get_cmap("Set2")
        cols = {nm: cmap(i % 8) for i, nm in enumerate(names)}
        _plot_geo(li, ax, "dominant", color=[cols[v] for v in li["dominant"].astype(str)], markersize=14)
        ax.legend(handles=[mpl.patches.Patch(color=cols[nm], label=f"{nm} ({(li['dominant'] == nm).sum()})")
                           for nm in names if (li["dominant"] == nm).any()], fontsize=8, loc="upper left",
                  bbox_to_anchor=(1, 1))
        _map_axes(ax, "Locally dominant feature", f"geographically weighted mean |{li.attrs['measure']}|, "
                                                  f"k = {li.attrs['k']}")
    else:
        col = f"share_{feature}"
        _plot_geo(li, ax, col, cmap="YlGnBu", markersize=14, vmin=0, vmax=1)
        fig.colorbar(mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(0, 1), cmap="YlGnBu"), ax=ax,
                     shrink=0.6, label="share of local importance")
        _map_axes(ax, f"Local importance share: {feature}")
    return fig, ax


# ---------------------------------------------------------- responsible AI --

def conformal_map(cf, ax=None, figsize=(7, 5.5)):
    """Map of conformal interval widths; uncovered locations are ringed in black."""
    import matplotlib as mpl
    fig, ax = _ax(ax, figsize)
    w = cf["width"].replace(np.inf, np.nan)
    norm = mpl.colors.Normalize(w.min(), w.max())
    _plot_geo(cf, ax, "width", cmap="magma_r", norm=norm, markersize=18)
    if "covered" in cf:
        miss = cf[~cf.covered]
        if len(miss):
            cc = coords(miss)
            ax.scatter(cc[:, 0], cc[:, 1], s=40, facecolor="none", edgecolor="black", lw=0.9,
                       label=f"not covered ({len(miss)})")
            ax.legend(fontsize=8, loc="lower left")
    fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap="magma_r"), ax=ax, shrink=0.6, label="interval width")
    sub = f"{cf.attrs.get('method', '')} conformal, level {cf.attrs.get('level', 0.9):.2f}"
    if "coverage" in cf.attrs:
        sub += f"; coverage {cf.attrs['coverage']:.3f}"
    _map_axes(ax, "Prediction interval width", sub)
    return fig, ax


def aoa_map(res, type: str = "aoa", ax=None, figsize=(7, 5.5)):
    """Area of applicability: DI surface with the outside-AOA region hatched."""
    import matplotlib as mpl
    fig, ax = _ax(ax, figsize)
    r = res.result
    if type == "di":
        if _is_regular_grid(r):
            img, ext = _to_raster(r, "DI")
            im = ax.imshow(img, extent=ext, origin="lower", cmap="viridis")
            out, _ = _to_raster(r.assign(_o=(~r.AOA).astype(float)), "_o")
            ax.contourf(np.linspace(ext[0], ext[1], img.shape[1]), np.linspace(ext[2], ext[3], img.shape[0]),
                        np.nan_to_num(out), levels=[0.5, 1.5], colors="none", hatches=["////"])
            fig.colorbar(im, ax=ax, shrink=0.6, label="dissimilarity index")
        else:
            _plot_geo(r, ax, "DI", cmap="viridis")
    else:
        colours = np.where(r.AOA, "#4DAF4A", "#E41A1C")
        if _is_regular_grid(r):
            rgba = np.array([mpl.colors.to_rgba(c) for c in colours])
            img, ext = _to_raster(r, None, rgba=rgba)
            ax.imshow(img, extent=ext, origin="lower", interpolation="nearest")
        else:
            _plot_geo(r, ax, "AOA", color=list(colours))
        ax.legend(handles=[mpl.patches.Patch(color="#4DAF4A", label="inside AOA"),
                           mpl.patches.Patch(color="#E41A1C", label="outside AOA")], fontsize=8, loc="lower left")
    _map_axes(ax, "Area of applicability",
              f"{100 * res.share_inside:.1f}% inside; DI threshold {res.threshold:.3f}")
    return fig, ax


def fairness_plot(fa, metric=None, ax=None):
    """Dot plot of a metric by group, with the overall value and group sizes."""
    fig, ax = _ax(ax, (6.5, 0.45 * len(fa.table) + 1.8))
    metric = metric or fa.loss
    t = fa.table.sort_values(metric)
    ref = 0 if metric == "bias" else fa.overall.get(metric, t[metric].mean())
    ok = t.n >= fa.min_n
    ax.hlines(range(len(t)), ref, t[metric], color="#CCCCCC")
    ax.scatter(t[metric][ok], np.arange(len(t))[ok.to_numpy()], s=20 + t.n[ok] * 2, color=PALETTE["accent"],
               zorder=3, label="group (size = n)")
    if (~ok).any():
        ax.scatter(t[metric][~ok], np.arange(len(t))[(~ok).to_numpy()], s=25, facecolor="white",
                   edgecolor="#888888", zorder=3, label=f"n < {fa.min_n}")
    ax.axvline(ref, color="#555555", ls="--", lw=1)
    ax.set_yticks(range(len(t))); ax.set_yticklabels([f"{g} (n={n})" for g, n in zip(t.group, t.n)], fontsize=8)
    ax.set_xlabel(metric)
    ax.set_title(f"Performance by group: {metric}\nratio worst/best = {fa.disparity['loss_ratio']:.2f}")
    ax.margins(y=0.15)
    ax.legend(fontsize=8, loc="lower right", markerscale=0.5)
    return fig, ax


def residual_map(dg, ax=None, figsize=(7, 5.5)):
    import geopandas as gpd
    import matplotlib as mpl
    fig, ax = _ax(ax, figsize)
    if dg.geometry is None:
        raise ValueError("residual maps require GeoDataFrame model data.")
    g = gpd.GeoDataFrame({"residual": dg.residuals}, geometry=dg.geometry.reset_index(drop=True).values)
    span = np.nanmax(np.abs(dg.residuals))
    norm = mpl.colors.TwoSlopeNorm(0, -span, span)
    _plot_geo(g, ax, "residual", cmap="RdBu_r", norm=norm, markersize=18)
    fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap="RdBu_r"), ax=ax, shrink=0.6,
                 label="CV residual (observed − predicted)")
    sub = f"Moran's I = {dg.moran.I:.3f}, p = {dg.moran.p_value:.3g}" if dg.moran else None
    _map_axes(ax, "Cross-validation residuals", sub)
    return fig, ax


def ffs_plot(res, ax=None):
    fig, ax = _ax(ax, (6.5, 4.2))
    h = res.history
    ax.scatter(h.step[~h.selected], h.loss[~h.selected], s=14, color="#BBBBBB", label="candidate")
    sel = h[h.selected]
    ax.plot(sel.step, sel.loss, marker="o", color=PALETTE["red"], label="selected path")
    ax.set_xlabel("Step (number of predictors - 1)"); ax.set_ylabel(f"Spatial CV {res.metric}")
    ax.set_title("Forward feature selection\n" + ", ".join(res.selected))
    ax.legend(fontsize=8)
    return fig, ax


def audit_dashboard(au, figsize=(15, 9)):
    """One-page responsible-AI audit: scorecard, residual map, calibration,
    conformal widths and fairness (panels shown when available)."""
    plt = _plt()
    fig = plt.figure(figsize=figsize)
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.15])
    ax0 = fig.add_subplot(gs[0, :2])
    ax0.axis("off")
    sc = au.scorecard
    colours = {"PASS": "#D9F0D3", "FLAG": "#FDDBC7", "INFO": "#EEEEEE"}
    tab = ax0.table(cellText=sc[["check", "value", "criterion", "status"]].values,
                    colLabels=["Check", "Value", "Criterion", "Status"], loc="center", cellLoc="left",
                    colWidths=[0.36, 0.22, 0.3, 0.1])
    tab.auto_set_font_size(False)
    tab.set_fontsize(8.5)
    tab.scale(1, 1.35)
    for i, s in enumerate(sc.status, start=1):
        for j in range(4):
            tab[i, j].set_facecolor(colours[s])
    for j in range(4):
        tab[0, j].set_text_props(fontweight="bold")
    ax0.set_title(f"Responsible-AI audit: {au.n_flags} flag(s)", loc="left")
    ax1 = fig.add_subplot(gs[0, 2])
    res = au.diagnostics.residuals
    ax1.hist(res, bins=25, color="#BDBDBD", edgecolor="white")
    ax1.axvline(0, color="#333333", lw=1)
    ax1.set_xlabel("CV residual")
    ax1.set_title(f"Residuals; calibration slope {au.diagnostics.calibration['slope']:.2f}")
    if au.diagnostics.geometry is not None:
        residual_map(au.diagnostics, ax=fig.add_subplot(gs[1, 0]))
    if au.conformal is not None:
        conformal_map(au.conformal, ax=fig.add_subplot(gs[1, 1]))
    if au.fairness is not None:
        fairness_plot(au.fairness, ax=fig.add_subplot(gs[1, 2]))
    elif au.aoa is not None:
        aoa_map(au.aoa, ax=fig.add_subplot(gs[1, 2]))
    fig.tight_layout()
    return fig


def model_dashboard(m, explanation=None, figsize=(15, 9)):
    """Overview of a SpatialML model: CV fit, folds, importance/SHAP and residual map."""
    from .responsible import diagnostics
    from .xai import importance
    plt = _plt()
    fig = plt.figure(figsize=figsize)
    gs = fig.add_gridspec(2, 3)
    if m.task == "regression":
        cv_plot(m, ax=fig.add_subplot(gs[0, 0]))
    else:
        a = fig.add_subplot(gs[0, 0])
        for c, col in [(0, PALETTE["blue"]), (1, PALETTE["red"])]:
            a.hist(m.cv.predicted[m.cv.observed == c], bins=25, alpha=0.6, color=col, label=m.classes[c])
        a.legend(); a.set_title(f"AUC = {m.metrics['AUC']:.3f}")
    if m.folds is not None and is_geo(m.data):
        f = m.folds
        if not hasattr(f, "coords") or f.coords is None:
            from .ml import Folds
            f = Folds(np.asarray(f), m.validation, m.k, None, coords(m.data))
        folds_map(f, gdf=m.data, ax=fig.add_subplot(gs[0, 1]))
    if explanation is None:
        importance_plot(importance(m, nsim=5, seed=1), ax=fig.add_subplot(gs[0, 2]))
    else:
        shap_beeswarm(explanation, ax=fig.add_subplot(gs[0, 2]))
    if is_geo(m.data):
        residual_map(diagnostics(m, nsim=0), ax=fig.add_subplot(gs[1, :2]))
    txt = fig.add_subplot(gs[1, 2])
    txt.axis("off")
    lines = [f"Algorithm: {m.algorithm}", f"Task: {m.task}", f"n = {m.n}",
             f"Validation: {m.validation} ({m.k} folds)", ""] + \
            [f"{k:>12s}: {v:.4f}" for k, v in m.metrics.items()]
    txt.text(0, 1, "\n".join(lines), va="top", family="monospace", fontsize=10)
    txt.set_title("Summary", loc="left")
    fig.tight_layout()
    return fig


# ----------------------------------------------------------- interactive ----

def interactive_map(gdf, column: str, hover=None, cmap: str = "Viridis", title=None,
                    basemap: bool = False, midpoint: float | None = None):
    """Interactive plotly map of polygons or points (zoom, pan, hover).

    With ``basemap=False`` (default) no tiles are fetched, so it works offline and in
    reports; ``basemap=True`` adds an OpenStreetMap background.
    """
    import plotly.express as px
    g = gdf.to_crs(4326) if gdf.crs is not None else gdf
    g = g.reset_index(drop=True)
    hover = hover or [c for c in g.columns if c not in (g.geometry.name,)][:6]
    kw = dict(color=column, hover_data=hover, color_continuous_scale=cmap, title=title or column)
    if midpoint is not None:
        kw["color_continuous_midpoint"] = midpoint
    if is_polygonal(g):
        gj = g.__geo_interface__
        if basemap:
            ctr = g.union_all().centroid
            fig = px.choropleth_map(g, geojson=gj, locations=g.index, zoom=5,
                                    center={"lat": ctr.y, "lon": ctr.x}, map_style="open-street-map",
                                    opacity=0.75, **kw)
        else:
            fig = px.choropleth(g, geojson=gj, locations=g.index, **kw)
            fig.update_geos(fitbounds="locations", visible=False)
    else:
        lon, lat = g.geometry.x, g.geometry.y
        if basemap:
            fig = px.scatter_map(g, lat=lat, lon=lon, zoom=11, map_style="open-street-map", **kw)
        else:
            fig = px.scatter(g, x=lon, y=lat, **kw)
            fig.update_yaxes(scaleanchor="x", scaleratio=1 / np.cos(np.deg2rad(lat.mean())))
    fig.update_layout(margin=dict(l=0, r=0, t=40, b=0))
    return fig


def interactive_lisa(lisa, title=None):
    """Interactive LISA cluster map with values and p-values on hover."""
    import plotly.express as px
    g = lisa.to_crs(4326).reset_index(drop=True)
    g["cluster"] = g["cluster"].astype(str)
    fig = px.choropleth(g, geojson=g.__geo_interface__, locations=g.index, color="cluster",
                        color_discrete_map=LISA_COLOURS, hover_data=["Ii", "p_used"],
                        category_orders={"cluster": list(LISA_COLOURS)}, title=title or "LISA clusters")
    fig.update_geos(fitbounds="locations", visible=False)
    fig.update_layout(margin=dict(l=0, r=0, t=40, b=0))
    return fig
