"""Render the spatml visual gallery (docs/gallery/*.png).

Run from the repository root:  python examples/gallery.py
"""
import os
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import spatml as sm
from spatml import viz

warnings.filterwarnings("ignore")
OUT = os.path.join(os.path.dirname(__file__), "..", "docs", "gallery")
os.makedirs(OUT, exist_ok=True)
viz.set_theme()


def save(fig, name):
    fig = fig[0] if isinstance(fig, tuple) else fig
    fig.savefig(os.path.join(OUT, f"{name}.png"), dpi=130)
    plt.close(fig)
    print("saved", name)


# ---- areal data -------------------------------------------------------------
nc = sm.load_nc_sids()
nc["rate"] = 1000 * nc.SID74 / nc.BIR74
w = sm.weights(nc)
save(viz.choropleth(nc, "rate", scheme="natural", k=5, title="SIDS rate per 1,000 births (1974)",
                    north=True), "01_choropleth_natural_breaks")
save(viz.bivariate_choropleth(nc, "rate", "nwprop74", title="SIDS rate and non-white births"),
     "02_bivariate_choropleth")
lisa = sm.local_moran(nc, w, var="rate", nsim=999, seed=1)
save(viz.lisa_dashboard(lisa, nc, w, "rate"), "03_lisa_dashboard")
save(viz.hotspot_map(sm.getis_ord(nc, w, var="rate")), "04_hotspots")
dm = sm.disease(nc, "SID74", population="BIR74")
save(viz.disease_maps(dm, label="name"), "05_disease_maps_funnel")
fit = sm.bym2("SID74 ~ nwprop74", nc, population="BIR74", seed=1)
save(viz.bym2_panel(fit), "06_bym2_panel")
fit.areas["rr_width"] = fit.areas.rr_upper - fit.areas.rr_lower
save(viz.value_by_alpha(fit.areas, "rr_median", "rr_width", cmap="RdBu_r", center=1, log=True,
                        title="BYM2 relative risk (faded = uncertain)"), "07_value_by_alpha")

# ---- geostatistics ----------------------------------------------------------
ms = sm.load_meuse_soil()
ms["lzinc"] = np.log(ms.zinc)
grid = sm.load_meuse_grid()
v = sm.variogram(ms, "lzinc ~ 1")
vf = sm.fit_variogram(v, "auto")
save(viz.variogram_plot(v, vf), "08_variogram")
kr = sm.krige(ms, "lzinc ~ 1", grid, vf)
save(viz.kriging_panel(kr, points=ms), "09_kriging_panel")
save(viz.value_by_alpha(kr, "pred", "se", title="Kriged log(zinc), opacity = certainty", points=ms),
     "10_kriging_value_by_alpha")
gw = sm.gwr("lzinc ~ dist + elev", ms)
save(viz.gwr_coefficient_maps(gw), "11_gwr_significance_masked")
mesh = sm.mesh(ms, max_edge=150)
save(viz.mesh_plot(mesh), "12_spde_mesh")
sp = sm.spde("lzinc ~ np.sqrt(dist)", ms, mesh, newdata=grid)
save(viz.surface_map(sp.prediction, "pred", points=ms, hillshade=True, title="SPDE prediction"),
     "13_spde_surface")

# ---- point patterns ---------------------------------------------------------
rw = sm.load_redwood_saplings()
save(viz.kde_map(sm.kde(rw)), "14_kde")
save(viz.ripley_plot(sm.ripley(rw, nsim=199, seed=1)), "15_ripley_envelope")

# ---- spatial ML, XAI and responsible AI -------------------------------------
m = sm.spatial_ml("lzinc ~ dist + ffreq + soil + x + y", ms, "rf", validation="block", seed=1,
                  n_estimators=300)
save(viz.folds_map(m.folds), "16_cv_folds")
save(viz.cv_plot(m), "17_cv_fit")
e = sm.explain(m, nsim=40, seed=1)
save(viz.shap_beeswarm(e), "18_shap_beeswarm")
save(viz.shap_maps(e, k=3), "19_shap_maps")
save(viz.shap_dependence(e, "dist"), "20_shap_dependence")
save(viz.shap_waterfall(e, i=10), "21_shap_waterfall")
save(viz.local_importance_map(sm.local_importance(e, k=25)), "22_local_dominant_feature")
cf = sm.conformal(m, level=0.9)
save(viz.conformal_map(cf), "23_conformal_width")
save(viz.aoa_map(sm.aoa(m, grid), type="di"), "24_area_of_applicability")
save(viz.fairness_plot(sm.fairness(m, "soil")), "25_fairness")
save(viz.audit_dashboard(sm.audit(m, group="soil", newdata=grid, seed=1)), "26_audit_dashboard")
save(viz.model_dashboard(m, explanation=e), "27_model_dashboard")
models = {alg: sm.spatial_ml("lzinc ~ dist + ffreq + soil + x + y", ms, alg, folds_=m.folds, seed=1)
          for alg in ["rf", "gbm", "svm", "gam", "knn", "lm"]}
save(viz.compare_plot(sm.compare(models), "RMSE"), "28_model_comparison")

# ---- interactive (HTML) -----------------------------------------------------
try:
    viz.interactive_map(fit.areas, "rr_median", hover=["name", "rr_median", "prob_exceed"],
                        cmap="RdBu_r", midpoint=1, title="BYM2 relative risk").write_html(
        os.path.join(OUT, "interactive_bym2.html"), include_plotlyjs="cdn")
    viz.surface_3d(kr, "pred").write_html(os.path.join(OUT, "interactive_surface3d.html"),
                                          include_plotlyjs="cdn")
    print("saved interactive html")
except ImportError:
    print("plotly not installed: skipped interactive maps")
