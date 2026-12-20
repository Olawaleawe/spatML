"""Tests for spatml. Reference values come from the R package spatML 0.2.1."""

import matplotlib

matplotlib.use("Agg")

import numpy as np
import pandas as pd
import pytest

import spatml as sm
from spatml import viz


@pytest.fixture(scope="module")
def nc():
    d = sm.load_nc_sids()
    d["rate"] = 1000 * d.SID74 / d.BIR74
    return d


@pytest.fixture(scope="module")
def w(nc):
    return sm.weights(nc)


@pytest.fixture(scope="module")
def ms():
    d = sm.load_meuse_soil()
    d["lzinc"] = np.log(d.zinc)
    return d


@pytest.fixture(scope="module")
def model(ms):
    return sm.spatial_ml("lzinc ~ dist + ffreq + soil + x + y", ms, "rf", seed=1, n_estimators=100)


# ---------------------------------------------------------------- data -------

def test_datasets():
    assert sm.load_nc_sids().shape[0] == 100
    assert sm.load_meuse_soil().crs.to_epsg() == 28992
    assert len(sm.load_meuse_grid()) == 3103
    assert len(sm.load_redwood_saplings()) == 62
    assert len(sm.list_datasets()) == 4


# ------------------------------------------------------ autocorrelation ------

def test_weights_queen(w):
    assert w.n == 100 and w.sparse.nnz == 490
    np.testing.assert_allclose(np.asarray(w.sparse.sum(1)).ravel(), 1)


def test_knn_and_distance(ms):
    nb = sm.neighbors(ms, "knn", k=5)
    assert all(len(v) == 5 for v in nb.neighbours)
    nb2 = sm.neighbors(ms, "distance", d=300)
    assert nb2.n == 155


def test_moran_matches_r(nc, w):
    m = sm.moran(nc, w, "rate", nsim=99, seed=1)
    assert m.I == pytest.approx(0.2309104, abs=1e-6)  # R spatML / spdep value
    assert 0 < m.p_sim < 0.05


def test_local_moran_and_getis(nc, w):
    lm = sm.local_moran(nc, w, "rate", nsim=99, seed=1)
    assert lm["Ii"].sum() / 100 == pytest.approx(sm.moran(nc, w, "rate", nsim=0).I, rel=1e-8)
    assert set(lm.cluster.astype(str)) <= set(sm.autocorrelation.LISA_LEVELS)
    g = sm.getis_ord(nc, w, "rate")
    assert np.isfinite(g.Gi_z).all()


# ------------------------------------------------------- disease / BYM2 ------

def test_disease_and_smooth(nc):
    d = sm.disease(nc, "SID74", population="BIR74")
    assert (d.smr_lower <= d.smr).all() and (d.smr <= d.smr_upper).all()
    assert d.eb_rr.var() < d.smr.var()  # shrinkage


def test_bym2_matches_r(nc):
    b = sm.bym2("SID74 ~ nwprop74", nc, population="BIR74", seed=1, nsamp=200)
    np.testing.assert_allclose(b.fixed["mean"], [-0.66102, 1.98245], atol=2e-4)
    assert b.hyper["mode"].iloc[0] == pytest.approx(0.26863, abs=2e-4)
    assert b.mlik == pytest.approx(-227.909, abs=1e-2)
    assert b.areas.prob_exceed.between(0, 1).all()


def test_besag_and_iid(nc):
    for model in ("besag", "iid"):
        b = sm.bym2("SID74 ~ 1", nc, population="BIR74", model=model, nsamp=100)
        assert np.isfinite(b.mlik)


# ------------------------------------------------------- regression ----------

def test_sar_matches_r(nc, w):
    s = sm.sar("rate ~ nwprop74", nc, w, "lag")
    assert s.spatial["estimate"] == pytest.approx(0.0527654, abs=1e-4)  # R spatML value
    assert s.impacts is not None
    e = sm.sar("rate ~ nwprop74", nc, w, "error")
    assert e.logLik == pytest.approx(-165.6527, abs=1e-3)


def test_gwr(ms):
    g = sm.gwr("lzinc ~ dist", ms)
    assert g.bandwidth == 11
    assert g.R2 > 0.5


# ---------------------------------------------------- geostatistics ----------

def test_variogram_krige(ms):
    v = sm.variogram(ms, "lzinc ~ 1")
    f = sm.fit_variogram(v, "spherical")
    assert f.params["range"] == pytest.approx(900.15, rel=1e-3)
    grid = sm.load_meuse_grid().iloc[:100]
    k = sm.krige(ms, "lzinc ~ 1", grid, f)
    assert k.se.gt(0).all()
    cv = sm.krige_cv(ms, "lzinc ~ 1", f)
    assert cv.attrs["metrics"]["RMSE"] == pytest.approx(0.39241, abs=1e-4)
    uk = sm.krige(ms, "lzinc ~ np.sqrt(dist)", grid, f)
    assert uk.attrs["krige_info"]["type"] == "universal"


def test_spde_matches_r(ms):
    m = sm.mesh(ms, max_edge=250)
    assert m.n == 437
    s = sm.spde("lzinc ~ np.sqrt(dist)", ms, m, newdata=sm.load_meuse_grid().iloc[:50])
    np.testing.assert_allclose(s.fixed.estimate, [7.00438, -2.60416], atol=1e-3)
    assert s.logLik == pytest.approx(-76.3185, abs=1e-2)
    assert len(s.prediction) == 50


# ---------------------------------------------------- point patterns ---------

def test_point_patterns():
    rw = sm.load_redwood_saplings()
    ce = sm.clark_evans(rw)
    assert ce["R"] < 1 and ce["p_value"] < 0.05
    rk = sm.ripley(rw, nsim=19, seed=1)
    assert {"L_lo", "L_hi"} <= set(rk.columns)
    p = sm.ppm(rw)
    assert p.coefficients.shape[0] == 3
    k = sm.kde(rw, n=32)
    assert len(k) == 32 * 32
    sim = sm.simulate(100, seed=1)
    assert len(sim) == 100


# ----------------------------------------------------------- spatial ML ------

@pytest.mark.parametrize("alg", ["rf", "gbm", "glmnet", "svm", "gam", "tree", "knn", "lm"])
def test_learners(ms, alg):
    m = sm.spatial_ml("lzinc ~ dist + elev", ms, alg, validation="cluster", seed=1)
    assert m.metrics["R2"] > 0.2


@pytest.mark.parametrize("val", ["block", "cluster", "random", "environmental", "buffer_loo", "none"])
def test_validation_designs(ms, val):
    m = sm.spatial_ml("lzinc ~ dist + elev", ms, "lm", validation=val, buffer=200 if val == "buffer_loo" else 0,
                      seed=1)
    assert np.isfinite(m.metrics["RMSE"])


def test_classification(ms):
    d = ms.assign(high=np.where(ms.zinc > 500, "yes", "no"))
    m = sm.spatial_ml("high ~ dist + elev", d, "glm", seed=1)
    assert m.task == "classification" and m.metrics["AUC"] > 0.8
    assert set(m.predict(type="class")) <= {"yes", "no"}


def test_custom_estimator(ms):
    from sklearn.linear_model import HuberRegressor
    m = sm.spatial_ml("lzinc ~ dist + elev", ms, HuberRegressor(), seed=1)
    assert m.algorithm == "HuberRegressor"


def test_compare_and_features(ms, model):
    lm = sm.spatial_ml("lzinc ~ dist + ffreq + soil + x + y", ms, "lm", folds_=model.folds)
    t = sm.compare({"rf": model, "lm": lm})
    assert list(t.model) == ["rf", "lm"]
    f = sm.features(ms, rotations=[45], lag_vars=["elev"], density_radius=250)
    assert {"coord_x", "coord_rot45", "lag_elev", "local_density"} <= set(f.columns)


# ---------------------------------------------------------- XAI / RAI --------

def test_explanations(model):
    imp = sm.importance(model, nsim=3, seed=1)
    assert imp.variable.iloc[0] == "dist"
    e = sm.explain(model, nsim=20, seed=1)
    gap = np.abs(e.shap.sum(1) + e.baseline - e.prediction).mean()
    assert gap < 0.15
    el = sm.explain(model, nsim=10, background="local", k_local=20, seed=1)
    assert np.ndim(el.baseline) == 1
    li = sm.local_importance(e, k=20)
    assert np.allclose(li.filter(like="share_").sum(1), 1)
    lm = sm.lime(model, n_samples=100, seed=1)
    assert lm.fidelity is not None


def test_responsible(model, ms):
    grid = sm.load_meuse_grid()
    cf = sm.conformal(model, level=0.9)
    assert 0.8 < cf.attrs["coverage"] <= 1
    a = sm.aoa(model, grid)
    assert 0.5 < a.share_inside <= 1
    fa = sm.fairness(model, "soil")
    assert len(fa.table) == 3
    au = sm.audit(model, group="soil", newdata=grid, seed=1, nsim=19)
    assert {"PASS", "FLAG"} >= set(au.scorecard.status) - {"INFO"}
    fs = sm.ffs("lzinc ~ dist + elev + x + y", ms, "lm", seed=1)
    assert "dist" in fs.selected


# ---------------------------------------------------------- visualisation ----

def test_classify_schemes():
    v = np.random.default_rng(1).lognormal(size=500)
    for scheme in ["quantiles", "equal", "natural", "std", "headtail"]:
        b = viz.classify(v, scheme, 5)
        assert b[-1] == pytest.approx(v.max())
        assert np.all(np.diff(b) > 0)
    nb = viz.classify(np.r_[np.zeros(10), np.ones(10) * 5, np.ones(10) * 10], "natural", 3)
    np.testing.assert_allclose(nb, [0, 5, 10])


def test_plots_render(nc, w, ms, model):
    import matplotlib.pyplot as plt
    lisa = sm.local_moran(nc, w, "rate", nsim=49, seed=1)
    figs = [viz.choropleth(nc, "rate", "natural"), viz.bivariate_choropleth(nc, "rate", "nwprop74"),
            viz.lisa_dashboard(lisa, nc, w, "rate"), viz.hotspot_map(sm.getis_ord(nc, w, "rate")),
            viz.disease_maps(sm.disease(nc, "SID74", population="BIR74")),
            viz.cv_plot(model), viz.folds_map(model.folds)]
    e = sm.explain(model, nsim=5, seed=1)
    figs += [viz.shap_beeswarm(e), viz.shap_maps(e, k=2), viz.shap_waterfall(e, 3),
             viz.local_importance_map(sm.local_importance(e))]
    v = sm.variogram(ms, "lzinc ~ 1")
    f = sm.fit_variogram(v)
    k = sm.krige(ms, "lzinc ~ 1", sm.load_meuse_grid(), f)
    figs += [viz.variogram_plot(v, f), viz.kriging_panel(k, ms), viz.value_by_alpha(k, "pred", "se")]
    assert len(figs) == 14
    plt.close("all")


def test_interactive(nc):
    pytest.importorskip("plotly")
    fig = viz.interactive_map(nc, "SID74")
    assert fig.data
