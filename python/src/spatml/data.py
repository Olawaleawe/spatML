"""Demonstration datasets shipped with spatml (identical to the R package)."""

from __future__ import annotations

from importlib import resources

import geopandas as gpd
import pandas as pd

_DIR = resources.files("spatml") / "datasets"

_CATEG = ["ffreq", "soil", "lime", "landuse"]


def _csv(name: str) -> pd.DataFrame:
    with resources.as_file(_DIR / name) as p:
        return pd.read_csv(p)


def load_nc_sids() -> gpd.GeoDataFrame:
    """Sudden infant death syndrome counts for the 100 counties of North Carolina.

    Columns: ``name``, ``fips``, births (``BIR74``, ``BIR79``), SIDS deaths
    (``SID74``, ``SID79``), non-white births (``NWBIR74``, ``NWBIR79``) and
    non-white proportions (``nwprop74``, ``nwprop79``). Projected CRS
    EPSG:32119 (NAD83 / North Carolina, metres).

    Source: Cressie (1993); distributed with the R package ``spData``.
    """
    with resources.as_file(_DIR / "nc_sids.geojson") as p:
        g = gpd.read_file(p)
    if g.crs is None:
        g = g.set_crs(32119)
    return g


def load_meuse_soil() -> gpd.GeoDataFrame:
    """Heavy-metal concentrations in topsoil of the Meuse floodplain (155 points).

    Metals in ppm (``cadmium``, ``copper``, ``lead``, ``zinc``), elevation,
    normalised (``dist``) and metric (``dist_m``) distance to the river,
    organic matter, flood frequency, soil type, lime class and land use.
    CRS EPSG:28992 (Amersfoort / RD New). Source: Burrough and McDonnell (1998),
    via the R package ``sp``.
    """
    d = _csv("meuse_soil.csv")
    for c in _CATEG:
        if c in d:
            d[c] = d[c].astype("string").astype(object).where(d[c].notna(), None)
    return gpd.GeoDataFrame(d, geometry=gpd.points_from_xy(d.x, d.y), crs=28992)


def load_meuse_grid() -> gpd.GeoDataFrame:
    """Prediction grid (40 m cells, 3103 points) covering the Meuse study area."""
    d = _csv("meuse_grid.csv")
    for c in ("ffreq", "soil"):
        d[c] = d[c].astype(str)
    return gpd.GeoDataFrame(d, geometry=gpd.points_from_xy(d.x, d.y), crs=28992)


def load_redwood_saplings() -> pd.DataFrame:
    """Locations of 62 redwood saplings in a unit square (Strauss 1975; Ripley 1977)."""
    return _csv("redwood_saplings.csv")


def list_datasets() -> pd.DataFrame:
    return pd.DataFrame({
        "dataset": ["nc_sids", "meuse_soil", "meuse_grid", "redwood_saplings"],
        "loader": ["load_nc_sids", "load_meuse_soil", "load_meuse_grid",
                   "load_redwood_saplings"],
        "type": ["polygons (areal counts)", "points (geostatistics)",
                 "points (prediction grid)", "point pattern"],
        "n": [100, 155, 3103, 62],
    })
