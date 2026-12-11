"""Jobbfil (JSON) som kartsiden lager og kjøremotoren leser. Se jobb_eksempel.json."""
import json, copy
import geopandas as gpd
from shapely.geometry import shape

STANDARD = {
    "versjon": 1,
    "navn": "jobb",
    "omrade": None,                       # GeoJSON Polygon, crs i "omrade_crs"
    "omrade_crs": "EPSG:4326",
    "losne": {"kilde": "nve",             # nve | egne | pra | respons
              "skogeffekt": True,          # nve: lag med/uten skogeffekt
              "respons_sti": None,         # respons: lokal fil (shp/gpkg/geojson) med løsneområder, leses bare lokalt
              "polygoner": None,           # egne/respons: GeoJSON FeatureCollection
              "polygoner_crs": "EPSG:4326",
              "min_areal_m2": 500,
              "pra": {"hs": 1.8, "vind": "alle", "vind_tol": 45, "params": "paper", "skog": False}},
    "scenario": {"modus": "eva",          # eva | direkte | hesselbach
                 "T": [10, 30, 100, 300, 1000],
                 "klimapunkt": None,       # [x, y] EPSG:25833, ellers arealvektet sentroid av løsneområdene
                 "grad_m_per_100m": 0.05,
                 "d0": {},                 # direkte: {"navn": d0} eller {"alle": d0}; per T: {"T100": 1.2, ...}
                 "storrelser": [2, 3, 4], # hesselbach (EAWS 1–5)
                 "hesselbach_dybde": 1.0},
    "simulering": {"celle": 5.0, "dtm_res": 1.0, "buffer_m": 1500, "friksjon": "samosATAuto",
                   "tend": 400, "ncpu": 1, "parallell": None},
    "vegsjekk": {"pft_terskel": 0.05, "trykk_kpa": [1, 10, 30], "vegkategorier": ["E", "R", "F", "K"]},
    "ensemble": {"pa": True, "medlemmer": 10, "naer_veg_m": 50, "seed": 1},
    "maks_losneomrader": 200,
}


def _flett(a, b):
    for k, v in b.items():
        if isinstance(v, dict) and isinstance(a.get(k), dict):
            _flett(a[k], v)
        else:
            a[k] = v
    return a


def les(sti):
    j = _flett(copy.deepcopy(STANDARD), json.load(open(sti, encoding="utf-8")))
    if not j["omrade"]:
        raise ValueError("Jobbfila mangler 'omrade' (polygon).")
    if j["scenario"]["modus"] not in ("eva", "direkte", "hesselbach"):
        raise ValueError("scenario.modus må være eva, direkte eller hesselbach.")
    if j["losne"]["kilde"] not in ("nve", "egne", "pra", "respons"):
        raise ValueError("losne.kilde må være nve, egne, pra eller respons.")
    return j


def omrade(j, crs=25833):
    g = j["omrade"]
    g = g.get("geometry", g) if g.get("type") == "Feature" else g
    return gpd.GeoSeries([shape(g)], crs=j["omrade_crs"]).to_crs(crs).iloc[0]


def egne_polygoner(j, crs=25833, omr=None):
    import os
    if j["losne"]["kilde"] == "respons":
        if os.environ.get("GITHUB_ACTIONS"):
            raise ValueError("Respons-polygoner er interne og skal ikke kjøres i GitHub Actions. Kjør jobben lokalt.")
        sti = j["losne"].get("respons_sti")
        if sti:
            g = gpd.read_file(sti)
            if g.crs is None:
                raise ValueError("Respons-fila mangler CRS.")
            g = g.to_crs(crs)
            return g[g.intersects(omr)].copy() if omr is not None else g
    fc = j["losne"]["polygoner"]
    if not fc:
        raise ValueError("losne.kilde er egne/respons, men losne.polygoner er tom.")
    return gpd.GeoDataFrame.from_features(fc["features"], crs=j["losne"]["polygoner_crs"]).to_crs(crs)
