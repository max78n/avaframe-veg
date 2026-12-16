"""Jobbfil (JSON) som kartsiden lager og kjøremotoren leser. Se jobb_eksempel.json."""
import json, copy
import geopandas as gpd
from shapely.geometry import shape

STANDARD = {
    "versjon": 1,
    "navn": "jobb",
    "omrade": None,                       # GeoJSON Polygon, crs i "omrade_crs"
    "omrade_crs": "EPSG:4326",
    "losne": {"kilde": "nve",             # nve | egne | pra | respons | svv
              "skogeffekt": True,          # nve: lag med/uten skogeffekt
              "svv_typer": ["Flakskred, tørre", "Løssnøskred, tørre"],  # svv: skredtyper som tas med (fritt i data/svv_losneomrader.csv)
              "respons_sti": None,         # respons: lokal fil eller liste (csv/zip/shp/gpkg/geojson), leses bare lokalt
              "respons_id": [],            # respons: ID_LOSNEOMRADE eller OBJECTID som skal kjøres (tom = alle i området)
              "polygoner": None,           # egne/respons: GeoJSON FeatureCollection
              "polygoner_crs": "EPSG:4326",
              "min_areal_m2": 500,
              "pra": {"hs": 1.8, "vind": "alle", "vind_tol": 45, "params": "paper", "skog": False}},
    "scenario": {"modus": "eva",          # eva | direkte | hesselbach
                 "T": [10, 30, 100, 300, 1000],
                 "klimapunkt": None,       # [x, y] EPSG:25833, ellers arealvektet sentroid av løsneområdene
                 "grad_m_per_100m": 0.05,
                 "d0": {},                 # direkte: {"navn": d0} eller {"alle": d0}; per T: {"T100": 1.2, ...}
                 "d0_fra_losneomrade": False,  # direkte: bruk d0 fra kilden (Respons/SVV: VOLUM/areal·cos ψ, egne: thickness)
                 "storrelser": [1, 2, 3, 4, 5], # hesselbach: størrelse A (Fischer et al. 2026), løsnevolum 20·5^A
                 "hesselbach_dybde": 1.0},
    "simulering": {"celle": 5.0, "dtm_res": 1.0, "buffer_m": 1500, "friksjon": "samosATAuto",
                   "tend": 400, "ncpu": 1, "parallell": None},
    "vegsjekk": {"pft_terskel": 0.05, "ov_avstand_m": 20, "trykk_kpa": [1, 10, 30], "vegkategorier": ["E", "R", "F", "K"]},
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
    if not j["omrade"] and not (j["losne"]["kilde"] == "respons" and j["losne"].get("respons_id")):
        raise ValueError("Jobbfila mangler 'omrade' (polygon).")
    if j["scenario"]["modus"] not in ("eva", "direkte", "hesselbach"):
        raise ValueError("scenario.modus må være eva, direkte eller hesselbach.")
    if j["losne"]["kilde"] not in ("nve", "egne", "pra", "respons", "svv"):
        raise ValueError("losne.kilde må være nve, egne, pra, respons eller svv.")
    return j


def omrade(j, crs=25833):
    g = j["omrade"]
    if not g:
        return None
    g = g.get("geometry", g) if g.get("type") == "Feature" else g
    return gpd.GeoSeries([shape(g)], crs=j["omrade_crs"]).to_crs(crs).iloc[0]


def egne_polygoner(j, crs=25833, omr=None):
    fc = j["losne"]["polygoner"]
    if not fc:
        raise ValueError("losne.kilde er egne, men losne.polygoner er tom.")
    return gpd.GeoDataFrame.from_features(fc["features"], crs=j["losne"]["polygoner_crs"]).to_crs(crs)


def respons_polygoner(j, omr, crs=25833):
    """Respons-eksport (csv/zip/shp/...), bare lokalt. Returnerer (løsneområder, skredløp) i området."""
    import os
    from . import respons as R
    if os.environ.get("GITHUB_ACTIONS"):
        raise ValueError("Respons-polygoner er interne og skal ikke kjøres i GitHub Actions. Kjør jobben lokalt.")
    sti = j["losne"].get("respons_sti")
    if not sti:
        raise ValueError("losne.kilde er respons, men losne.respons_sti er tom.")
    los, lop = R.les(sti)
    ider = j["losne"].get("respons_id") or []
    los = R.velg(los, ider) if ider else los[los.intersects(omr)].copy()
    if not ider and los.empty:
        raise ValueError("Ingen Respons-løsneområder i området.")
    if len(lop):
        lop = lop[lop.intersects(omr.buffer(500))].copy()
    return los, lop


def svv_polygoner(j, omr, crs=25833):
    """SVVs digitaliserte løsneområder (data/svv_losneomrader.csv, samme format som Respons-eksporten),
    filtrert på område og skredtype. Dekningen er delvis (eksporten er trolig avkortet ved 2000 rader)."""
    import pathlib
    from . import respons as R
    sti = pathlib.Path(__file__).resolve().parent.parent / "data" / "svv_losneomrader.csv"
    g, _ = R.les(sti)
    g = g[g.geometry.intersects(omr)].copy()
    typer = j["losne"].get("svv_typer")
    if typer:
        g = g[g["skredtype"].isin(typer)].copy()
    return g
