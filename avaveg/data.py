"""Datahenting: NVDB veg, Kartverket DTM (WCS), NVE løsneområder snøskred (S2), NVE skredhendelser, seNorge (GTS).
Bygger på kilder.py fra skredvarslingsplan-generatoren. Alle geometrier i EPSG:25833."""
import os, time, requests, numpy as np, pandas as pd, geopandas as gpd
from shapely import wkt
from shapely.geometry import shape

CRS = 25833
H = {"X-Client": "avaveg", "Accept": "application/json"}
NVDB = "https://nvdbapiles.atlas.vegvesen.no"
WCS = "https://wcs.geonorge.no/skwms1/wcs.hoyde-dtm-nhm-25833"
NVE_LOSNE = "https://kart.nve.no/enterprise/rest/services/SnoskredAktsomhetLosneOmr/MapServer/{lag}/query"
NVE_HENDELSER = "https://kart.nve.no/enterprise/rest/services/Skredhendelser2/FeatureServer/0/query"


def _get(url, **k):
    k.setdefault("timeout", 120)
    for i in range(5):
        try:
            r = requests.get(url, **k)
            if r.status_code < 500:
                return r
        except requests.exceptions.ConnectionError:
            if i == 4:
                raise
        time.sleep(2 + 3 * i)
    r.raise_for_status()
    return r


def veg(bounds):
    """Vegsenterlinje (bilveg, ikke kjørebane-detalj) innenfor bounds (xmin, ymin, xmax, ymax)."""
    p = dict(kartutsnitt=",".join(str(int(v)) for v in bounds), srid=5973, antall=1000)
    url = f"{NVDB}/vegnett/api/v4/veglenkesekvenser/segmentert"
    out = []
    while True:
        r = _get(url, params=p, headers=H); r.raise_for_status(); j = r.json()
        out += j["objekter"]
        if j["metadata"]["returnert"] < p["antall"]:
            break
        p["start"] = j["metadata"]["neste"]["start"]
    out = [v for v in out if v.get("typeVeg") in ("Enkel bilveg", "Rundkjøring", "Kanalisert veg")
           and v.get("detaljnivå") != "Kjørebane"]
    if not out:
        return gpd.GeoDataFrame({"vegref": []}, geometry=[], crs=CRS)
    ref = [(v.get("vegsystemreferanse") or {}).get("kortform") for v in out]
    d = gpd.GeoDataFrame({"vegref": ref}, geometry=[wkt.loads(v["geometri"]["wkt"]) for v in out], crs=5973).to_crs(CRS)
    d["geometry"] = d.geometry.force_2d()
    return d


def dtm(bounds, path, res=1.0, buf=0.0, step_celler=2000):
    """Kartverket DTM (nhm_dtm_topo_25833) som GeoTIFF. Gjenbruker fil som finnes."""
    import rasterio
    from rasterio.merge import merge
    if os.path.exists(path):
        return path
    x0, y0, x1, y1 = [int(round(v / res) * res) for v in (bounds[0] - buf, bounds[1] - buf, bounds[2] + buf, bounds[3] + buf)]
    step = int(step_celler * res)
    deler = []
    try:
        for xa in range(x0, x1, step):
            for ya in range(y0, y1, step):
                xb, yb = min(xa + step, x1), min(ya + step, y1)
                p = dict(service="WCS", version="1.0.0", request="GetCoverage", coverage="nhm_dtm_topo_25833",
                         crs="EPSG:25833", bbox=f"{xa},{ya},{xb},{yb}", resx=res, resy=res, format="GeoTIFF")
                for k in range(3):
                    r = _get(WCS, params=p, timeout=600)
                    if r.content[:2] in (b"II", b"MM"):
                        break
                    time.sleep(5)
                else:
                    raise RuntimeError("WCS svarte ikke med GeoTIFF: " + r.text[:300])
                fn = f"{path}.del{len(deler)}.tif"
                open(fn, "wb").write(r.content); deler.append(fn)
        src = [rasterio.open(f) for f in deler]
        arr, tr = merge(src, nodata=-9999)
        prof = src[0].profile
        prof.update(driver="GTiff", height=arr.shape[1], width=arr.shape[2], transform=tr, nodata=-9999,
                    dtype="float32", compress="deflate", predictor=3, tiled=True, blockxsize=256, blockysize=256, crs="EPSG:25833")
        with rasterio.open(path, "w", **prof) as d:
            d.write(arr.astype("float32"))
            d.update_tags(kilde=f"Kartverket DTM (hoydedata.no), NLOD, EPSG:25833, {res} m")
        for s in src:
            s.close()
    finally:
        for f in deler:
            if os.path.exists(f):
                os.remove(f)
    return path


def blokkmiddel(inn, ut, celle):
    """Blokkmidler DTM til grovere celle (f.eks. 1 m -> 5 m). Nodata holdes utenfor middelet."""
    import rasterio
    from rasterio.enums import Resampling
    with rasterio.open(inn) as s:
        f = s.res[0] / celle
        h, w = int(s.height * f), int(s.width * f)
        a = s.read(1, out_shape=(h, w), resampling=Resampling.average, masked=True)
        tr = s.transform * s.transform.scale(s.width / w, s.height / h)
        prof = s.profile; prof.update(height=h, width=w, transform=tr)
    with rasterio.open(ut, "w", **prof) as d:
        d.write(a.filled(-9999).astype("float32"), 1)
    return ut


def _arcgis(url, bounds, felt="*"):
    feats, off = [], 0
    while True:
        p = dict(geometry=",".join(map(str, bounds)), geometryType="esriGeometryEnvelope", inSR=CRS, outSR=CRS,
                 spatialRel="esriSpatialRelIntersects", outFields=felt, resultOffset=off, resultRecordCount=1000, f="geojson")
        j = _get(url, params=p).json()
        if "error" in j:
            raise RuntimeError(j["error"])
        feats += j.get("features", [])
        if not j.get("exceededTransferLimit") and not (j.get("properties") or {}).get("exceededTransferLimit"):
            break
        off += 1000
    if not feats:
        return gpd.GeoDataFrame(geometry=[], crs=CRS)
    return gpd.GeoDataFrame([f["properties"] for f in feats], geometry=[shape(f["geometry"]) for f in feats], crs=CRS)


def losne_nve(bounds, skogeffekt=True):
    """NVE aktsomhetskart snøskred S2: løsneområder (med/uten skogeffekt). Felt d0 [m] og V0 [m3] følger med."""
    d = _arcgis(NVE_LOSNE.format(lag=0 if skogeffekt else 1), bounds,
                "Id,MaxZ,MinZ,MeanZ,Slope,d0,V0,Probability,Shape_Area")
    if len(d):
        d = d.rename(columns={"d0": "nve_d0", "V0": "nve_V0"})
    return d


def hendelser(bounds):
    """NVE skredhendelser (punkt) innenfor bounds, med tid og skredtype."""
    d = _arcgis(NVE_HENDELSER, bounds, "skredtype,skrednavn,skredtidspunkt,vegskadet")
    if len(d):
        d["tid"] = pd.to_datetime(d.skredtidspunkt, unit="ms", errors="coerce")
    return d


def gts(x, y, tema, start="1957-09-01", slutt=None):
    """Daglig tidsserie fra NVE GridTimeSeries (seNorge 1 km). Returnerer (serie, gridhøyde moh)."""
    slutt = slutt or (pd.Timestamp.today() - pd.Timedelta(days=2)).strftime("%Y-%m-%d")
    j = _get(f"https://gts.nve.no/api/GridTimeSeries/{int(x)}/{int(y)}/{start}/{slutt}/{tema}.json", timeout=300).json()
    if "Error" in j:
        raise ValueError(j["Error"])
    d = np.array(j["Data"], float); d[d == j["NoDataValue"]] = np.nan
    idx = pd.date_range(pd.to_datetime(j["StartDate"], dayfirst=True).normalize(), periods=len(d), freq="D")
    return pd.Series(d, idx, name=tema), j["Altitude"]


def gts_naermeste_land(x, y, maks=3000):
    """Nærmeste seNorge-celle med data (unngår sjøceller). Returnerer (x, y, moh)."""
    for r_ in range(0, maks + 1, 500):
        for dx, dy in [(0, 0)] if r_ == 0 else [(r_, 0), (-r_, 0), (0, r_), (0, -r_), (r_, r_), (-r_, -r_), (r_, -r_), (-r_, r_)]:
            try:
                _, alt = gts(x + dx, y + dy, "tm", "2020-01-01", "2020-01-02")
                return x + dx, y + dy, alt
            except ValueError:
                continue
    raise ValueError("Ingen seNorge-celle funnet")
