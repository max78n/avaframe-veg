"""Les løsneområder og skredløp eksportert fra Respons (CSV eller zip), og SVV-kopien i data/.

Respons-eksporten (2026) har WKT i kolonnen `geometry` i lon/lat (EPSG:4326), selv om COORDSYS sier
ETRS89.UTM-33N. CRS bestemmes derfor av koordinatverdiene, ikke av COORDSYS. Zip pakkes ut i en ny, tom
mappe og kan inneholde CSV, shapefil, GeoPackage, GeoJSON eller FileGDB. Shapefiler korter feltnavn til
10 tegn (ID_LOSNEOMRADE -> ID_LOSNEOM), så kolonnene finnes også på prefiks.

Bruddhøyde: VOLUM_M3_FLAKSKRED er horisontalt areal × MAKS_3DOGNSNONEDBOR_CM/100 (kontrollert på eksport
16.12.2026: forholdet er 1,000). VOLUM/areal er altså vertikal snøhøyde. com1DFA bruker tykkelse normalt
på terrenget, så d0 = VOLUM/areal · cos ψ, der ψ er GJENNOMSNITTSHELNING (eller DTM-helning).
"""
import io, os, re, csv, zipfile, tempfile, pathlib, logging
import numpy as np
import pandas as pd
import geopandas as gpd
from shapely import wkt

log = logging.getLogger("avaveg")

# fullt navn -> navnet etter 10-tegns avkorting i shapefil
FELT = {
    "id_losne": "ID_LOSNEOMRADE", "id_lop": "ID_SKREDLOP", "objectid": "OBJECTID",
    "skredtype": "SKREDTYPE", "storrelse": "SKREDSTORRELSE_FLAKSSKRED", "hs3_cm": "MAKS_3DOGNSNONEDBOR_CM",
    "volum": "VOLUM_M3_FLAKSKRED", "helning": "GJENNOMSNITTSHELNING", "zmax": "Z_MAX", "zmin": "Z_MIN",
    "navn": "NAVNSKREDPUNKT", "lop_zmax": "ZMAX", "lop_zmin": "ZMIN", "nvdbid": "NVDBID",
}
def _tekst(serie):
    """Strengverdier uten pandas' .str-tilgang (feiler med gammel pyarrow, f.eks. i QGIS-Python)."""
    return serie.map(lambda v: "" if v is None or (isinstance(v, float) and v != v) else str(v))


def _id(serie):
    return _tekst(serie).map(lambda v: re.sub(r"\.0$", "", v))


GEOM_KOL = ("geometry", "wkt", "shape", "geom", "the_geom")
FILTYPER = (".csv", ".shp", ".gpkg", ".geojson", ".json")


def _kol(df, fullt, numerisk=False, intervall=None):
    """Finn kolonne på fullt navn, ellers på 10-tegns prefiks (shapefil). Ved flere treff: første som passer."""
    kol = {c.upper(): c for c in df.columns}
    if fullt in kol:
        return kol[fullt]
    kand = [c for u, c in kol.items() if u[:8] == fullt[:8] and len(u) <= 10]
    for c in kand:
        if not numerisk:
            return c
        v = pd.to_numeric(df[c], errors="coerce")
        if v.notna().any() and (intervall is None or v.dropna().between(*intervall).all()):
            return c
    return None


def _gjett_crs(geoms):
    """4326 hvis koordinatene er lon/lat, 25833 hvis de ser ut som UTM 33 i Norge."""
    b = gpd.GeoSeries(geoms).total_bounds
    if -180 <= b[0] and b[2] <= 180 and -90 <= b[1] and b[3] <= 90:
        return 4326
    if -1e6 < b[0] and b[2] < 1.5e6 and 6.3e6 < b[1] and b[3] < 8.0e6:
        return 25833
    raise ValueError(f"Ukjent koordinatsystem (utstrekning {b.round(1).tolist()}).")


def _les_csv(sti):
    raw = pathlib.Path(sti).read_bytes()
    tekst = raw.decode("utf-8-sig") if not raw.startswith(b"\xff\xfe") else raw.decode("utf-16")
    try:
        sep = csv.Sniffer().sniff(tekst[:4000].split("\n", 1)[0], delimiters=",;\t").delimiter
    except csv.Error:
        sep = ","
    d = pd.read_csv(io.StringIO(tekst), sep=sep, dtype=object, keep_default_na=False)
    gk = next((c for c in d.columns if c.strip().lower() in GEOM_KOL), None)
    if gk is None:
        raise ValueError(f"{pathlib.Path(sti).name}: fant ingen WKT-kolonne ({', '.join(GEOM_KOL)}).")
    geom = []
    for w in d[gk]:
        try:
            geom.append(wkt.loads(w) if w.strip() else None)
        except Exception:
            geom.append(None)
    d = d.drop(columns=gk)
    for c in d.columns:  # tall der det går
        kol = _tekst(d[c])
        v = pd.to_numeric(kol.map(lambda x: x.replace(",", ".")), errors="coerce")
        if v.notna().sum() == (kol.map(lambda x: x.strip()) != "").sum() and v.notna().any():
            d[c] = v
    g = gpd.GeoDataFrame(d, geometry=geom).dropna(subset=["geometry"])
    if "COORDSYS" in g.columns:
        log.info("%s: COORDSYS=%s ignoreres, CRS bestemmes av koordinatene.", pathlib.Path(sti).name,
                 ",".join(sorted(set(map(str, g["COORDSYS"])))))
    return g.set_crs(_gjett_crs(g.geometry))


def _les_vektor(sti, lag=None):
    g = gpd.read_file(sti, layer=lag) if lag else gpd.read_file(sti)
    g = g[g.geometry.notna()]
    if len(g) == 0:
        return g
    gjett = _gjett_crs(g.geometry)
    if g.crs is None:
        g = g.set_crs(gjett)
    elif g.crs.to_epsg() != gjett and (gjett == 4326) != g.crs.is_geographic:
        log.warning("%s: CRS i fila (%s) passer ikke med koordinatene; bruker EPSG:%d.", sti, g.crs.to_string(), gjett)
        g = g.set_crs(gjett, allow_override=True)
    return g


def _pakk_ut(zsti):
    """Pakk ut i ny, tom mappe. Avviser stier ut av mappa."""
    ut = pathlib.Path(tempfile.mkdtemp(prefix="respons_"))
    with zipfile.ZipFile(zsti) as z:
        for m in z.infolist():
            mal = (ut / m.filename).resolve()
            if not str(mal).startswith(str(ut.resolve()) + os.sep) and mal != ut.resolve():
                raise ValueError(f"Ulovlig sti i zip: {m.filename}")
        z.extractall(ut)
    return ut


def _filer(sti):
    p = pathlib.Path(sti)
    if p.suffix.lower() == ".zip":
        p = _pakk_ut(p)
    if p.is_dir():
        gdb = [d for d in p.rglob("*.gdb") if d.is_dir()]
        andre = [f for f in p.rglob("*") if f.is_file() and f.suffix.lower() in FILTYPER
                 and not any(d in f.parents for d in gdb) and not f.name.startswith("._")]
        return gdb + sorted(andre)
    return [p]


def les(stier):
    """Les en eller flere Respons-filer. Returnerer (løsneområder, skredløp) i EPSG:25833.
    Polygoner regnes som løsneområder og linjer som skredløp, uavhengig av filnavn."""
    if isinstance(stier, (str, os.PathLike)):
        stier = [stier]
    deler = []
    for s in stier:
        for f in _filer(s):
            if f.suffix.lower() == ".csv":
                deler.append(_les_csv(f))
            elif f.suffix.lower() == ".gdb" or f.is_dir():
                import pyogrio
                for lag, _ in pyogrio.list_layers(f):
                    deler.append(_les_vektor(f, lag))
            else:
                deler.append(_les_vektor(f))
    deler = [d.to_crs(25833) for d in deler if len(d)]
    if not deler:
        raise ValueError("Fant ingen geometrier i Respons-fila.")
    alle = gpd.GeoDataFrame(pd.concat(deler, ignore_index=True), crs=25833)
    gt = alle.geometry.geom_type
    los = alle[gt.isin(["Polygon", "MultiPolygon"])].copy()
    lop = alle[gt.isin(["LineString", "MultiLineString"])].copy()
    return _losne_attr(los), _lop_attr(lop)


def _losne_attr(g):
    """Standardkolonner: kilde_id, objectid, skredtype, storrelse, hs3_m, volum_m3, helning_kilde, d0_vertikal, d0_polygon."""
    g = g.copy()
    if g.empty:
        return g
    g["geometry"] = g.geometry.make_valid()
    hent = lambda k, **kw: (lambda c: g[c] if c else pd.Series(np.nan, index=g.index))(_kol(g, FELT[k], **kw))
    idk = _kol(g, FELT["id_losne"]); obj = _kol(g, FELT["objectid"])
    g["objectid"] = _id(g[obj]) if obj else ""
    g["kilde_id"] = _tekst(g[idk]) if idk else g["objectid"]
    g["skredtype"] = hent("skredtype")
    g["storrelse"] = pd.to_numeric(hent("storrelse", numerisk=True, intervall=(1, 5)), errors="coerce")
    g["hs3_m"] = pd.to_numeric(hent("hs3_cm", numerisk=True), errors="coerce") / 100.0
    g["volum_m3"] = pd.to_numeric(hent("volum", numerisk=True), errors="coerce")
    g["helning_kilde"] = pd.to_numeric(hent("helning", numerisk=True, intervall=(0, 90)), errors="coerce")
    areal = g.geometry.area  # horisontalt, EPSG:25833
    g["d0_vertikal"] = (g["volum_m3"] / areal).where(g["volum_m3"] > 0, g["hs3_m"]).round(3)
    g["d0_polygon"] = (g["d0_vertikal"] * np.cos(np.radians(g["helning_kilde"]))).round(3)  # NaN uten helning: settes fra DTM i kjor
    return g


def _lop_attr(g):
    g = g.copy()
    if g.empty:
        return g
    idk = _kol(g, FELT["id_lop"]); obj = _kol(g, FELT["objectid"]); nv = _kol(g, FELT["navn"])
    g["objectid"] = _id(g[obj]) if obj else ""
    g["kilde_id"] = _tekst(g[idk]) if idk else g["objectid"]
    g["navn"] = g[nv] if nv else ""
    for k, f in (("zmax", "lop_zmax"), ("zmin", "lop_zmin")):
        c = _kol(g, FELT[f], numerisk=True)
        g[k] = pd.to_numeric(g[c], errors="coerce") if c else np.nan
    return g


def velg(g, ider):
    """Filtrer på Respons-ID (ID_LOSNEOMRADE) eller OBJECTID. Feiler hvis en ID ikke finnes."""
    if not ider:
        return g
    ider = [str(i).strip() for i in ider]
    treff = g["kilde_id"].isin(ider) | g["objectid"].isin(ider)
    mangler = [i for i in ider if not ((g["kilde_id"] == i) | (g["objectid"] == i)).any()]
    if mangler:
        raise ValueError(f"Fant ikke løsneområde(r) {', '.join(mangler)} i Respons-fila.")
    return g[treff].copy()


def tabell(g):
    """Kort oversikt (for respons_liste.py)."""
    kol = ["kilde_id", "objectid", "skredtype", "storrelse", "hs3_m", "volum_m3", "helning_kilde", "d0_vertikal", "d0_polygon"]
    t = g[kol].copy(); t.insert(3, "areal_m2", g.geometry.area.round(0))
    c = g.geometry.representative_point()
    t["x"] = c.x.round(0); t["y"] = c.y.round(0)
    return t
