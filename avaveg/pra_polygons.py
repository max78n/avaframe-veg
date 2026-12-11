"""
Polygonering av PRA-raster til løsneområder (REL-input for AvaFrame).

1. Hysterese: kjerner > hi vokser i 8-nabolag så lenge PRA > lo.
2. Opprydding: morfologisk åpning, minsteareal.
3. Oppdeling etter skredløp: D8-strømning på DTM; hver PRA-celle følges nedover
   til den når et kanalnett (akkumulert areal > chan_m2). Kanalnettet deles i
   ledd ved samløp, og PRA-cellene får ID etter leddet de drenerer til.
4. Største areal: biter over max_m2 deles i kompakte deler (k-means på x,y).
5. Attributter: areal, helning, høyde, eksposisjon, bruddhøyde (thickness).
"""
import math
import numpy as np
from scipy import ndimage
from rasterio import features
from shapely.geometry import shape, Polygon, MultiPolygon

D8 = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]


def hysteresis(pra, hi=0.8, lo=0.6):
    p = np.nan_to_num(pra)
    lab, n = ndimage.label(p > lo, structure=np.ones((3, 3)))
    keep = np.zeros(n + 1, bool); keep[np.unique(lab[p > hi])] = True; keep[0] = False
    return keep[lab]


def d8_receivers(z, res):
    """Mottakercelle (flat indeks) for bratteste fall; -1 for lokale minima/kant."""
    H, W = z.shape
    zp = np.pad(z, 1, mode="constant", constant_values=np.inf)
    best = np.zeros((H, W)); rec = np.full((H, W), -1, np.int64)
    ii, jj = np.mgrid[0:H, 0:W]
    for dy, dx in D8:
        zn = zp[1 + dy:1 + dy + H, 1 + dx:1 + dx + W]
        s = (z - zn) / (res * math.hypot(dy, dx))
        better = s > best
        best = np.where(better, s, best)
        rec = np.where(better, (ii + dy) * W + (jj + dx), rec)
    return rec.ravel()


def accumulation(z, rec):
    """Oppstrøms antall celler (inkl. seg selv)."""
    acc = np.ones(z.size)
    order = np.argsort(-np.nan_to_num(z, nan=-1e9).ravel(), kind="stable")
    for i in order:
        r = rec[i]
        if r >= 0:
            acc[r] += acc[i]
    return acc


def channel_links(z, rec, chan):
    """Del kanalnett i ledd: ny ID ved kilde og samløp."""
    n = z.size
    nin = np.zeros(n, np.int32)
    ch = np.where(chan)[0]
    r = rec[ch]; ok = (r >= 0) & chan[np.clip(r, 0, n - 1)]
    np.add.at(nin, r[ok], 1)
    link = np.full(n, -1, np.int64); nxt = 0
    upstream = {}
    for i, rr in zip(ch[ok], r[ok]):
        upstream.setdefault(rr, []).append(i)
    order = ch[np.argsort(-z.ravel()[ch], kind="stable")]
    for i in order:
        if nin[i] == 1:
            link[i] = link[upstream[i][0]]
        else:
            link[i] = nxt; nxt += 1
    return link


def split_by_catchment(mask, z, res, chan_m2=20000.0, max_steps=4000):
    """Etikett per PRA-celle etter kanalledd den drenerer til."""
    zs = ndimage.uniform_filter(np.nan_to_num(z, nan=np.nanmin(z)), 3)  # demp DTM-støy
    rec = d8_receivers(zs, res)
    acc = accumulation(zs, rec)
    chan = acc * res * res >= chan_m2
    link = channel_links(zs, rec, chan)
    lab = np.full(z.size, -1, np.int64)
    memo = np.full(z.size, -2, np.int64)  # -2 = ukjent
    for i in np.where(mask.ravel())[0]:
        path = []; c = i; out = -1
        for _ in range(max_steps):
            if memo[c] != -2:
                out = memo[c]; break
            if chan[c]:
                out = link[c]; break
            path.append(c)
            c = rec[c]
            if c < 0:
                break
        for p in path:
            memo[p] = out
        lab[i] = out
    return lab.reshape(z.shape)


def _split_max(geom, max_m2, seed=0):
    from sklearn.cluster import KMeans
    if geom.area <= max_m2:
        return [geom]
    k = math.ceil(geom.area / max_m2)
    minx, miny, maxx, maxy = geom.bounds
    step = math.sqrt(geom.area / 4000)  # ~4000 prøvepunkter
    xs, ys = np.meshgrid(np.arange(minx, maxx, step), np.arange(miny, maxy, step))
    from shapely import contains_xy
    pts = np.c_[xs.ravel(), ys.ravel()]; pts = pts[contains_xy(geom, pts[:, 0], pts[:, 1])]
    if len(pts) < k * 10:
        return [geom]
    km = KMeans(k, n_init=4, random_state=seed).fit(pts)
    from shapely.geometry import MultiPoint
    from shapely.ops import voronoi_diagram
    cells = voronoi_diagram(MultiPoint([tuple(c) for c in km.cluster_centers_]), envelope=geom.envelope.buffer(10))
    parts = [geom.intersection(c) for c in cells.geoms]
    return [p for p in parts if not p.is_empty]


def _clean(g):
    if g.geom_type == "MultiPolygon":
        g = max(g.geoms, key=lambda x: x.area)
    if g.geom_type != "Polygon":
        return None
    return Polygon(g.exterior)  # AvaFrame tåler ikke hull


def make_polygons(pra, z, transform, res, hi=0.8, lo=0.6, min_m2=1000, split="catchment",
                  chan_m2=20000, max_m2=20000, d0=1.2, simplify=1.0, slope=None, aspect=None):
    """Returnerer liste av dict(geometry, area_m2, slope_mean, elev_mean, aspect_mean, thickness)."""
    m = hysteresis(pra, hi, lo)
    m = ndimage.binary_opening(m, iterations=1)
    if split == "catchment":
        lab = split_by_catchment(m, z, res, chan_m2)
        lab = np.where(m, lab + 1, 0)            # 0 = ikke PRA; -1+1=0 -> celler uten kanal faller bort
        lab = np.where(m & (lab == 0), lab.max() + 1, lab)
    else:
        lab, _ = ndimage.label(m, structure=np.ones((3, 3)))
    out = []
    for geom, v in features.shapes(lab.astype(np.int32), mask=lab > 0, transform=transform, connectivity=8):
        g = shape(geom).buffer(0)
        if g.area < min_m2:
            continue
        for part in (_split_max(g, max_m2) if max_m2 else [g]):
            part = _clean(part.simplify(simplify, preserve_topology=True))
            if part is None or part.area < min_m2:
                continue
            out.append(dict(geometry=part, area_m2=round(part.area), thickness=d0))
    # attributter
    if out:
        geoms = [o["geometry"] for o in out]
        ids = features.rasterize([(g, i + 1) for i, g in enumerate(geoms)], out_shape=z.shape, transform=transform)
        idx = np.arange(1, len(out) + 1)
        el = ndimage.mean(np.nan_to_num(z), ids, idx)
        for o, e in zip(out, el): o["elev_mean"] = round(float(e))
        if slope is not None:
            for o, s in zip(out, ndimage.mean(slope, ids, idx)): o["slope_mean"] = round(float(s), 1)
        if aspect is not None:
            sx = ndimage.mean(np.sin(np.radians(aspect)), ids, idx); cx = ndimage.mean(np.cos(np.radians(aspect)), ids, idx)
            for o, a, b in zip(out, sx, cx): o["aspect_mean"] = round(float(np.degrees(np.arctan2(a, b)) % 360))
    return out


def aspect_deg(z, res):
    """Eksposisjon (grader fra N, retning hellingen vender mot)."""
    gy, gx = np.gradient(np.nan_to_num(z), res)  # gy positiv nedover rader = sørover
    return (np.degrees(np.arctan2(-gx, gy)) % 360)


def write_gpkg(polys, path, crs="EPSG:25833", layer="REL"):
    import fiona
    from shapely.geometry import mapping
    keys = [k for k in ("area_m2", "slope_mean", "elev_mean", "aspect_mean", "thickness") if k in polys[0]]
    schema = {"geometry": "Polygon", "properties": {"id": "str", **{k: "float" for k in keys}}}
    with fiona.open(path, "w", driver="GPKG", layer=layer, crs=crs, schema=schema) as f:
        for i, p in enumerate(polys, 1):
            f.write({"geometry": mapping(p["geometry"]),
                     "properties": {"id": str(i), **{k: float(p[k]) for k in keys}}})
