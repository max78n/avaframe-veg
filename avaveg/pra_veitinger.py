#!/usr/bin/env python3
"""
PRA-generator etter Veitinger, Purves & Sovilla (2016), NHESS 16, 2211-2225.
Potential slab avalanche release areas (PRA) fra estimert vinterterreng.

Henter NHM DTM fra Kartverkets WCS (EPSG:25833, native 1 m) og blokkmidler til
arbeidsoppløsning (default 2 m som i artikkelen; 10 m = DTM10-ekvivalent). Beregner:
  - helning (fra 10 m DTM, Fig. 1)
  - vindle-indeks (Winstral/Plattner, kvantil innenfor sektor)
  - multiskala ruhet (VRM, Sappington 2007) med skala styrt av snødybde HS
  - fuzzy AND (Werners 1988), eq. 18-19
Utdata: PRA-possibility (0-1) som GeoTIFF + quicklook PNG.

To parametersett:
  --params paper : membership-funksjoner og skalaformel fra artikkelen (default)
  --params code  : forfatternes publiserte R-kode (github.com/jocha81/Avalanche-release),
                   som også brukes i AutoATES v2

Eksempel:
  python pra_veitinger.py --bbox 70000 6780000 74000 6784000 --hs 1.2 -o pra.tif   # 2 m fra 1 m
  python pra_veitinger.py --latlon 60.82 6.55 --size 3000 --hs 2.5 --wind 225 --wind-tol 30
"""
import argparse, math, os, sys, tempfile
import numpy as np
import requests
import rasterio
from rasterio.io import MemoryFile
from rasterio.warp import transform as warp_transform
from rasterio.enums import Resampling
from scipy import ndimage

WCS_URL = "https://wcs.geonorge.no/skwms1/wcs.hoyde-dtm-nhm-25833"
COVERAGE = "nhm_dtm_topo_25833"
CRS = "EPSG:25833"

PARAMS = {
    # bell: mu = 1 / (1 + |(x-c)/a|^(2b))
    "paper": dict(slope=(8, 3, 40), slope_lim=(28, 60),
                  rough=(0.01, 2, -0.005), rough_max=0.02,
                  wind=(2, 3, 2), wind_q=0.75),
    "code":  dict(slope=(11, 4, 43), slope_lim=(28, 60),
                  rough=(0.01, 5, -0.007), rough_max=0.01,
                  wind=(2, 5, 2), wind_q=0.5),
}


# ---------------------------------------------------------------- DTM-henting
def fetch_dtm(bbox, res, tile_px=2000, url=WCS_URL, coverage=COVERAGE):
    """Henter DTM fra Kartverket WCS 1.0.0 i flisbiter. bbox=(xmin,ymin,xmax,ymax) i 25833."""
    xmin, ymin, xmax, ymax = bbox
    nx, ny = int(round((xmax - xmin) / res)), int(round((ymax - ymin) / res))
    out = np.full((ny, nx), np.nan, dtype=np.float32)
    step = tile_px * res
    for ty in range(0, ny, tile_px):
        for tx in range(0, nx, tile_px):
            bx0 = xmin + tx * res
            by1 = ymax - ty * res
            w = min(tile_px, nx - tx); h = min(tile_px, ny - ty)
            bb = (bx0, by1 - h * res, bx0 + w * res, by1)
            p = dict(service="WCS", version="1.0.0", request="GetCoverage",
                     coverage=coverage, crs=CRS, format="GeoTIFF",
                     bbox=",".join(f"{v:.2f}" for v in bb), width=w, height=h)
            r = requests.get(url, params=p, timeout=300)
            r.raise_for_status()
            if not r.content[:4] in (b"II*\x00", b"MM\x00*"):
                raise RuntimeError(f"WCS-feil: {r.text[:300]}")
            with MemoryFile(r.content) as mf, mf.open() as ds:
                a = ds.read(1, out_shape=(h, w), resampling=Resampling.bilinear).astype(np.float32)
                if ds.nodata is not None:
                    a[a == ds.nodata] = np.nan
            a[(a < -100) | (a > 3000)] = np.nan
            out[ty:ty + h, tx:tx + w] = a
    transform = rasterio.transform.from_origin(xmin, ymax, res, res)
    return out, transform


# ---------------------------------------------------------------- terreng
def bell(x, a, b, c):
    return 1.0 / (1.0 + np.abs((x - c) / a) ** (2 * b))


def quad_gradient(z, res, r):
    """Helning/normal fra kvadratisk flate (Evans 1980; Wood 1996) over (2r+1)^2-vindu.
    På symmetrisk vindu er d = Σxz/Σx², e = Σyz/Σy² (ortogonalitet) -> eksakt minste kvadrat."""
    k = np.arange(-r, r + 1) * res
    X, Y = np.meshgrid(k, -k)  # y positiv mot nord (rad 0 = nord)
    kx = X / (X ** 2).sum(); ky = Y / (Y ** 2).sum()
    zf = np.where(np.isnan(z), np.nanmean(z), z)
    # correlate (ikke convolve) for riktig fortegn
    d = ndimage.correlate(zf, kx, mode="nearest")
    e = ndimage.correlate(zf, ky, mode="nearest")
    return d, e


def slope_deg(z, res, r=1):
    d, e = quad_gradient(z, res, r)
    return np.degrees(np.arctan(np.hypot(d, e)))


def vrm(z, res, r):
    """Vector ruggedness measure (eq. 10-15): normaler fra skala r, alltid 3x3 summering."""
    d, e = quad_gradient(z, res, r)
    n = np.sqrt(d ** 2 + e ** 2 + 1)
    nx, ny, nz = -d / n, -e / n, 1 / n
    s = lambda a: ndimage.uniform_filter(a, 3, mode="nearest") * 9
    R = np.sqrt(s(nx) ** 2 + s(ny) ** 2 + s(nz) ** 2)
    return 1 - R / 9


def wind_shelter(z, res, wind_dir, tol, radius_m, q):
    """Vindle-indeks (Winstral 2002 / Plattner 2006, eq. 9): kvantil q av
    arctan((z(x)-z(x0))/|x-x0|) for celler innen radius i oppvindssektoren.
    wind_dir = retning vinden kommer FRA (grader, N=0, Ø=90). Positiv = le."""
    rc = int(round(radius_m / res))
    offs = []
    for dy in range(-rc, rc + 1):
        for dx in range(-rc, rc + 1):
            dist = math.hypot(dx, dy) * res
            if dist == 0 or dist > radius_m + 1e-6:
                continue
            az = math.degrees(math.atan2(dx, -dy)) % 360  # dy<0 = nord
            if abs((az - wind_dir + 180) % 360 - 180) <= tol:
                offs.append((dy, dx, dist))
    if not offs:
        raise ValueError("Tom vindsektor – øk --wind-tol eller radius")
    zf = np.pad(z, rc, mode="edge")
    H, W = z.shape
    out = np.empty((H, W), np.float32)
    blk = max(1, int(1e8 // (len(offs) * W)))  # radvise blokker, ~400 MB
    for r0 in range(0, H, blk):
        r1 = min(H, r0 + blk)
        zc = z[r0:r1]
        st = np.empty((len(offs), r1 - r0, W), np.float32)
        for k, (dy, dx, dist) in enumerate(offs):
            st[k] = np.arctan((zf[rc + dy + r0: rc + dy + r1, rc + dx: rc + dx + W] - zc) / dist)
        out[r0:r1] = np.nanquantile(st, q, axis=0)
    return out


def resample(a, factor, shape):
    """Bilineær skalering til target-shape."""
    zoom = (shape[0] / a.shape[0], shape[1] / a.shape[1])
    out = ndimage.zoom(a, zoom, order=1)
    return out[:shape[0], :shape[1]] if out.shape[0] >= shape[0] and out.shape[1] >= shape[1] \
        else np.pad(out, ((0, shape[0] - out.shape[0]), (0, shape[1] - out.shape[1])), mode="edge")


def aggregate(z, f):
    """Blokkmiddel (som raster::aggregate)."""
    H, W = z.shape
    Hp, Wp = -(-H // f) * f, -(-W // f) * f
    zp = np.pad(z, ((0, Hp - H), (0, Wp - W)), mode="edge")
    return np.nanmean(zp.reshape(Hp // f, f, Wp // f, f), axis=(1, 3))


# ---------------------------------------------------------------- PRA
def compute_pra(z, res, hs, cv=0.35, wind_dir=0, wind_tol=180, params="paper",
                wind_radius=50.0, forest=None, verbose=True):
    P = PARAMS[params]
    log = print if verbose else (lambda *a: None)

    # --- ruhetsskala (vindusbredde i meter, referert til 2 m-grid i artikkelen)
    if params == "paper":
        S_cells2m = 2 * math.ceil(hs ** 2 * cv) + 1          # eq. 16
        imax2m = (S_cells2m - 1) // 2
    else:
        imax2m = max(1, math.ceil(3 * hs * cv - 0.1))       # R-kode
    L = (2 * imax2m + 1) * 2.0                              # skala i meter
    r_rough = max(1, int(round((L / res - 1) / 2)))
    L_eff = (2 * r_rough + 1) * res
    if res < 2:
        log("  Merk: metoden er kalibrert på 2 m (VRM summeres alltid 3x3 celler). "
            "1 m gir finere ruhet enn i artikkelen.")
    log(f"Ruhetsskala: mål {L:.0f} m, brukt {L_eff:.0f} m (r={r_rough} celler @ {res} m)")
    if L_eff > 1.5 * L:
        log(f"  ADVARSEL: oppløsning {res} m er for grov til å fange skala {L:.0f} m. "
            f"Snødybdeeffekten på ruhet blir svak; bruk --res 2 for full metode.")

    # --- helning fra 10 m DTM (Fig. 1)
    f10 = max(1, int(round(10 / res)))
    z10 = aggregate(z, f10) if f10 > 1 else z
    slope = slope_deg(z10, res * f10, 1)
    slope = resample(slope, f10, z.shape) if f10 > 1 else slope

    # --- ruhet
    if params == "code" and imax2m > 1 and res <= 2.5:
        # skalakorreksjon med helning (kun i R-koden): bratte heng beholder finere skala
        rough = vrm(z, res, imax2m)
        s_i = slope_deg(z, res, imax2m)
        coef = np.clip(1 - (s_i - 30) / 30, 0, 1)
        coef = np.round(1 + coef * (imax2m - 1))
        for i in range(1, imax2m):
            rough = np.where(coef == i, vrm(z, res, i), rough)
    else:
        rough = vrm(z, res, r_rough)

    # --- vindle (10 m grid, R-koden glatter DTM ved dyp snø)
    zw = z10
    if params == "code" and imax2m > 2 and res <= 2.5:
        zw = resample(aggregate(z, 2 * imax2m), None, z10.shape)
    ws = wind_shelter(zw, res * f10, wind_dir, wind_tol, wind_radius, P["wind_q"])
    ws = resample(ws, f10, z.shape) if f10 > 1 else ws

    # --- membership
    mu_s = bell(slope, *P["slope"])
    mu_s[(slope < P["slope_lim"][0]) | (slope > P["slope_lim"][1])] = 0
    mu_r = bell(rough, *P["rough"])
    mu_r[rough > P["rough_max"]] = 0
    mu_w = bell(ws, *P["wind"])

    # --- fuzzy AND (eq. 18-19)
    mn = np.minimum(np.minimum(mu_s, mu_r), mu_w)
    gamma = 1 - mn
    pra = gamma * mn + (1 - gamma) * (mu_s + mu_r + mu_w) / 3
    if forest is not None:
        pra = pra * (1 - forest)
    pra[np.isnan(z)] = np.nan
    return pra.astype(np.float32), dict(slope=slope, roughness=rough, windshelter=ws,
                                        mu_slope=mu_s, mu_rough=mu_r, mu_wind=mu_w)


# ---------------------------------------------------------------- IO
def write_tif(path, a, transform, nodata=np.nan):
    with rasterio.open(path, "w", driver="GTiff", height=a.shape[0], width=a.shape[1], count=1,
                       dtype="float32", crs=CRS, transform=transform, nodata=nodata,
                       compress="deflate") as d:
        d.write(a.astype(np.float32), 1)


def quicklook(path, z, pra, res, title):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap, BoundaryNorm
    ls = matplotlib.colors.LightSource(315, 45)
    hill = ls.hillshade(np.nan_to_num(z, nan=np.nanmean(z)), dx=res, dy=res)
    cmap = ListedColormap(["#c5d86d", "#f5e663", "#f39c12", "#d7191c"])
    norm = BoundaryNorm([0.0, 0.25, 0.5, 0.75, 1.0], 4)
    fig, ax = plt.subplots(figsize=(9, 9 * z.shape[0] / z.shape[1]), dpi=130)
    ax.imshow(hill, cmap="gray")
    m = np.ma.masked_where(~(pra >= 0.25), pra)  # vis kun >= 0.25 i farger
    im = ax.imshow(m, cmap=cmap, norm=norm, alpha=0.75)
    cs = ax.contour(z, levels=np.arange(0, 3000, 50), colors="k", linewidths=0.3, alpha=0.4)
    cb = fig.colorbar(im, ax=ax, fraction=0.035, ticks=[0.125, 0.375, 0.625, 0.875])
    cb.ax.set_yticklabels(["<0.25", "0.25–0.5", "0.5–0.75", ">0.75"])
    cb.set_label("PRA possibility")
    ax.set_title(title, fontsize=10); ax.set_xticks([]); ax.set_yticks([])
    fig.tight_layout(); fig.savefig(path); plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--bbox", nargs=4, type=float, metavar=("XMIN", "YMIN", "XMAX", "YMAX"),
                   help="EPSG:25833")
    g.add_argument("--latlon", nargs=2, type=float, metavar=("LAT", "LON"), help="senterpunkt WGS84")
    g.add_argument("--dtm", help="eksisterende DTM GeoTIFF (hopper over WCS)")
    ap.add_argument("--size", type=float, default=3000, help="kantlengde [m] ved --latlon")
    ap.add_argument("--res", type=float, default=2,
                    help="arbeidsoppløsning [m]: 2=artikkel (default), 1=native, 10=DTM10-ekvivalent")
    ap.add_argument("--wcs-resample", action="store_true",
                    help="la WCS resample i stedet for å hente 1 m og blokkmidle (raskere for store områder)")
    ap.add_argument("--hs", type=float, required=True, help="midlere snødybde [m]")
    ap.add_argument("--smooth", choices=["regular", "low"], default="regular",
                    help="terrengglatting: regular Cv=0.35, low Cv=0.2")
    ap.add_argument("--wind", type=float, default=0, help="vindretning FRA [grader]")
    ap.add_argument("--wind-tol", type=float, default=180, help="toleranse ± [grader] (180=alle retninger)")
    ap.add_argument("--wind-radius", type=float, default=50, help="søkeradius vindle [m]")
    ap.add_argument("--params", choices=["paper", "code"], default="paper")
    ap.add_argument("--forest", help="skogmaske GeoTIFF (1=skog), samme grid som DTM")
    ap.add_argument("--buffer", type=float, default=200, help="buffer mot kanteffekter [m]")
    ap.add_argument("--intermediates", action="store_true", help="skriv helning/ruhet/vindle/mu")
    pg = ap.add_argument_group("polygoner (REL-input til AvaFrame)")
    pg.add_argument("--polygons", action="store_true", help="lag løsneområde-polygoner (GPKG)")
    pg.add_argument("--hyst", nargs=2, type=float, default=[0.8, 0.6], metavar=("HI", "LO"))
    pg.add_argument("--min-area", type=float, default=1000, help="minste areal [m²]")
    pg.add_argument("--split", choices=["catchment", "none"], default="catchment", help="oppdeling etter skredløp")
    pg.add_argument("--chan-area", type=float, default=20000, help="akkumulert areal som definerer kanal [m²]")
    pg.add_argument("--max-area", type=float, default=20000, help="største areal per polygon [m²], 0 = av")
    pg.add_argument("--d0", type=float, default=1.2, help="bruddhøyde [m] (thickness-attributt)")
    ap.add_argument("-o", "--out", default="pra.tif")
    a = ap.parse_args()

    cv = 0.35 if a.smooth == "regular" else 0.2
    if a.dtm:
        with rasterio.open(a.dtm) as d:
            z = d.read(1).astype(np.float32); tr = d.transform; res = d.res[0]
            if d.nodata is not None: z[z == d.nodata] = np.nan
        crop = None
    else:
        if a.latlon:
            xs, ys = warp_transform("EPSG:4326", CRS, [a.latlon[1]], [a.latlon[0]])
            h = a.size / 2
            bbox = (xs[0] - h, ys[0] - h, xs[0] + h, ys[0] + h)
        else:
            bbox = tuple(a.bbox)
        res = a.res
        bbox = tuple(math.floor(v / res) * res if i < 2 else math.ceil(v / res) * res
                     for i, v in enumerate(bbox))
        b = math.ceil(a.buffer / res) * res
        print(f"Henter DTM {res} m for {bbox} (+{b:.0f} m buffer) ...")
        bb = (bbox[0] - b, bbox[1] - b, bbox[2] + b, bbox[3] + b)
        f = int(round(res))
        if not a.wcs_resample and abs(res - f) < 1e-9 and f >= 1:
            # native NHM-DTM er 1 m: hent 1 m og blokkmidle -> korrekt arealmiddel, ingen forskyvning
            npx = (bb[2] - bb[0]) * (bb[3] - bb[1])
            if npx > 1.5e8:
                print(f"  ({npx/1e6:.0f} Mpx på 1 m – vurder --wcs-resample for store områder)")
            z1, tr = fetch_dtm(bb, 1.0)
            z = aggregate(z1, f).astype(np.float32) if f > 1 else z1
            tr = rasterio.transform.from_origin(bb[0], bb[3], res, res)
        else:
            z, tr = fetch_dtm(bb, res)
        crop = int(b / res)
    forest = None
    if a.forest:
        with rasterio.open(a.forest) as d:
            forest = d.read(1, out_shape=z.shape, resampling=Resampling.nearest).astype(np.float32)

    pra, inter = compute_pra(z, res, a.hs, cv, a.wind, a.wind_tol, a.params, a.wind_radius, forest)

    if crop:
        sl = (slice(crop, -crop), slice(crop, -crop))
        pra, z = pra[sl], z[sl]
        inter = {k: v[sl] for k, v in inter.items()}
        tr = tr * rasterio.Affine.translation(crop, crop)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    write_tif(a.out, pra, tr)
    base = os.path.splitext(a.out)[0]
    write_tif(base + "_dtm.tif", z, tr)
    if a.intermediates:
        for k, v in inter.items():
            write_tif(f"{base}_{k}.tif", v, tr)
    wtxt = "alle retninger" if a.wind_tol >= 180 else f"vind fra {a.wind:.0f}°±{a.wind_tol:.0f}°"
    quicklook(base + ".png", z, pra, res,
              f"PRA (Veitinger et al. 2016, {a.params}) – HS {a.hs} m, Cv {cv}, {wtxt}, DTM {res:g} m")
    v = pra[~np.isnan(pra)]
    if a.polygons:
        from . import pra_polygons as PP
        pol = PP.make_polygons(pra, z, tr, res, a.hyst[0], a.hyst[1], a.min_area, a.split, a.chan_area,
                               a.max_area, a.d0, 1.0, inter["slope"], PP.aspect_deg(z, res))
        if pol:
            PP.write_gpkg(pol, base + "_rel.gpkg")
        print(f"Polygoner: {len(pol)} -> {base}_rel.gpkg")
    print(f"Ferdig: {a.out}  | andel >0.5: {np.mean(v > 0.5):.1%}, >0.75: {np.mean(v > 0.75):.1%}")


if __name__ == "__main__":
    main()
