"""Kjøremotor: jobbfil -> data -> løsneområder -> d0 per scenario -> com1DFA -> vegsjekk -> ensemble -> resultat."""
import json, shutil, pathlib, time, logging
import numpy as np
import pandas as pd, pandas as pd, geopandas as gpd, rasterio
from rasterio.mask import mask as rmask
from rasterio import features
from shapely.geometry import shape, box
from . import data, d0 as D0, jobb as J

log = logging.getLogger("avaveg")


# ---------- løsneområder ----------
VIND = {"N": 0, "NØ": 45, "Ø": 90, "SØ": 135, "S": 180, "SV": 225, "V": 270, "NV": 315}


def pra_polygoner(j, omr, dtm1, buf=200.0):
    """Veitinger-PRA (2 m, som artikkelen) fra 1 m DTM, polygonisert til løsneområder (uten hull)."""
    from . import pra_veitinger as PV, pra_polygons as PP
    c = j["losne"]["pra"]
    with rasterio.open(dtm1) as s:
        b = omr.bounds; sb = s.bounds
        w = rasterio.windows.from_bounds(max(b[0] - buf, sb.left), max(b[1] - buf, sb.bottom),
                                         min(b[2] + buf, sb.right), min(b[3] + buf, sb.top), s.transform)
        w = w.round_offsets().round_lengths()
        z1 = s.read(1, window=w, masked=True).astype("float32").filled(np.nan)
        tr1 = s.window_transform(w)
    f = 2; H, W = (z1.shape[0] // f) * f, (z1.shape[1] // f) * f
    z = PV.aggregate(z1[:H, :W], f).astype("float32")
    tr = rasterio.Affine(2 * tr1.a, 0, tr1.c, 0, 2 * tr1.e, tr1.f)
    vind = c.get("vind", "alle"); tol = 180 if vind == "alle" else float(c.get("vind_tol", 45))
    pra, inter = PV.compute_pra(z, 2.0, float(c.get("hs", 1.8)), 0.35, float(VIND.get(vind, 0)), tol,
                                c.get("params", "paper"), 50.0, None, verbose=False)
    pol = PP.make_polygons(pra, z, tr, 2.0, min_m2=j["losne"]["min_areal_m2"], d0=float(c.get("d0", 1.2)),
                           slope=inter["slope"], aspect=PP.aspect_deg(z, 2.0))
    if not pol:
        return gpd.GeoDataFrame(geometry=[], crs=25833)
    g = gpd.GeoDataFrame([{k: v for k, v in p.items() if k != "geometry"} for p in pol],
                         geometry=[p["geometry"] for p in pol], crs=25833)
    return g.rename(columns={"thickness": "pra_d0"})


KILDEKOL = ["kilde_id", "objectid", "skredtype", "storrelse", "hs3_m", "volum_m3", "helning_kilde", "d0_vertikal", "d0_polygon"]


def losneomrader(j, omr, dtm5, dtm1=None):
    """Returnerer (løsneområder, skredløp). Skredløp finnes bare for Respons."""
    k = j["losne"]["kilde"]; lop = gpd.GeoDataFrame(geometry=[], crs=25833)
    if k == "respons":
        g, lop = J.respons_polygoner(j, omr)
    elif k == "nve":
        g = data.losne_nve(omr.bounds, j["losne"]["skogeffekt"])
    elif k == "svv":
        g = J.svv_polygoner(j, omr)
    elif k == "egne":
        g = J.egne_polygoner(j, omr=omr)
    else:
        g = pra_polygoner(j, omr, dtm1)
    if g.empty:
        raise ValueError("Ingen løsneområder i området.")
    if k in ("respons", "svv"):  # bare standardkolonner videre (ingen brukernavn/fritekst i resultatene)
        g = g[KILDEKOL + ["geometry"]].copy()
    if not (k == "respons" and j["losne"].get("respons_id")):  # valgte Respons-ID kjøres selv om de stikker ut av området
        g = g[g.geometry.intersects(omr)].copy()
    g["geometry"] = g.geometry.make_valid().buffer(0)
    g = g.explode(index_parts=False)
    g = g[g.geometry.type == "Polygon"].copy()
    g["geometry"] = [shape({"type": "Polygon", "coordinates": [list(p.exterior.coords)]}) for p in g.geometry]  # uten hull
    g = g[g.area >= j["losne"]["min_areal_m2"]].reset_index(drop=True)
    if len(g) > j["maks_losneomrader"]:
        raise ValueError(f"{len(g)} løsneområder er over grensen {j['maks_losneomrader']}. Mindre område eller høyere grense.")
    g["lid"] = [f"L{i+1:03d}" for i in range(len(g))]
    # terrengstatistikk fra 5 m DTM
    with rasterio.open(dtm5) as s:
        z = s.read(1, masked=True).astype(float)
        gy, gx = np.gradient(z.filled(np.nan), s.res[0])
        helning = np.degrees(np.arctan(np.hypot(gx, gy)))
        zs, hs = [], []
        for geom in g.geometry:
            m = features.geometry_mask([geom], z.shape, s.transform, invert=True, all_touched=True)
            zs.append(float(np.nanmean(z.filled(np.nan)[m]))); hs.append(float(np.nanmean(helning[m])))
    g["areal_m2"] = g.area.round(0)
    g["z_middel"] = np.round(zs, 0)
    g["helning"] = np.round(hs, 1)
    if "d0_vertikal" in g.columns:  # mangler helning i kilden: bruk DTM-helning for normaltykkelse
        mangler = g["d0_polygon"].isna() & g["d0_vertikal"].notna()
        g.loc[mangler, "d0_polygon"] = (g.loc[mangler, "d0_vertikal"] * np.cos(np.radians(g.loc[mangler, "helning"]))).round(3)
    return g, lop


# ---------- d0 per scenario ----------
def scenarioer(j, g, arbeid):
    """Returnerer (DataFrame med lid, scenario, d0, ev. geometri-overstyring), klimainfo, bootstrap-fordelinger."""
    s = j["scenario"]; rader = []; info = {}; boot = {}
    if s["modus"] == "eva":
        if s["klimapunkt"]:
            x, y = s["klimapunkt"]
        else:
            w = g.area; c = g.geometry.centroid
            x, y = float((c.x * w).sum() / w.sum()), float((c.y * w).sum() / w.sum())
        x, y, zref = data.gts_naermeste_land(x, y)
        serie, _ = data.gts(x, y, "sdfsw3d")
        am = D0.arsmaks(serie) / 100.0  # cm -> m
        tab = D0.eva(am, s["T"]); bs = D0.eva_bootstrap(am, s["T"], seed=j["ensemble"]["seed"])
        info = dict(klimapunkt=[x, y], z_ref=zref, ar=[int(am.index.min()), int(am.index.max())], n_ar=len(am),
                    eva=tab.round(3).to_dict("records"))
        am.to_csv(arbeid / "arsmaks_sdfsw3d_m.csv", encoding="utf-8-sig", sep=";")
        for i, T in enumerate(s["T"]):
            dhs = float(tab.gumbel.iloc[i])
            for _, r in g.iterrows():
                d = float(D0.d0_salm(dhs, zref, r.z_middel, r.helning, s["grad_m_per_100m"]))
                rader.append(dict(lid=r.lid, scenario=f"T{T}", T=T, dhs3_m=round(dhs, 3), d0=round(d, 3)))
                boot[(r.lid, f"T{T}")] = D0.d0_salm(bs[:, i], zref, r.z_middel, r.helning, s["grad_m_per_100m"])
    elif s["modus"] == "direkte":
        dd = s["d0"]; fra = s.get("d0_fra_losneomrade")
        if not dd and not fra:
            raise ValueError("scenario.d0 er tom.")

        def fra_polygon(r):
            for c in ("d0_polygon", "thickness"):  # Respons/SVV: VOLUM/areal·cos ψ; egne: thickness
                if c in g.columns and pd.notna(getattr(r, c, None)):
                    return float(getattr(r, c))
            return None
        for _, r in g.iterrows():
            kilde = dd.get(r.lid)
            if kilde is None and fra:
                kilde = fra_polygon(r)
            if kilde is None:
                kilde = dd.get("alle")
            if kilde is None:
                kilde = fra_polygon(r)
            if kilde is None:
                raise ValueError(f"Mangler d0 for {r.lid}.")
            for sc, v in (kilde.items() if isinstance(kilde, dict) else [("direkte", kilde)]):
                rader.append(dict(lid=r.lid, scenario=sc, T=None, d0=float(v)))
    else:  # hesselbach: størrelse A, løsnevolum V_O(A) = 20·5^A, fast dybde (Hesselbach et al. 2026, Fischer et al. 2026)
        dyb = s["hesselbach_dybde"]
        for _, r in g.iterrows():
            am = D0.a_max(r.areal_m2, dyb)
            for st in s["storrelser"]:
                a = D0.hesselbach_areal(st, dyb)
                rader.append(dict(lid=r.lid, scenario=f"S{st}", T=None, d0=dyb, maal_areal_m2=a, storrelse=int(st),
                                  a_max=am, utelukket=bool(st > am)))
    return pd.DataFrame(rader), info, boot


def hesselbach_geom(geom, areal, dtm5):
    """Øverste, sammenhengende del av løsneområdet: cellene over en høydeterskel som henger sammen med høyeste celle,
    terskelen senkes til arealet er nådd (litt over målet, én celle-rad)."""
    from scipy import ndimage
    if areal >= geom.area:
        return geom
    with rasterio.open(dtm5) as s:
        z, tr = rmask(s, [geom], crop=True, filled=True, nodata=np.nan, all_touched=False)
        z = z[0]; celle = s.res[0] ** 2
    ok = np.isfinite(z); zz = np.where(ok, z, -np.inf)
    topp = np.unravel_index(np.argmax(zz), z.shape)
    n = areal / celle
    nivaer = np.sort(np.unique(zz[ok]))[::-1]

    def komp(t):
        lab, _ = ndimage.label(zz >= t)
        return lab == lab[topp]
    lo, hi = 0, len(nivaer) - 1
    if komp(nivaer[hi]).sum() < n:
        m = komp(nivaer[hi])
    else:
        while lo < hi:
            mid = (lo + hi) // 2
            if komp(nivaer[mid]).sum() >= n:
                hi = mid
            else:
                lo = mid + 1
        m = komp(nivaer[lo])
    polys = [shape(p) for p, v in features.shapes(m.astype("uint8"), mask=m, transform=tr) if v == 1]
    return max(polys, key=lambda p: p.area).simplify(1)


# ---------- com1DFA ----------
def com1dfa(dem_asc_kilde, rel_geom, d0, mappe, sim):
    from avaframe.in3Utils import cfgUtils, logUtils
    from avaframe.com1DFA import com1DFA
    mappe = pathlib.Path(mappe)
    for d in ("REL", "ENT", "RES"):
        (mappe / "Inputs" / d).mkdir(parents=True, exist_ok=True)
    shutil.copy(dem_asc_kilde, mappe / "Inputs" / "dem.asc")
    gpd.GeoDataFrame({"name": ["rel"], "id": ["0"], "thickness": [float(d0)]}, geometry=[rel_geom], crs=25833) \
        .to_file(mappe / "Inputs" / "REL" / "rel.shp")
    cm = cfgUtils.getGeneralConfig()
    cm["MAIN"]["avalancheDir"] = str(mappe); cm["MAIN"]["nCPU"] = str(sim["ncpu"])
    cm["FLAGS"]["createReport"] = "False"; cm["FLAGS"]["savePlot"] = "False"
    logUtils.initiateLogger(str(mappe), "avaveg")
    cfg = cfgUtils.getModuleConfig(com1DFA, str(mappe), toPrint=False)
    cfg["GENERAL"]["meshCellSize"] = str(sim["celle"]); cfg["GENERAL"]["frictModel"] = sim["friksjon"]
    cfg["GENERAL"]["resType"] = "ppr|pft|pfv"; cfg["GENERAL"]["tEnd"] = str(sim["tend"])
    com1DFA.com1DFAMain(cm, cfgInfo=cfg)
    ut = {}
    for asc in (mappe / "Outputs" / "com1DFA" / "peakFiles").glob("*.asc"):
        typ = asc.stem.split("_")[-1]
        tif = mappe / f"{typ}.tif"
        with rasterio.open(asc) as s:
            a = s.read(1); prof = s.profile
        prof.update(driver="GTiff", crs="EPSG:25833", compress="deflate", dtype="float32")
        with rasterio.open(tif, "w", **prof) as d:
            d.write(a.astype("float32"), 1)
        ut[typ] = tif
    return ut


def dem_utsnitt(dtm5, geom, buffer_m, ut_asc):
    """ASCII-grid rundt ett løsneområde (com1DFA-input)."""
    with rasterio.open(dtm5) as s:
        b = geom.buffer(buffer_m).bounds; sb = s.bounds
        w = rasterio.windows.from_bounds(max(b[0], sb.left), max(b[1], sb.bottom), min(b[2], sb.right), min(b[3], sb.top), s.transform)
        w = w.round_offsets().round_lengths()
        a = s.read(1, window=w, masked=True).filled(-9999).astype("float64"); tr = s.window_transform(w)
    cs = abs(tr.a); nr, nc = a.shape
    with open(ut_asc, "w") as f:
        f.write(f"ncols {nc}\nnrows {nr}\nxllcorner {tr.c:.3f}\nyllcorner {tr.f - nr * cs:.3f}\ncellsize {cs}\nNODATA_value -9999\n")
        np.savetxt(f, a, fmt="%.2f")
    return ut_asc


# ---------- vegsjekk ----------
def vegpunkter(veg, steg=1.0):
    """Veglinje som punkter hver `steg` m, med vegref og løpemeter."""
    rader = []
    for i, r in veg.iterrows():
        L = r.geometry.length
        for s in np.arange(0, L, steg):
            p = r.geometry.interpolate(s); rader.append((r.vegref, i, s, p.x, p.y))
    return pd.DataFrame(rader, columns=["vegref", "seg", "m", "x", "y"])


def vegsjekk(res, vp, veglinje, vs, steg=1.0):
    """Krysser skredet veglinja (pft > terskel)? Vegmeter over trykkgrenser, maks på veg, avstand fra skred til veg."""
    tom = dict(naar_veg=False, veg_m=0.0, maks_ppr_veg=0.0, maks_pft_veg=0.0, maks_pfv_veg=0.0, avstand_veg_m=np.nan,
               **{f"veg_m_over_{k}kPa": 0.0 for k in vs["trykk_kpa"]})
    with rasterio.open(res["pft"]) as s:
        a = s.read(1); tr = s.transform
    fot = [shape(p) for p, v in features.shapes((a > vs["pft_terskel"]).astype("uint8"), transform=tr) if v == 1]
    if vp.empty:
        return tom, np.zeros(0, bool)
    from shapely.ops import unary_union
    avst = float(unary_union(fot).distance(veglinje)) if fot else np.nan
    xy = list(zip(vp.x, vp.y))
    with rasterio.open(res["pft"]) as s:
        pft = np.array([v[0] for v in s.sample(xy, masked=True)], float)
    with rasterio.open(res["ppr"]) as s:
        ppr = np.array([v[0] for v in s.sample(xy, masked=True)], float)
    pft = np.nan_to_num(np.clip(pft, 0, None)); ppr = np.nan_to_num(np.clip(ppr, 0, None))
    if "pfv" in res:
        with rasterio.open(res["pfv"]) as s:
            pfv = np.nan_to_num(np.clip(np.array([v[0] for v in s.sample(xy, masked=True)], float), 0, None))
    else:
        pfv = np.zeros(len(xy))
    over = pft > vs["pft_terskel"]
    ut = dict(naar_veg=bool(over.any()), veg_m=float(over.sum() * steg),
              maks_ppr_veg=float(ppr.max()), maks_pft_veg=float(pft.max()), maks_pfv_veg=float(pfv.max()),
              avstand_veg_m=round(avst, 1))
    for k in vs["trykk_kpa"]:
        ut[f"veg_m_over_{k}kPa"] = float((ppr >= k).sum() * steg)
    return ut, over


def z_min_fotavtrykk(pft_tif, dem_asc, terskel):
    """Laveste terrenghøyde der pft > terskel (utløpets nedre ende)."""
    with rasterio.open(pft_tif) as s:
        a = s.read(1)
    with rasterio.open(dem_asc) as s:
        z = s.read(1, masked=True).astype(float).filled(np.nan)
    if z.shape != a.shape:
        return np.nan
    m = (a > terskel) & np.isfinite(z)
    return round(float(z[m].min()), 1) if m.any() else np.nan


def sammenlign_skredlop(g, lop, resultat, dtm5, maks_avstand=200.0):
    """Knytt hvert løsneområde til nærmeste Respons-skredløp (innen maks_avstand) og sammenlign nedre ende.
    dz = z_min simulert − ZMIN Respons (negativ: simuleringen går lenger ned)."""
    if lop is None or lop.empty or resultat.empty:
        return resultat
    with rasterio.open(dtm5) as s:
        def z(p):
            v = list(s.sample([(p.x, p.y)], masked=True))[0][0]
            return float(v) if v is not np.ma.masked else np.nan
        ende = []
        for geom in lop.geometry:
            linje = max(getattr(geom, "geoms", [geom]), key=lambda l: l.length)
            a, b = linje.interpolate(0), linje.interpolate(linje.length)
            ende.append(min((a, b), key=lambda p: z(p) if np.isfinite(z(p)) else 1e9))
    knytt = {}
    for r in g.itertuples():
        d = lop.distance(r.geometry)
        if len(d) and d.min() <= maks_avstand:
            i = d.idxmin(); knytt[r.lid] = (i, round(float(d.min()), 1))
    rader = []
    for r in resultat.itertuples(index=False):
        if r.lid not in knytt:
            rader.append({}); continue
        i, avst = knytt[r.lid]; l = lop.loc[i]; p = ende[lop.index.get_loc(i)]
        zmin = l["zmin"] if pd.notna(l["zmin"]) else z(p)
        rader.append(dict(skredlop_id=l["kilde_id"], skredlop_navn=l.get("navn", ""), skredlop_zmin=zmin,
                          skredlop_avstand_m=avst,
                          dz_utlop_m=round(r.z_min_pft - zmin, 1) if pd.notna(r.z_min_pft) and pd.notna(zmin) else np.nan))
    return pd.concat([resultat.reset_index(drop=True), pd.DataFrame(rader)], axis=1)


def over_veg(pft_tif, asc, veglinje, terskel, avstand):
    """Går skredet over vegen (OV)? Sant hvis celler med pft > terskel ligger >= `avstand` m fra veglinja og lavere enn
    nærmeste vegcelle (nedenfor vegen). Returnerer (bool, antall celler)."""
    from scipy import ndimage
    if veglinje is None:
        return False, 0
    with rasterio.open(pft_tif) as s:
        a = s.read(1); tr = s.transform; res = abs(tr.a)
    with rasterio.open(asc) as s:
        z = s.read(1, masked=True).astype(float).filled(np.nan)
    if z.shape != a.shape:
        return False, 0
    vm = features.rasterize([(veglinje.buffer(res / 2), 1)], out_shape=a.shape, transform=tr, fill=0, all_touched=True).astype(bool)
    if not vm.any():
        return False, 0
    dist, idx = ndimage.distance_transform_edt(~vm, return_indices=True, sampling=res)
    celler = (a > terskel) & (dist >= avstand) & (z < z[idx[0], idx[1]])
    return bool(celler.any()), int(celler.sum())


def utlop_lengde(pft_tif, asc, geom, terskel):
    """Horisontal avstand [m] i luftlinje fra løsneområdets høyeste celle til fjerneste celle med pft > terskel.
    Tilnærming til projisert reiselengde (lengden langs løpet er litt større)."""
    with rasterio.open(pft_tif) as s:
        a = s.read(1); tr = s.transform
    with rasterio.open(asc) as s:
        z = s.read(1, masked=True).astype(float).filled(np.nan)
    if z.shape != a.shape:
        return np.nan
    m = features.geometry_mask([geom], a.shape, tr, invert=True, all_touched=True) & np.isfinite(z)
    if not m.any() or not (a > terskel).any():
        return np.nan
    r0, c0 = np.unravel_index(np.argmax(np.where(m, z, -np.inf)), z.shape)
    rr, cc = np.nonzero(a > terskel)
    return round(float(np.hypot((rr - r0) * tr.e, (cc - c0) * tr.a).max()), 1)


def storrelsematrise(res, sc, vs):
    """Modus C: status per løp og størrelse (UL utelukket, NIV når ikke veg, NV når veg, OV går over veg) og størrelse
    per kriterium (Fischer et al. 2026): dimensjon = input A (ingen medrivning, avsetning = løsnevolum), utløp fra utlop_m,
    destruktiv fra maks trykk på vegen. Størrelse som maks av de tre."""
    sc = sc.copy()
    ul = sc[sc["utelukket"]][["lid", "scenario", "storrelse", "a_max"]].copy()
    ul["status"] = "UL"
    if len(res):
        res = res.merge(sc[["lid", "scenario", "storrelse", "a_max"]], on=["lid", "scenario"], how="left")
        res["status"] = np.where(~res["naar_veg"], "NIV", np.where(res["ov_veg"], "OV", "NV"))
        res["A_utlop"] = [round(D0.storrelse_fra_utlop(v), 2) for v in res["utlop_m"]]
        res["A_trykk_veg"] = np.round(D0.storrelse_fra_trykk(res["maks_ppr_veg"]), 2)
        res["A_trykk_felt"] = np.round(D0.storrelse_fra_trykk(res["maks_ppr_felt_kpa"]), 2)
        res["A_maks"] = res[["storrelse", "A_utlop", "A_trykk_felt"]].max(axis=1)
    return pd.concat([res, ul], ignore_index=True) if len(ul) else res


def _en(o, sim, vp, veglinje, vs, ut):
    t = time.time()
    ferdig = {k: o["mappe"] / f"{k}.tif" for k in ("pft", "ppr", "pfv")}
    if all(f.exists() for f in ferdig.values()):  # gjenbruk (gjør avbrutte jobber gjenopptakbare)
        res = ferdig
    else:
        if o["mappe"].exists():
            shutil.rmtree(o["mappe"])
        res = com1dfa(o["asc"], o["geom"], o["d0"], o["mappe"], sim)
    vsj, over = vegsjekk(res, vp, veglinje, vs)
    vsj["z_min_pft"] = z_min_fotavtrykk(res["pft"], o["asc"], vs["pft_terskel"])
    if o.get("storrelse"):  # modus C
        vsj["ov_veg"], vsj["ov_celler"] = over_veg(res["pft"], o["asc"], veglinje, vs["pft_terskel"], vs.get("ov_avstand_m", 20))
        vsj["utlop_m"] = utlop_lengde(res["pft"], o["asc"], o["geom"], vs["pft_terskel"])
        with rasterio.open(res["ppr"]) as sp:
            pp = sp.read(1)
        vsj["maks_ppr_felt_kpa"] = round(float(np.nanmax(pp)), 2) if np.isfinite(pp).any() and np.nanmax(pp) > 0 else 0.0
    x = dict(lid=o["lid"], scenario=o["scenario"], **({"medlem": o["medlem"]} if "medlem" in o else {}),
             d0=round(o["d0"], 3), areal_m2=round(o["geom"].area), volum_m3=round(o["geom"].area * o["d0"] / np.cos(np.radians(o.get("helning", 0.0)))),  # d0 normalt, areal horisontalt
             sek=round(time.time() - t), **vsj,
             pft_tif=str(res["pft"].relative_to(ut)), ppr_tif=str(res["ppr"].relative_to(ut)))
    return x, over


def _parallelt(oppg, sim, vp, veglinje, vs, ut):
    """Kjører uavhengige com1DFA-simuleringer parallelt (én prosess per simulering)."""
    import os
    from concurrent.futures import ProcessPoolExecutor
    n = int(sim.get("parallell") or os.cpu_count() or 1)
    if n <= 1 or len(oppg) <= 1:
        return [_en(o, sim, vp, veglinje, vs, ut) for o in oppg]
    with ProcessPoolExecutor(n) as ex:
        fs = [ex.submit(_en, o, sim, vp, veglinje, vs, ut) for o in oppg]
        out = []
        for i, f in enumerate(fs, 1):
            out.append(f.result()); log.info("Ferdig %d/%d", i, len(fs))
        return out


# ---------- hovedløp ----------
def kjor(jobbfil, utmappe, maks_kjoringer=None):
    j = J.les(jobbfil); ut = pathlib.Path(utmappe); ut.mkdir(parents=True, exist_ok=True)
    arb = ut / "arbeid"; arb.mkdir(exist_ok=True); t0 = time.time()
    sim = j["simulering"]; vs = j["vegsjekk"]
    omr = J.omrade(j)
    if j["losne"]["kilde"] == "respons" and j["losne"].get("respons_id"):
        # valgte Respons-løsneområder: området utvides til å dekke dem (+200 m)
        valgt, _ = J.respons_polygoner(j, omr if omr is not None else box(0, 0, 1, 1))
        dekk = box(*valgt.total_bounds).buffer(200, join_style=2)
        omr = dekk if omr is None else omr.union(dekk)
        from shapely.geometry import mapping
        j["omrade"] = mapping(gpd.GeoSeries([omr], crs=25833).to_crs(4326).iloc[0]); j["omrade_crs"] = "EPSG:4326"
    bnd = box(*omr.bounds).buffer(sim["buffer_m"]).bounds
    log.info("Henter DTM og veg")
    dtm1 = data.dtm(bnd, str(arb / f"dtm_{sim['dtm_res']:g}m.tif"), res=sim["dtm_res"])
    dtm5 = str(arb / f"dtm_{sim['celle']:g}m.tif")
    if sim["dtm_res"] != sim["celle"] and not pathlib.Path(dtm5).exists():
        data.blokkmiddel(dtm1, dtm5, sim["celle"])
    elif sim["dtm_res"] == sim["celle"]:
        dtm5 = dtm1
    veg = data.veg(bnd)
    kat = tuple(vs.get("vegkategorier", ["E", "R", "F", "K"]))
    veg = veg[veg.vegref.fillna("").str[:1].isin(kat)].reset_index(drop=True)
    from shapely.ops import unary_union
    veglinje = unary_union(veg.geometry) if len(veg) else None
    veg.to_file(ut / "veg.geojson", driver="GeoJSON")
    vp = vegpunkter(veg)
    g, lop = losneomrader(j, omr, dtm5, dtm1)
    g.to_file(ut / "losneomrader.geojson", driver="GeoJSON")
    if len(lop):
        lop[["kilde_id", "objectid", "navn", "zmax", "zmin", "geometry"]].to_file(ut / "skredlop.geojson", driver="GeoJSON")
    sc, info, boot = scenarioer(j, g, arb)
    sc.to_csv(ut / "scenarioer.csv", index=False, encoding="utf-8-sig", sep=";")
    oppg = []
    sim_sc = sc[~sc["utelukket"]] if "utelukket" in sc.columns else sc
    for r in list(sim_sc.itertuples(index=False))[:maks_kjoringer]:
        hel = g.loc[g.lid == r.lid, "geometry"].iloc[0]
        geom = hesselbach_geom(hel, r.maal_areal_m2, dtm5) if j["scenario"]["modus"] == "hesselbach" else hel
        asc = arb / f"dem_{r.lid}.asc"
        if not asc.exists():
            dem_utsnitt(dtm5, hel, sim["buffer_m"], asc)
        oppg.append(dict(lid=r.lid, scenario=r.scenario, d0=float(r.d0), geom=geom, asc=asc,
                         storrelse=int(r.storrelse) if hasattr(r, "storrelse") else None,
                         helning=float(g.loc[g.lid == r.lid, "helning"].iloc[0]),
                         mappe=arb / "sim" / f"{r.lid}_{r.scenario}"))
    rader = [x for x, _ in _parallelt(oppg, sim, vp, veglinje, vs, ut)]
    resultat = pd.DataFrame(rader)
    if j["scenario"]["modus"] == "hesselbach":
        resultat = storrelsematrise(resultat, sc, j["vegsjekk"])
    resultat = sammenlign_skredlop(g, lop, resultat, dtm5)
    resultat.to_csv(ut / "resultat.csv", index=False, encoding="utf-8-sig", sep=";")
    # ensemble for baner nær eller over veg
    ens = []
    e = j["ensemble"]
    if e["pa"] and len(resultat) and j["scenario"]["modus"] in ("eva", "direkte"):
        aktuelle = resultat[(resultat.naar_veg) | (resultat.avstand_veg_m <= e["naer_veg_m"])]
        for r in aktuelle.itertuples(index=False):
            if j["scenario"]["modus"] == "eva":
                ford = boot[(r.lid, r.scenario)]
            else:  # direkte: ±20 % jevn fordeling (antakelse)
                ford = np.random.default_rng(e["seed"]).uniform(0.8 * r.d0, 1.2 * r.d0, 1000)
            geom = g.loc[g.lid == r.lid, "geometry"].iloc[0]
            asc = arb / f"dem_{r.lid}.asc"
            if not asc.exists():
                dem_utsnitt(dtm5, geom, sim["buffer_m"], asc)
            hel_psi = float(g.loc[g.lid == r.lid, "helning"].iloc[0])
            oe = [dict(lid=r.lid, scenario=r.scenario, d0=float(dk), geom=geom, asc=asc, medlem=k, helning=hel_psi,
                       mappe=arb / "ens" / f"{r.lid}_{r.scenario}_m{k:02d}")
                  for k, dk in enumerate(D0.lhs(ford, e["medlemmer"], e["seed"]), 1)]
            treff = np.zeros(len(vp))
            for x, over in _parallelt(oe, sim, vp, veglinje, vs, ut):
                treff += over; ens.append(x)
            vp[f"andel_{r.lid}_{r.scenario}"] = treff / e["medlemmer"]
    ensemble = pd.DataFrame(ens)
    resultat.to_csv(ut / "resultat.csv", index=False, encoding="utf-8-sig", sep=";")
    if len(ensemble):
        ensemble.to_csv(ut / "ensemble.csv", index=False, encoding="utf-8-sig", sep=";")
        vp.to_csv(ut / "vegpunkter_ensemble.csv", index=False, encoding="utf-8-sig", sep=";")
    meta = dict(jobb=j, klima=info, sekunder=round(time.time() - t0), antall_kjoringer=int((resultat["status"] != "UL").sum() if "status" in resultat.columns else len(resultat)) + len(ensemble),
                avaframe=_versjon(), forbehold=FORBEHOLD)
    json.dump(meta, open(ut / "meta.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1, default=str)
    return ut


def _versjon():
    try:
        import importlib.metadata as m; return m.version("avaframe")
    except Exception:
        return "ukjent"


FORBEHOLD = [
    "Resultatene er scenarioer, ikke skredsannsynlighet. T gjelder lasten (3-døgns nysnø), ikke skred ved vegen.",
    "com1DFA-parametre (friksjon samosAT/samosATAuto) er kalibrert i Alpene, ikke for norske forhold.",
    "Salm-gradient og f(ψ) følger sveitsisk praksis og er ikke kalibrert for Norge.",
    "Returnivå for T ≥ 300 år er ekstrapolert fra ca. 65 år seNorge-data.",
    "Andel ensemblemedlemmer som når vegen beskriver input-usikkerhet gitt scenario, ikke en sannsynlighet.",
    "Våtsnøskred, sørpeskred og pulverskred dekkes ikke av lastkoblingen (og pulverskred ikke av com1DFA).",
]
