#!/usr/bin/env python3
"""Lager frittstående HTML-rapport (rapport.html) fra en resultatmappe: kart per scenario, vegsjekk, tabeller.
  python lag_rapport.py resultat/"""
import sys, json, pathlib, html, re
import numpy as np, pandas as pd, geopandas as gpd, rasterio
from rasterio import features
from shapely.geometry import shape

ut = pathlib.Path(sys.argv[1])
meta = json.load(open(ut / "meta.json", encoding="utf-8"))
j = meta["jobb"]; vs = j["vegsjekk"]
res = pd.read_csv(ut / "resultat.csv", sep=";", encoding="utf-8-sig")
ens = pd.read_csv(ut / "ensemble.csv", sep=";", encoding="utf-8-sig") if (ut / "ensemble.csv").exists() else pd.DataFrame()
los = gpd.read_file(ut / "losneomrader.geojson")
veg = gpd.read_file(ut / "veg.geojson")
lop = gpd.read_file(ut / "skredlop.geojson") if (ut / "skredlop.geojson").exists() else gpd.GeoDataFrame(geometry=[], crs=25833)

KLASSER = [("pft", vs["pft_terskel"], f"pft > {vs['pft_terskel']} m")] + [("ppr", k, f"ppr ≥ {k} kPa") for k in vs["trykk_kpa"]]


def vektoriser(tif, terskel):
    with rasterio.open(ut / tif) as s:
        a = s.read(1); tr = s.transform
    m = (a > terskel) if terskel == vs["pft_terskel"] and "pft" in tif else (a >= terskel)
    geoms = [shape(p) for p, v in features.shapes(m.astype("uint8"), mask=m, transform=tr) if v == 1]
    return geoms


res_ul = res[res["status"] == "UL"] if "status" in res.columns else res.iloc[0:0]  # modus C: UL-rader er ikke simulert
res_all = res
res = res[res["status"] != "UL"].copy() if "status" in res.columns else res
lag = {}
for sc, grp in res.groupby("scenario", sort=False):
    lag[sc] = {}
    for typ, terskel, navn in KLASSER:
        geoms = []
        for r in grp.itertuples():
            if pd.isna(getattr(r, "pft_tif", np.nan)):
                continue
            geoms += vektoriser(getattr(r, f"{typ}_tif"), terskel)
        if geoms:
            from shapely.ops import unary_union
            u = unary_union([x.buffer(0) for x in geoms]).simplify(4)
            g = gpd.GeoSeries([u], crs=25833).to_crs(4326)
            lag[sc][navn] = json.loads(re.sub(r"(\d+\.\d{5})\d+", r"\1", gpd.GeoDataFrame(geometry=g).to_json()))

L = lambda g: json.loads(re.sub(r"(\d+\.\d{5})\d+", r"\1", g.to_crs(4326).to_json())) if len(g) else {"type": "FeatureCollection", "features": []}
los4 = L(los[[c for c in ["lid", "kilde_id", "objectid", "areal_m2", "z_middel", "helning", "d0_polygon", "geometry"] if c in los.columns]])
lop4 = L(lop)
if "kilde_id" in los.columns:  # vis kilde-ID (Respons/SVV) i tabellen
    res = res.merge(los[["lid", "objectid"]].astype(str), on="lid", how="left")
veg4 = L(veg)
omr = j["omrade"]

# tabeller
oppsum = res.groupby("scenario", sort=False).agg(kjoringer=("lid", "size"), naar_veg=("naar_veg", "sum"),
                                                 veg_m=("veg_m", "sum"), maks_ppr=("maks_ppr_veg", "max"),
                                                 **{f"m{k}": (f"veg_m_over_{k}kPa", "sum") for k in vs["trykk_kpa"]}).reset_index()


def tabell(df, kol):
    h = "<table><thead><tr>" + "".join(f"<th>{html.escape(n)}</th>" for _, n in kol) + "</tr></thead><tbody>"
    for r in df.itertuples(index=False):
        d = r._asdict()
        h += "<tr>" + "".join(f"<td>{_fmt(d[k])}</td>" for k, _ in kol) + "</tr>"
    return h + "</tbody></table>"


def _fmt(v):
    if isinstance(v, (bool, np.bool_)):
        return "ja" if v else "nei"
    if isinstance(v, float):
        return "–" if np.isnan(v) else (f"{v:.0f}" if abs(v) >= 100 else f"{v:.2f}")
    return html.escape(str(v))


t1 = tabell(oppsum, [("scenario", "Scenario"), ("kjoringer", "Løsneområder"), ("naar_veg", "Når vegen"),
                     ("veg_m", "Vegmeter pft"), ("maks_ppr", "Maks trykk veg [kPa]")] +
            [(f"m{k}", f"Vegmeter ≥ {k} kPa") for k in vs["trykk_kpa"]])
t2 = tabell(res, [("lid", "Løsneområde"), ("scenario", "Scenario"), ("d0", "d₀ [m]"), ("areal_m2", "Areal [m²]"),
                  ("volum_m3", "Volum [m³]"), ("naar_veg", "Når vegen"), ("veg_m", "Vegmeter"),
                  ("maks_pft_veg", "Maks pft veg [m]"), ("maks_ppr_veg", "Maks ppr veg [kPa]"), ("avstand_veg_m", "Avstand til veg [m]")]
            + ([("objectid", "OBJECTID")] if "objectid" in res.columns else [])
            + ([("z_min_pft", "Laveste z pft [moh]")] if "z_min_pft" in res.columns else []))
t_mat = ""
if "status" in res.columns:
    mat = res_all.pivot_table(index="lid", columns="storrelse", values="status", aggfunc="first").reset_index()
    mat.columns = ["lid"] + [f"A{int(c)}" for c in mat.columns[1:]]
    am = res_all.groupby("lid")["a_max"].first().reset_index()
    mat = mat.merge(am, on="lid")
    t_mat = ("<h2>Størrelsesmatrise per løsneområde</h2><p class='mute'>UL: løsneområdet kan ikke gi størrelsen (areal × "
             f"{j['scenario']['hesselbach_dybde']:g} m < løsnevolum 20·5<sup>A</sup>). NIV: når ikke vegen. NV: når vegen. "
             "OV: går over vegen (pft over terskel ≥ " f"{vs.get('ov_avstand_m', 20)} m nedenfor vegen). "
             "Størrelse A etter Fischer et al. (ISSW 2026). Modellert, ikke observert.</p>"
             + tabell(mat, [("lid", "Løsneområde"), ("a_max", "A_max")] + [(f"A{a}", f"A = {a}") for a in range(1, 6) if f"A{a}" in mat.columns])
             + "<p class='mute'>Modellerte parametre på vegen (maks over vegpunkter) og størrelse per kriterium:</p>"
             + tabell(res[res.status != "UL"], [("lid", "Løsneområde"), ("scenario", "Størrelse"), ("status", "Status"),
                      ("maks_pft_veg", "Maks pft veg [m]"), ("maks_pfv_veg", "Maks hastighet veg [m/s]"),
                      ("maks_ppr_veg", "Maks ppr veg [kPa]"), ("veg_m", "Vegmeter"), ("utlop_m", "Utløp [m]"),
                      ("A_utlop", "A utløp"), ("A_trykk_veg", "A trykk veg"), ("A_trykk_felt", "A trykk felt"), ("A_maks", "A maks")]))
t_lop = ""
if "dz_utlop_m" in res.columns:
    t_lop = ("<h2>Sammenligning med Respons-skredløp</h2><p class='mute'>Nærmeste skredløp innen 200 m fra løsneområdet. "
             "Δz = laveste terrenghøyde med pft over terskel − ZMIN i Respons. Negativ Δz: simuleringen går lenger ned enn skredløpet.</p>"
             + tabell(res[res.skredlop_id.notna()], [("lid", "Løsneområde"), ("scenario", "Scenario"), ("d0", "d₀ [m]"),
                      ("skredlop_navn", "Skredløp"), ("skredlop_zmin", "ZMIN Respons [moh]"), ("z_min_pft", "Laveste z simulert [moh]"),
                      ("dz_utlop_m", "Δz [m]")]))
t3 = ""
if len(ens):
    e = ens.groupby(["lid", "scenario"], sort=False).agg(medlemmer=("medlem", "size"), d0_min=("d0", "min"), d0_maks=("d0", "max"),
                                                       andel_veg=("naar_veg", "mean"), maks_ppr=("maks_ppr_veg", "max")).reset_index()
    t3 = "<h2>Ensemble (baner nær eller over veg)</h2><p class='mute'>Andel medlemmer som når vegen beskriver usikkerhet i d₀ gitt scenario. Det er ikke en sannsynlighet for skred ved vegen.</p>" + \
         tabell(e, [("lid", "Løsneområde"), ("scenario", "Scenario"), ("medlemmer", "Medlemmer"), ("d0_min", "d₀ min [m]"),
                    ("d0_maks", "d₀ maks [m]"), ("andel_veg", "Andel når veg"), ("maks_ppr", "Maks ppr veg [kPa]")])

k = meta.get("klima") or {}
klima = ""
if k:
    rows = "".join(f"<tr><td>{int(r['T'])}</td><td>{r['gumbel']*100:.0f}</td><td>{r['gev_lav']*100:.0f}–{r['gev_hoy']*100:.0f}</td></tr>" for r in k["eva"])
    klima = (f"<h2>Ekstremverdier 3-døgns nysnø</h2><p class='mute'>seNorge-celle {k['klimapunkt'][0]:.0f}, {k['klimapunkt'][1]:.0f} (EPSG:25833), "
             f"{k['z_ref']} moh, hydrologiske år {k['ar'][0]}–{k['ar'][1]} (n = {k['n_ar']}). Gumbel (MLE), GEV ξ = 0,028–0,062. "
             f"d₀ = (ΔHS₃ + {j['scenario']['grad_m_per_100m']} m·Δz/100 m) · f(ψ), Salm et al. (1990).</p>"
             f"<table><thead><tr><th>T [år]</th><th>ΔHS₃ Gumbel [cm]</th><th>GEV [cm]</th></tr></thead><tbody>{rows}</tbody></table>")

forb = "".join(f"<li>{html.escape(f)}</li>" for f in meta["forbehold"])
modus = {"eva": "A – ekstremverdi + Salm", "direkte": "B – direkte d₀", "hesselbach": "C – størrelsesmatrise (Hesselbach/Fischer, løsnevolum 20·5^A, dybde 1 m)"}[j["scenario"]["modus"]]
data = json.dumps(dict(lag=lag, los=los4, veg=veg4, omr=omr, lop=lop4), ensure_ascii=False)

side = f"""<!doctype html><html lang="no"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>AvaFrame veg – {html.escape(j['navn'])}</title>
<link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/leaflet@1.9.4/dist/leaflet.css">
<script src="https://cdn.jsdelivr.net/npm/leaflet@1.9.4/dist/leaflet.js"></script>
<style>
:root{{--bg:#fff;--ink:#1d2329;--mute:#5b6670;--line:#d9dcdf;--acc:#1f5f8b}}
@media (prefers-color-scheme:dark){{:root:not([data-theme="light"]){{--bg:#16191c;--ink:#e6e8ea;--mute:#9aa4ad;--line:#343a40;--acc:#6fb0dd}}}}
:root[data-theme="dark"]{{--bg:#16191c;--ink:#e6e8ea;--mute:#9aa4ad;--line:#343a40;--acc:#6fb0dd}}
body{{margin:0 auto;max-width:1100px;padding:16px;font:14px/1.45 system-ui,Segoe UI,Arial,sans-serif;background:var(--bg);color:var(--ink)}}
h1{{font-size:20px;margin:0 0 4px}}h2{{font-size:15px;margin:22px 0 6px}}.mute{{color:var(--mute);font-size:12.5px}}
#map{{height:520px;border:1px solid var(--line)}}
table{{border-collapse:collapse;width:100%;font-size:12.5px;margin:6px 0}}th,td{{border-bottom:1px solid var(--line);padding:4px 6px;text-align:right}}
th:first-child,td:first-child,th:nth-child(2),td:nth-child(2){{text-align:left}}.tw{{overflow-x:auto}}
.knapper button{{margin:0 6px 6px 0;padding:5px 10px;border:1px solid var(--acc);background:transparent;color:var(--acc);border-radius:4px;cursor:pointer}}
.knapper button.aktiv{{background:var(--acc);color:#fff}}
</style></head><body>
<h1>AvaFrame veg – {html.escape(j['navn'])}</h1>
<div class="mute">Scenario: {modus}. Løsneområder: {html.escape(j['losne']['kilde'])}. com1DFA ({html.escape(str(meta['avaframe']))}), {j['simulering']['celle']} m celle, friksjon {html.escape(j['simulering']['friksjon'])}, tEnd {j['simulering']['tend']} s. {meta['antall_kjoringer']} kjøringer, {meta['sekunder']/60:.0f} min.</div>
<h2>Kart per scenario</h2>
<div class="knapper" id="knapper"></div>
<div id="map"></div>
<div class="mute">Magenta: løsneområder. Svart: veg (NVDB). Rød stiplet: skredløp fra Respons. Blått: strømningshøyde over terskel; gult/oransje/rødt: trykk ≥ {', '.join(map(str, vs['trykk_kpa']))} kPa.</div>
<h2>Oppsummering per scenario</h2><div class="tw">{t1}</div>
{klima}
<h2>Per løsneområde og scenario</h2><div class="tw">{t2}</div>
{t_lop}
{t3}
<h2>Forbehold</h2><ul class="mute">{forb}</ul>
<script>
const D={data};
const map=L.map('map');
L.tileLayer('https://cache.kartverket.no/v1/wmts/1.0.0/topo/default/webmercator/{{z}}/{{y}}/{{x}}.png',{{maxZoom:18,attribution:'© Kartverket'}}).addTo(map);
L.control.scale({{imperial:false}}).addTo(map);
const omr=L.geoJSON(D.omr,{{style:{{color:'#555',weight:1,dashArray:'4 4',fill:false}}}}).addTo(map);
map.fitBounds(omr.getBounds());
const farger=['#2b7bba','#f2c14e','#e8833a','#c0392b'];
let aktive=[];
function vis(sc){{aktive.forEach(l=>map.removeLayer(l));aktive=[];
 Object.entries(D.lag[sc]||{{}}).forEach(([n,g],i)=>{{aktive.push(L.geoJSON(g,{{style:{{color:farger[i%4],weight:0,fillOpacity:i?0.55:0.35}}}}).bindTooltip(n).addTo(map))}});
 aktive.push(L.geoJSON(D.los,{{style:{{color:'#b5179e',weight:1.2,fillOpacity:.1}},onEachFeature:(f,l)=>l.bindTooltip(`${{f.properties.lid}}${{f.properties.objectid?' (OBJECTID '+f.properties.objectid+')':''}}: ${{f.properties.areal_m2}} m², ${{f.properties.z_middel}} moh, ${{f.properties.helning}}°`)}}).addTo(map));
 aktive.push(L.geoJSON(D.veg,{{style:{{color:'#000',weight:3}}}}).addTo(map));
 aktive.push(L.geoJSON(D.lop,{{style:{{color:'#d00',weight:2,dashArray:'6 4'}},onEachFeature:(f,l)=>l.bindTooltip(`Skredløp ${{f.properties.navn||''}} (ZMIN ${{f.properties.zmin??'–'}} moh)`)}}).addTo(map));
 document.querySelectorAll('#knapper button').forEach(b=>b.classList.toggle('aktiv',b.dataset.sc===sc))}}
Object.keys(D.lag).forEach(sc=>{{const b=document.createElement('button');b.textContent=sc;b.dataset.sc=sc;b.onclick=()=>vis(sc);document.getElementById('knapper').appendChild(b)}});
vis(Object.keys(D.lag)[0]);
</script></body></html>"""
(ut / "rapport.html").write_text(side, encoding="utf-8")
print("Rapport:", ut / "rapport.html")
