# AvaFrame veg

Verktøyet kjører AvaFrame com1DFA-scenarioer for snøskred mot veg. Du tegner et område i kartet, og verktøyet henter selv DTM, NVDB-veg og løsneområder. Deretter regner det bruddhøyde d₀ per scenario, simulerer hvert løsneområde, sjekker om skredet krysser veglinja og lager en frittstående HTML-rapport.

Koordinater: EPSG:25833. Bare verktøykode ligger her. Interne data, som Respons-polygoner og studentpakken, skal ikke inn i dette offentlige repoet.

## Bruk uten installasjon (jobbmaskin)
1. Åpne `kartside/avaframe_veg_jobb.html` med dobbeltklikk, eller via GitHub Pages.
2. Tegn området, velg kilde til løsneområder og scenario, og last ned `jobb_<navn>.json`.
3. På github.com: gå til mappa `jobber/`, velg «Add file → Upload files», legg inn jobbfila og velg «Commit».
4. GitHub Actions kjører jobben. Det tar fra minutter til noen timer, avhengig av antall løsneområder og om ensemble er slått på.
5. Rapporten havner i `resultater/<navn>/rapport.html` og listes på forsiden (GitHub Pages). GeoTIFF-ene (pft, ppr, pfv) ligger som artefakt under kjøringen i fanen Actions, og blir liggende i 30 dager.

## Bruk på privatmaskin
```
pip install -r requirements.txt
python kjor_jobb.py jobb.json resultater/navn      # --maks 3 for en rask test
python lag_rapport.py resultater/navn
```
Respons- og andre interne polygoner kjøres bare her.

## DTM-nedlasting (eget verktøy)
```
python hent_dtm.py --polygon omrade.geojson --buffer 500 --res 1 --ut dtm.tif --celle 5
python hent_dtm.py --bbox 157752 6872806 160240 6875203 --res 1 --ut dtm.tif
```
Kilde: Kartverket DTM (`wcs.geonorge.no`, `nhm_dtm_topo_25833`), NLOD. Store områder hentes i fliser og settes sammen.

## Kilder til løsneområder
| Kilde | Beskrivelse |
|---|---|
| `nve` | NVE aktsomhetskart snøskred S2, løsneområder med eller uten skogeffekt. NVEs egen d₀ og V₀ følger med til sammenligning. |
| `tegn` | Løsneområder tegnet direkte i kartsiden (velg «løsneområde» i tegneverktøyet). Lagres som `egne` i jobbfila. |
| `egne` | GeoJSON lastet opp i kartsiden. Feltet `thickness` brukes som d₀ i modus B. |
| `svv` | SVVs digitaliserte løsneområder (`data/svv_losneomrader.csv`, 2000 polygoner, DTM10-basert, WKT i EPSG:4326), filtrert på simuleringsområdet og skredtype (`svv_typer`, standard tørre flak- og løssnøskred). **Dekningen er delvis**: eksporten er trolig avkortet ved 2000 rader, og mange områder mangler. Kolonnene med brukernavn og fritekstkommentarer er fjernet fra den offentlige kopien. Leses med samme leser som `respons`, så d₀ fra kilden er VOLUM/areal · cos ψ (se modus B). |
| `respons` | Interne Respons-løsneområder, eksportert som CSV eller zip (CSV, shapefil, GeoPackage, GeoJSON eller FileGDB inni). Skredløp (linjer) i samme eksport leses også og brukes til sammenligning. Kartsiden leser fila lokalt i nettleseren, viser polygonene og lar deg velge løsneområder per ID. Jobbfila får bare `respons_sti` (sti på maskinen som kjører) og `respons_id` (ID_LOSNEOMRADE eller OBJECTID). Uten tegnet område lages området rundt de valgte (+200 m). Jobben avvises i GitHub Actions. Se også `python respons_liste.py fil.csv` for ID-er og d₀. |
| `pra` | Veitinger et al. (2016) fra 2 m DTM (`avaveg/pra_veitinger.py`, `pra_polygons.py`): helning, vindle og ruhet med fuzzy AND, hysterese 0,8/0,6, oppdeling etter skredløp og tak på 20 000 m². Parametre i jobbfila: `hs`, `vind` (N, NØ … eller `alle`), `vind_tol`, `params` (`paper` eller `code`). Standard-/artikkelparametre er kalibrert i Alpene. |

## Scenariomoduser (d₀)
- **A – eva:** årsmaks av 3-døgns nysnø (seNorge `sdfsw3d`) i nærmeste landcelle til det arealvektede sentrum av løsneområdene. Ekstremverdiene beregnes med Gumbel (MLE) og GEV med fast ξ = 0,028–0,062, samme metode som `klima.py`. Returnivået for T = 10, 30, 100, 300 og 1000 år regnes om med Salm et al. (1990): d₀ = (ΔHS₃ + 0,05 m · Δz/100 m) · f(ψ), der f(ψ) = 0,291 / (sin ψ − 0,202 cos ψ), ψ er middelhelningen og z er middelhøyden til løsneområdet. d₀ er tykkelse normalt på terrenget (relTh i com1DFA), så det skal ikke multipliseres med cos ψ i tillegg.
- **B – direkte:** d₀ settes for alle løsneområder eller per løsneområde. Med `d0_fra_losneomrade` brukes d₀ fra kilden der den finnes: for Respons og SVV er det VOLUM_M3_FLAKSKRED / horisontalt areal · cos ψ. VOLUM er i eksporten horisontalt areal × maks 3-døgns nysnø (`MAKS_3DOGNSNONEDBOR_CM`), så VOLUM/areal er vertikal snøhøyde, og cos ψ gjør den om til tykkelse normalt på terrenget. ψ er `GJENNOMSNITTSHELNING`, ellers DTM-helning.
- **C – hesselbach (størrelsesmatrise):** Hesselbach et al. (ISSW 2026) med størrelsesskalaen til Fischer et al. (ISSW 2026, doi 10.15788/1790098722). Løsnevolum V_O(A) = 20·5^A m³ (100, 500, 2 500, 12 500, 62 500 for A = 1–5), dybde fast 1 m (`hesselbach_dybde`, forenkling for å gjøre areal om til volum), så målarealet er V_O/dybde. Den høyeste delen av løsneområdet brukes. Løpsstørrelse A_max er største A der areal × dybde ≥ V_O(A); større A settes til **UL** (utelukket) uten simulering. For hver A ≤ A_max kjøres com1DFA med d₀ = dybde, og statusen settes til **NIV** (når ikke vegen: pft ≤ terskel på alle vegpunkter), **NV** (når vegen) eller **OV** (går over vegen: celler med pft > terskel ≥ `vegsjekk.ov_avstand_m` m nedenfor vegen). Rapportert på vegen: maks pft, hastighet og trykk, vegmeter. Størrelse per kriterium: utløp (luftlinje fra løsneområdets høyeste celle til fjerneste celle med pft > terskel, invers av s(A)), destruktiv (maks trykk, A = 2·log₁₀P − 0,5; på vegen og i hele feltet) og dimensjon (= input A, ingen medrivning). Skalaen i selve tabellen bruker avrundede verdier (20/50/200/500 kPa), formelen gir 17,8/56/178/562 kPa. `A_maks` er maks over kriteriene (Fischers forslag, ikke vedtatt). Modusen gir ingen sannsynlighet og ingen K/M/L-oppdeling. Modellert, ikke validert mot observerte skred.

## Respons-eksport: format og kontroll
- Respons-CSV har WKT i kolonnen `geometry` i lon/lat (EPSG:4326), selv om `COORDSYS` sier ETRS89.UTM-33N. Koordinatsystemet bestemmes derfor av koordinatverdiene, og alt regnes om til EPSG:25833.
- Shapefiler korter feltnavn til 10 tegn (`ID_LOSNEOMRADE` → `ID_LOSNEOM`, `GJENNOMSNITTSHELNING` → `GJENNOMS_1`). Leseren finner feltene på prefiks og verdiområde.
- Zip pakkes ut i en ny, tom midlertidig mappe. Stier ut av mappa avvises.
- Resultatet får `z_min_pft` (laveste terrenghøyde med pft over terskel). For Respons knyttes hvert løsneområde til nærmeste skredløp innen 200 m, og rapporten viser Δz = z_min_pft − ZMIN.
- Testene (`tests/test_respons.py`) bruker bare syntetiske data.

## Vegsjekk og ensemble
- **Vegsjekk:** Skredet regnes å nå vegen når strømningshøyden (pft) er over 0,05 m på veglinja (NVDB, kategori E, R, F og K, med punkt hver 1 m). Verktøyet rapporterer vegmeter, maks trykk og vegmeter med trykk på minst 1, 10 og 30 kPa.
- **Ensemble:** kjøres bare for baner som når vegen eller kommer nærmere enn 50 m. Det brukes 10 medlemmer (Latin hypercube):
  - I modus A trekkes d₀ fra en bootstrap-fordeling av Gumbel-returnivået.
  - I modus B brukes ±20 % jevn fordeling. Det er en antakelse.
  - Andelen medlemmer som når vegen viser usikkerheten i input. Det er ikke en sannsynlighet.

## Forbehold
- Resultatene er scenarioer, ikke skredsannsynlighet. T gjelder lasten (nysnø), ikke skred ved vegen. N200 tabell 1.7-1 er en egen vurdering.
- Friksjonsparametrene i com1DFA (samosAT/samosATAuto) og Salm-parametrene er kalibrert i Alpene.
- Returnivå for T på 300 år eller mer er ekstrapolert fra omtrent 65 år med seNorge-data.
- Lastkoblingen dekker ikke våtsnø-, sørpe- og pulverskred. com1DFA dekker heller ikke pulverskred.

## Filer
`avaveg/data.py` (datahenting), `avaveg/d0.py` (ekstremverdianalyse, Salm, Hesselbach og Latin hypercube), `avaveg/kjor.py` (kjøremotor), `avaveg/jobb.py` (jobbformat og standardverdier), `avaveg/respons.py` (Respons-/SVV-leser), `respons_liste.py` (ID-oversikt), `kartside/` (HTML), `.github/workflows/kjor.yml` (Actions).
