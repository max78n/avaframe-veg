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
| `svv` | SVVs digitaliserte løsneområder (`data/svv_losneomrader.csv`, 2000 polygoner, DTM10-basert, WKT i EPSG:4326), filtrert på simuleringsområdet og skredtype (`svv_typer`, standard tørre flak- og løssnøskred). **Dekningen er delvis**: eksporten er trolig avkortet ved 2000 rader, og mange områder mangler. Kolonnene med brukernavn og fritekstkommentarer er fjernet fra den offentlige kopien. Ved d0-modus «direkte» brukes maks 3-døgns nysnø (`MAKS_3DOGNSNONEDBOR_CM`/100) der den finnes. |
| `respons` | Interne Respons-løsneområder. Jobbfila inneholder bare `respons_sti`, en sti til en lokal fil (shp/gpkg/geojson), og polygonene innenfor området leses lokalt. Jobben avvises i GitHub Actions. Ikke legg Respons-filer eller jobbfiler med Respons i det offentlige repoet. |
| `pra` | Veitinger et al. (2016) fra 2 m DTM (`avaveg/pra_veitinger.py`, `pra_polygons.py`): helning, vindle og ruhet med fuzzy AND, hysterese 0,8/0,6, oppdeling etter skredløp og tak på 20 000 m². Parametre i jobbfila: `hs`, `vind` (N, NØ … eller `alle`), `vind_tol`, `params` (`paper` eller `code`). Standard-/artikkelparametre er kalibrert i Alpene. |

## Scenariomoduser (d₀)
- **A – eva:** årsmaks av 3-døgns nysnø (seNorge `sdfsw3d`) i nærmeste landcelle til det arealvektede sentrum av løsneområdene. Ekstremverdiene beregnes med Gumbel (MLE) og GEV med fast ξ = 0,028–0,062, samme metode som `klima.py`. Returnivået for T = 10, 30, 100, 300 og 1000 år regnes om med Salm et al. (1990): d₀ = (ΔHS₃ + 0,05 m · Δz/100 m) · f(ψ), der f(ψ) = 0,291 / (sin ψ − 0,202 cos ψ), ψ er middelhelningen og z er middelhøyden til løsneområdet. d₀ er tykkelse normalt på terrenget (relTh i com1DFA), så det skal ikke multipliseres med cos ψ i tillegg.
- **B – direkte:** d₀ settes for alle løsneområder eller per løsneområde.
- **C – hesselbach:** Hesselbach et al. (ISSW 2026). Dybden er fast 1 m, og arealet er volum/1 m. Volumet er størrelsesordenen for EAWS-størrelse 1–5 (10²–10⁶ m³), som er en parameter. Den øverste delen av løsneområdet brukes, og hele løsneområdet setter en øvre grense. Modusen gir ingen sannsynlighet.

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
`avaveg/data.py` (datahenting), `avaveg/d0.py` (ekstremverdianalyse, Salm, Hesselbach og Latin hypercube), `avaveg/kjor.py` (kjøremotor), `avaveg/jobb.py` (jobbformat og standardverdier), `kartside/` (HTML), `.github/workflows/kjor.yml` (Actions).
