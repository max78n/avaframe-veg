#!/usr/bin/env python3
"""Vis løsneområder og skredløp i en Respons-eksport (csv/zip/shp/gpkg/geojson), med ID-er til jobbfila.
  python respons_liste.py Losneomrader.csv [Skredlop.csv ...] [--csv oversikt.csv]
Leses bare lokalt. Ikke legg Respons-filer eller utskrifter i det offentlige repoet."""
import argparse, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import pandas as pd
from avaveg import respons as R

p = argparse.ArgumentParser(); p.add_argument("filer", nargs="+"); p.add_argument("--csv", help="skriv oversikten til CSV")
a = p.parse_args()
los, lop = R.les(a.filer)
pd.set_option("display.width", 200); pd.set_option("display.max_columns", 20)
t = R.tabell(los) if len(los) else pd.DataFrame()
print(f"Løsneområder: {len(los)} (EPSG:25833, d0_polygon = VOLUM/areal · cos ψ, normalt på terrenget)")
if len(t):
    print(t.to_string(index=False))
print(f"\nSkredløp: {len(lop)}")
if len(lop):
    print(lop[["kilde_id", "objectid", "navn", "zmax", "zmin"]].assign(lengde_m=lop.length.round(0)).to_string(index=False))
if a.csv and len(t):
    t.to_csv(a.csv, index=False, sep=";", encoding="utf-8-sig"); print("Skrev", a.csv)
print('\nI jobbfila: "losne": {"kilde": "respons", "respons_sti": [...], "respons_id": ["<kilde_id eller objectid>", ...]}')
