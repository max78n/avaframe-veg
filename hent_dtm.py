#!/usr/bin/env python3
"""Last ned Kartverket DTM (EPSG:25833) for et område.
  python hent_dtm.py --bbox 77000 6870000 80000 6873000 --res 1 --ut dtm.tif
  python hent_dtm.py --polygon omrade.geojson --buffer 500 --res 1 --ut dtm.tif [--celle 5]
--celle lager i tillegg en blokkmidlet versjon (f.eks. 5 m til com1DFA)."""
import argparse, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).parent))
import geopandas as gpd
from avaveg import data
p = argparse.ArgumentParser()
p.add_argument("--bbox", nargs=4, type=float, metavar=("XMIN", "YMIN", "XMAX", "YMAX"))
p.add_argument("--polygon", help="GeoJSON/GPKG/SHP i valgfri CRS")
p.add_argument("--buffer", type=float, default=0)
p.add_argument("--res", type=float, default=1.0)
p.add_argument("--celle", type=float, default=None)
p.add_argument("--ut", required=True)
a = p.parse_args()
if a.polygon:
    b = tuple(gpd.read_file(a.polygon).to_crs(25833).total_bounds)
elif a.bbox:
    b = tuple(a.bbox)
else:
    sys.exit("Angi --bbox eller --polygon.")
if pathlib.Path(a.ut).exists():
    sys.exit(f"{a.ut} finnes fra før.")
print("Henter", [round(v) for v in b], "buffer", a.buffer, "m, oppløsning", a.res, "m")
data.dtm(b, a.ut, res=a.res, buf=a.buffer)
if a.celle:
    u2 = a.ut.replace(".tif", f"_{a.celle:g}m.tif"); data.blokkmiddel(a.ut, u2, a.celle); print("Blokkmidlet:", u2)
print("Ferdig:", a.ut)
