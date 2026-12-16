"""Test av Respons-import med syntetiske data (ingen ekte Respons-data i repoet).
  python -m pytest tests/  eller  python tests/test_respons.py"""
import sys, pathlib, tempfile, zipfile, math
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
import numpy as np, pandas as pd, geopandas as gpd
from shapely.geometry import Polygon, LineString
from avaveg import respons as R

KOL = ["OBJECTID", "SKREDTYPE", "SKREDSTORRELSE_FLAKSSKRED", "MAKS_3DOGNSNONEDBOR_CM", "Z_MAX", "Z_MIN",
       "GJENNOMSNITT_HIMMELRETNING", "GJENNOMSNITTSHELNING", "VOLUM_M3_FLAKSKRED", "COORDSYS", "ID_LOSNEOMRADE"]


def _syntetisk():
    """To kvadratiske løsneområder (100×100 m og 150×100 m) og ett skredløp, fiktivt sted i UTM 33."""
    x0, y0 = 300000.0, 6800000.0
    p1 = Polygon([(x0, y0), (x0 + 100, y0), (x0 + 100, y0 + 100), (x0, y0 + 100)])
    p2 = Polygon([(x0 + 200, y0), (x0 + 350, y0), (x0 + 350, y0 + 100), (x0 + 200, y0 + 100)])
    lop = LineString([(x0 + 50, y0 + 50), (x0 + 50, y0 - 800)])
    hs = 120.0
    los = gpd.GeoDataFrame(dict(OBJECTID=[11, 12], SKREDTYPE=["Flakskred, tørre"] * 2, SKREDSTORRELSE_FLAKSSKRED=[3, 4],
                                MAKS_3DOGNSNONEDBOR_CM=[hs, hs], Z_MAX=[900, 920], Z_MIN=[850, 860],
                                GJENNOMSNITT_HIMMELRETNING=[np.nan, np.nan], GJENNOMSNITTSHELNING=[40, 35],
                                VOLUM_M3_FLAKSKRED=[1e4 * hs / 100, 1.5e4 * hs / 100], COORDSYS=["ETRS89.UTM-33N"] * 2,
                                ID_LOSNEOMRADE=["TESTA", "TESTB"]), geometry=[p1, p2], crs=25833)
    lopg = gpd.GeoDataFrame(dict(OBJECTID=[99], NAVNSKREDPUNKT=["Testløp"], ZMAX=[900], ZMIN=[300], ID_SKREDLOP=["LOP1"]),
                            geometry=[lop], crs=25833)
    return los, lopg


def _csv(g, sti):
    """Som Respons: WKT i lon/lat, selv om COORDSYS sier UTM, UTF-8 med BOM."""
    d = pd.DataFrame(g.drop(columns="geometry")); d.insert(0, "geometry", g.to_crs(4326).geometry.to_wkt())
    d.to_csv(sti, index=False, encoding="utf-8-sig")


def _sjekk(los, lop):
    assert len(los) == 2 and len(lop) == 1
    a = los.sort_values("objectid")
    assert list(a.kilde_id) == ["TESTA", "TESTB"], a.kilde_id
    assert np.allclose(a.geometry.area, [1e4, 1.5e4], rtol=1e-3)
    assert np.allclose(a.d0_vertikal, 1.2, atol=0.01)
    assert np.allclose(a.d0_polygon, [1.2 * math.cos(math.radians(40)), 1.2 * math.cos(math.radians(35))], atol=0.01)
    assert lop.iloc[0].zmin == 300 and lop.iloc[0].kilde_id == "LOP1"


def test_csv_og_zip():
    los, lop = _syntetisk()
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        _csv(los, d / "Løsneområder.csv"); _csv(lop, d / "Skredløp.csv")
        _sjekk(*R.les([d / "Løsneområder.csv", d / "Skredløp.csv"]))
        with zipfile.ZipFile(d / "respons.zip", "w") as z:  # zip med CSV
            z.write(d / "Løsneområder.csv", "eksport/Løsneområder.csv"); z.write(d / "Skredløp.csv", "eksport/Skredløp.csv")
        _sjekk(*R.les(d / "respons.zip"))
        # zip med shapefiler (feltnavn kortes til 10 tegn)
        (d / "shp").mkdir()
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            los.to_file(d / "shp" / "Losneomrader.shp"); lop.to_file(d / "shp" / "Skredlop.shp")
        with zipfile.ZipFile(d / "respons_shp.zip", "w") as z:
            for f in (d / "shp").iterdir():
                z.write(f, f.name)
        l2, p2 = R.les(d / "respons_shp.zip")
        _sjekk(l2, p2)
        assert len(R.velg(l2, ["TESTB"])) == 1 and len(R.velg(l2, ["11"])) == 1
        try:
            R.velg(l2, ["FINNESIKKE"]); assert False
        except ValueError:
            pass


def test_zip_sti_ut_avvises():
    with tempfile.TemporaryDirectory() as d:
        z = pathlib.Path(d) / "ond.zip"
        with zipfile.ZipFile(z, "w") as f:
            f.writestr("../ut.csv", "geometry\n")
        try:
            R.les(z); assert False
        except ValueError as e:
            assert "Ulovlig" in str(e)


if __name__ == "__main__":
    test_csv_og_zip(); test_zip_sti_ut_avvises(); print("OK")
