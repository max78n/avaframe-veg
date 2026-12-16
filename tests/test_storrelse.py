"""Test av Fischer-formler og størrelsesmatrise med syntetiske data.  python -m pytest tests/"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
import numpy as np, pandas as pd
from avaveg import d0 as D


def test_fischer_tabell4():
    assert [round(float(D.fischer_vo(a))) for a in range(1, 6)] == [100, 500, 2500, 12500, 62500]
    assert [round(float(D.fischer_vd(a))) for a in range(2, 6)] == [1000, 10000, 100000, 1000000]
    assert [round(D.fischer_s(a), -1) for a in (2, 3, 4, 5)] == [50, 260, 890, 2000]
    assert [round(float(D.fischer_p(a)), -1) for a in (3, 4, 5)] == [60, 180, 560]


def test_inverser():
    for a in (2, 3, 4):
        assert abs(D.storrelse_fra_trykk(D.fischer_p(a)) - a) < 1e-9
        assert abs(D.storrelse_fra_utlop(D.fischer_s(a)) - a) < 1e-6
    assert D.storrelse_fra_trykk(0) == 0 and D.storrelse_fra_utlop(0) == 0


def test_a_max():
    assert D.a_max(50) == 0 and D.a_max(100) == 1 and D.a_max(2499) == 2 and D.a_max(2500) == 3
    assert D.a_max(62500) == 5 and D.a_max(1e7) == 5
    assert D.a_max(6250, dybde=2.0) == 4 and D.a_max(6250) == 3  # dypere bruddhøyde gir større A_max


def test_hesselbach_areal():
    assert D.hesselbach_areal(3) == 2500 and D.hesselbach_areal(3, 2.0) == 1250


if __name__ == "__main__":
    for n, f in list(globals().items()):
        if n.startswith("test_"):
            f(); print("ok", n)


def _raster(sti, a, x0=300000.0, y0=6801000.0, cs=5.0):
    import rasterio
    with rasterio.open(sti, "w", driver="GTiff", height=a.shape[0], width=a.shape[1], count=1, dtype="float32",
                       crs="EPSG:25833", transform=rasterio.Affine(cs, 0, x0, 0, -cs, y0)) as d:
        d.write(a.astype("float32"), 1)


def _asc(sti, z, x0=300000.0, y0=6801000.0, cs=5.0):
    nr, nc = z.shape
    with open(sti, "w") as f:
        f.write(f"ncols {nc}\nnrows {nr}\nxllcorner {x0}\nyllcorner {y0 - nr * cs}\ncellsize {cs}\nNODATA_value -9999\n")
        np.savetxt(f, z, fmt="%.2f")


def test_ov_utlop_matrise(tmp_path):
    from shapely.geometry import LineString, box
    from avaveg import kjor as K
    n = 200; z = np.tile(np.linspace(1000, 0, n)[:, None], (1, 40))  # bratt skråning mot sør, rad 0 = topp
    _asc(tmp_path / "dem.asc", z)
    vei = LineString([(300000, 6801000 - 120 * 5), (300200, 6801000 - 120 * 5)])  # veg ved rad 120
    topp = box(300050, 6801000 - 25, 300100, 6801000)  # løsneområde øverst
    for slutt, forvent in ((100, (False, 0)), (122, (False, 0)), (170, (True, None))):
        pft = np.zeros_like(z); pft[:slutt, 15:25] = 1.0
        _raster(tmp_path / "pft.tif", pft)
        ov, nc = K.over_veg(tmp_path / "pft.tif", tmp_path / "dem.asc", vei, 0.05, 20)
        assert ov == forvent[0]
    L = K.utlop_lengde(tmp_path / "pft.tif", tmp_path / "dem.asc", topp, 0.05)
    assert 800 < L < 860  # ca. 169 rader × 5 m fra topp
    res = pd.DataFrame(dict(lid=["L001"] * 2, scenario=["S1", "S2"], naar_veg=[False, True], ov_veg=[False, True],
                            utlop_m=[40.0, 300.0], maks_ppr_veg=[0.0, 60.0], maks_ppr_felt_kpa=[10.0, 80.0]))
    sc = pd.DataFrame(dict(lid=["L001"] * 3, scenario=["S1", "S2", "S3"], storrelse=[1, 2, 3], a_max=[2] * 3,
                           utelukket=[False, False, True]))
    m = K.storrelsematrise(res, sc, {})
    assert list(m.status) == ["NIV", "OV", "UL"]
    assert m.loc[1, "A_trykk_veg"] > 3.0 and m.loc[1, "A_maks"] >= 3.0


def test_hesselbach_geom_sammenhengende(tmp_path):
    from shapely.geometry import box
    from avaveg import kjor as K
    n = 100; yy, xx = np.mgrid[0:n, 0:n]
    z = 1000 - np.hypot(yy - 20, xx - 30) * 3.0 + np.where(np.hypot(yy - 70, xx - 70) < 4, 100, 0)  # topp + isolert topp
    _raster(tmp_path / "dtm.tif", z, cs=5.0)
    geom = box(300000, 6801000 - 500, 300500, 6801000)
    g = K.hesselbach_geom(geom, 2500.0, str(tmp_path / "dtm.tif"))
    assert 2500 <= g.area <= 2500 * 1.3
    assert g.bounds[2] < 300000 + 300  # ikke med den isolerte toppen langt unna
