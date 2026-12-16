"""Bruddhøyde d0 per scenario.

Modus A (eva): årsmaks 3-døgns nysnø (seNorge sdfsw3d) -> Gumbel (MLE) og GEV med fast xi (som klima.py),
               returnivå per T, omregnet til d0 med Salm et al. (1990): høydegradient og f(psi).
Modus B (direkte): d0 oppgis av brukeren.
Modus C (hesselbach): Hesselbach et al. (ISSW 2026) med størrelsesskalaen til Fischer et al. (ISSW 2026):
               løsnevolum V_O(A) = 20·5^A, fast karakteristisk dybde 1 m (areal = volum / dybde), løpsstørrelse A_max
               fra løsneområdets areal. Ingen sannsynlighet.

Merk: returperioden T gjelder lasten (nysnø), ikke skred ved vegen.
"""
import numpy as np, pandas as pd
from scipy.stats import gumbel_r, genextreme

T_STANDARD = [10, 30, 100, 300, 1000]
GEV_XI = (0.028, 0.062)          # som klima.py (AV-Klima)
SALM_GRAD = 0.05                 # m per 100 m (sveitsisk praksis, ikke kalibrert for Norge)
# Fischer et al. (ISSW 2026, doi 10.15788/1790098722), tabell 3. Heltall A = nedre grense for størrelsesklassen.
def fischer_vo(A):
    """Løsnevolum [m3]: 20·5^A."""
    return 20.0 * 5.0 ** np.asarray(A, float)


def fischer_vd(A):
    """Avsetningsvolum [m3]: 10·10^A (EAWS-/CAA-volumet)."""
    return 10.0 * 10.0 ** np.asarray(A, float)


def fischer_s(A):
    """Utløpslengde [m]: s(A) = s(A-1)·(3/2)^(7-A), s(5) = 2000 m (gir ca. 7, 52, 263, 889, 2000 m for A = 1–5)."""
    s = {5: 2000.0}
    for a in (4, 3, 2, 1):
        s[a] = s[a + 1] / 1.5 ** (7 - (a + 1))
    return s[int(A)]


def fischer_p(A):
    """Trykk [kPa]: 10^(0,5A+0,25)."""
    return 10.0 ** (0.5 * np.asarray(A, float) + 0.25)


def storrelse_fra_trykk(p_kpa):
    """Invers av fischer_p: A = 2·log10(P) − 0,5. 0 for P <= 0. Kan bli > 5 (ikke kuttet)."""
    p = np.asarray(p_kpa, float)
    return np.where(p > 0, np.maximum(0.0, 2 * np.log10(np.where(p > 0, p, 1.0)) - 0.5), 0.0)


def storrelse_fra_utlop(s_m):
    """Invers av fischer_s (lineær i log-log mellom A = 1–5, ekstrapolert utenfor, 0 for s <= 0)."""
    if not s_m or s_m <= 0:
        return 0.0
    A = np.arange(1, 6); ls = np.log([fischer_s(a) for a in A])
    x = np.log(s_m)
    if x <= ls[0]:
        return float(max(0.0, 1 + (x - ls[0]) / (ls[1] - ls[0])))
    if x >= ls[-1]:
        return float(5 + (x - ls[-1]) / (ls[-1] - ls[-2]))
    return float(np.interp(x, ls, A))


def a_max(areal_m2, dybde=1.0):
    """Løpsstørrelse: største heltall A (1–5) med areal·dybde >= V_O(A). 0 hvis løsneområdet ikke kan gi A = 1."""
    v = float(areal_m2) * float(dybde)
    ok = [a for a in range(1, 6) if v >= float(fischer_vo(a))]
    return max(ok) if ok else 0



def arsmaks(sdfsw3d):
    """Årsmaks per hydrologisk år (sep–aug), som klima.py: første år droppes, siste droppes hvis før juli."""
    s = sdfsw3d.dropna()
    hy = np.where(s.index.month >= 9, s.index.year + 1, s.index.year)
    am = s.groupby(hy).max()
    siste = s.index[-1].year if s.index[-1].month >= 7 else s.index[-1].year - 1
    am = am[(am.index > s.index[0].year) & (am.index <= siste)]
    return am


def eva(am, T=T_STANDARD):
    """Returnivå [samme enhet som am] per T: Gumbel (MLE) og GEV-bånd (xi fast)."""
    T = np.asarray(T, float); p = 1 - 1 / T
    lg, sg = gumbel_r.fit(am.values)
    gev = [genextreme.ppf(p, *genextreme.fit(am.values, f0=-xi)) for xi in GEV_XI]
    return pd.DataFrame({"T": T, "gumbel": gumbel_r.ppf(p, lg, sg),
                         "gev_lav": np.minimum(*gev), "gev_hoy": np.maximum(*gev)})


def eva_bootstrap(am, T=T_STANDARD, n=1000, seed=1):
    """Bootstrap av årsmaks + Gumbel (MLE): matrise (n, len(T)) med returnivå. Gir fordeling til ensemble."""
    rng = np.random.default_rng(seed); T = np.asarray(T, float); p = 1 - 1 / T
    v = am.values; ut = np.empty((n, len(T)))
    for i in range(n):
        lg, sg = gumbel_r.fit(rng.choice(v, len(v), replace=True))
        ut[i] = gumbel_r.ppf(p, lg, sg)
    return ut


def salm_f(psi_grader):
    """Hellingsfaktor f(psi) = 0,291 / (sin psi − 0,202 cos psi). = 1,0 ved 28°."""
    r = np.radians(psi_grader)
    return 0.291 / (np.sin(r) - 0.202 * np.cos(r))


def d0_salm(dhs3_m, z_ref, z, psi_grader, grad=SALM_GRAD):
    """d0 [m] = (ΔHS3 + grad·(z − z_ref)/100) · f(psi). ΔHS3 i m ved z_ref (seNorge-cella), z = løsneområdets middelhøyde.
    Resultatet tolkes som tykkelse normalt på terrenget (relTh i com1DFA). Ikke multipliser med cos psi i tillegg."""
    return np.maximum(0.0, (np.asarray(dhs3_m) + grad * (z - z_ref) / 100.0)) * salm_f(psi_grader)


def lhs(fordeling, k, seed=1):
    """Latin hypercube: k verdier fra en empirisk fordeling (1D-array), én per kvantilstratum."""
    rng = np.random.default_rng(seed)
    q = (np.arange(k) + rng.random(k)) / k
    rng.shuffle(q)
    return np.quantile(fordeling, q)


def hesselbach_areal(storrelse, dybde=1.0):
    """Løsneareal [m2] for størrelse A: V_O(A) / dybde (Hesselbach et al. 2026: dybde 1 m)."""
    return float(fischer_vo(int(storrelse))) / dybde
