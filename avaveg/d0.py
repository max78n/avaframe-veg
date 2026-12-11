"""Bruddhøyde d0 per scenario.

Modus A (eva): årsmaks 3-døgns nysnø (seNorge sdfsw3d) -> Gumbel (MLE) og GEV med fast xi (som klima.py),
               returnivå per T, omregnet til d0 med Salm et al. (1990): høydegradient og f(psi).
Modus B (direkte): d0 oppgis av brukeren.
Modus C (hesselbach): Hesselbach et al. (ISSW 2026): fast karakteristisk dybde 1 m, areal = volum / 1 m,
               volum fra EAWS-størrelse. Ingen sannsynlighet.

Merk: returperioden T gjelder lasten (nysnø), ikke skred ved vegen.
"""
import numpy as np, pandas as pd
from scipy.stats import gumbel_r, genextreme

T_STANDARD = [10, 30, 100, 300, 1000]
GEV_XI = (0.028, 0.062)          # som klima.py (AV-Klima)
SALM_GRAD = 0.05                 # m per 100 m (sveitsisk praksis, ikke kalibrert for Norge)
# Hesselbach: volum per EAWS-størrelse. Størrelsesorden, ikke tabellverdi fra artikkelen (parameter, kan endres i jobbfila).
EAWS_VOLUM = {1: 1e2, 2: 1e3, 3: 1e4, 4: 1e5, 5: 1e6}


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


def hesselbach_areal(storrelse, dybde=1.0, volum=EAWS_VOLUM):
    """Løsneareal [m2] for EAWS-størrelse med fast dybde (Hesselbach et al. 2026)."""
    return volum[int(storrelse)] / dybde
