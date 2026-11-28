"""Light-curve model of the pedagogical paper: nucleus + coma, the coma fed by up to three ices
(CO, CO2, H2O), each sublimating from its own active patch (separate energy balances).
  m = H_N + 5 lg(r D) + beta_N alpha - 2.5 lg[1 + c * sum_i K_i eta_i(r) r^-3/2 * 10^(0.4 beta_N alpha)]
(visual total magnitudes: the whole coma, j = 0).  K_i >= 0 is fitted by weighted least squares in
magnitude, separately before and after perihelion.  Empirical law: m = m0 + 5 lg D + 2.5 n lg r,
also fitted separately before and after perihelion."""
import sys, os, numpy as np
from scipy.optimize import least_squares
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import un271_model as U
import forecast_test as F
ICES = ("CO", "CO2", "H2O")
AU_CM = 1.495978707e13
SETUP_V = dict(ap=20000.0, msun=-26.762)          # visual total magnitudes, 20 000 km aperture radius

_eta_cache = {}
def eta(r, x, chi=1.0):
    key = (round(float(r), 5), x, chi)
    if key not in _eta_cache: _eta_cache[key] = U.eta(float(r), x, chi)
    return _eta_cache[key]

def conv(c, setup=SETUP_V):
    return setup["ap"] * 1e5 / (4 * AU_CM**2) * 10**(0.4 * (c["HN"] - setup["msun"]))

def mag(c, pts, K, chi=1.0, setup=SETUP_V, ices=ICES):
    r, D, al = pts[:, 0], pts[:, 1], pts[:, 2]; ph = 0.04 * al
    act = sum(Ki * np.array([eta(rv, x, chi) for rv in r]) for Ki, x in zip(K, ices))
    return c["HN"] + 5 * np.log10(r * D) + ph - 2.5 * np.log10(1 + conv(c, setup) * act * r**-1.5 * 10**(0.4 * ph))

def fit(c, pts, m, s, chi=1.0, ices=ICES, setup=SETUP_V):
    """Non-negative K_i (cm) by weighted least squares in magnitude; several starts."""
    best = None
    for start in [np.eye(len(ices))[i] for i in range(len(ices))] + [np.ones(len(ices)) / len(ices)]:
        # scale: K such that a single ice alone fits the median
        f = lambda q: (m - mag(c, pts, 10**q, chi, setup, ices)) / s
        q0 = np.log10(np.maximum(start, 1e-6) * 1e6)
        res = least_squares(f, q0, bounds=(-3, 12))
        c2 = float(np.sum(res.fun**2))
        if best is None or c2 < best[1]: best = (10**res.x, c2)
    return best

def fit_emp(pts, m, s):
    return F.fit_empirical(pts, m, s)

def emp(pts, m0, n):
    return F.empirical(pts, m0, n)

def n_phys(r, K, chi=1.0, ices=ICES, h=1e-3):
    """Local index of the coma, n = -d ln(F_C r^0 D^2)/d ln r = 3/2 + weighted mean of n_Q,i."""
    a = lambda rr: sum(Ki * eta(rr, x, chi) for Ki, x in zip(K, ices)) * rr**-1.5
    return 2 - (np.log(a(r * np.exp(h))) - np.log(a(r * np.exp(-h)))) / (2 * h)

def load(key):
    c = F.COMETS[key]; d = np.array(F.load()[key]); J = d[:, 0]
    pts = np.array([F.ephem(c, v) for v in J]); return c, J, pts, d[:, 1], d[:, 2]
