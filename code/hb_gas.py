"""Hale-Bopp radio production rates (Biver et al.) against constant-area sublimation of CO and water,
and the index of the total gas production, n = 3/2 + n_Q (Eq. 7), compared with the light curve."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import un271_model as U
D = [l.split() for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "hbEMP78_CO_OH.txt")) if l[:2] in ("CO", "OH")]
def get(sp, pre=True):
    out = [(abs(float(d[4])), float(d[5]), float(d[6])) for d in D if d[0] == sp and (float(d[4]) > 0) == pre and float(d[5]) > 0]
    return np.array(sorted(out))
for sp in ("CO", "OH"):
    for pre in (True, False):
        a = get(sp, pre)
        if len(a) < 3: continue
        for lo, hi in ((0.8, 3.0), (3.0, 7.5), (0.8, 7.5)):
            s = (a[:, 0] >= lo) & (a[:, 0] <= hi)
            if s.sum() < 3: continue
            p = np.polyfit(np.log10(a[s, 0]), np.log10(a[s, 1]), 1)
            print(f"{sp} {'pre ' if pre else 'post'} {lo}-{hi} au: N={s.sum():2d} slope {p[0]:+.2f}  Q(1au)={10**p[1]:.2e}")
# model: constant-area production Q ∝ eta r^-2 for subsolar / isothermal
for x, chi in (("CO", 1.0), ("H2O", 1.0), ("H2O", 0.25)):
    print(x, chi, [round(-np.log(U.eta(r*1.01, x, chi)*(r*1.01)**-2 / (U.eta(r/1.01, x, chi)*(r/1.01)**-2))/np.log(1.01**2), 2) for r in (1, 2, 3, 4, 5)])
# total mass production before perihelion, interpolated on a common grid
co, oh = get("CO"), get("OH")
rg = np.array([1.0, 1.2, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5])
lq = lambda a, r: np.interp(np.log10(r), np.log10(a[::-1, 0])[::-1] if False else np.log10(a[:, 0]), np.log10(a[:, 1]))
mass = [28 * 10**lq(co, r) + 18 * 10**lq(oh, r) for r in rg]
print("r, Q_CO, Q_OH, mass-weighted total (amu/s):")
for r, m in zip(rg, mass): print(f"  {r:.1f} {10**lq(co, r):.2e} {10**lq(oh, r):.2e} {m:.2e}")
p = np.polyfit(np.log10(rg), np.log10(mass), 1); print("total mass production slope 1-4.5 au:", round(p[0], 2), "-> n =", round(1.5 - p[0], 2))
for lo, hi in ((1.0, 3.0), (3.0, 4.5)):
    s = (rg >= lo) & (rg <= hi); p = np.polyfit(np.log10(rg[s]), np.log10(np.array(mass)[s]), 1)
    print(f"  {lo}-{hi} au: slope {p[0]:.2f} -> n = {1.5 - p[0]:.2f}")
