"""Fig. S2a of the supplementary material: whole-apparition light curve of 12P/Pons-Brooks (COBS, binned)
with forecasts of both laws fitted to the early arc (up to the cut; empirical law orange, physical law
black) and the physical law fitted separately before and after perihelion.  Writes fig_fc_p12.tex (used)
and fig_fc_hb.tex (the same for Hale-Bopp); prints the numbers."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import model as M, forecast_test as F
from scipy.optimize import minimize_scalar
yr = lambda J: 2000 + (J - 2451545.0) / 365.25
def fit1(c, pts, m, s, K, chi):
    f = lambda lk: np.sum(((m - M.mag(c, pts, [k * 10**lk for k in K], chi)) / s)**2)
    return minimize_scalar(f, bounds=(1, 11), method="bounded").x
CASES = {"hb": ([1, 0, 0], 1.0, 6), "p12": ([0, 0, 1], 1.0, 25)}
for key, (K, chi, ncut) in CASES.items():
    c, J, pts, m, s = M.load(key); N = len(J); pre = J < c["Tp"]
    a, b = slice(0, ncut), slice(ncut, N)
    Jg = np.linspace(J.min() - 5, J.max() + 5, 260); Pg = np.array([F.ephem(c, v) for v in Jg])
    m0, n = M.fit_emp(pts[a], m[a], s[a]); lk = fit1(c, pts[a], m[a], s[a], K, chi)
    emp_g = M.emp(Pg, m0, n); phy_g = M.mag(c, Pg, [k * 10**lk for k in K], chi)
    r_emp = np.sqrt(np.mean((m[b] - M.emp(pts[b], m0, n))**2)); r_phy = np.sqrt(np.mean((m[b] - M.mag(c, pts[b], [k * 10**lk for k in K], chi))**2))
    jc = (J[ncut - 1] + J[ncut]) / 2
    print(f"{key}: cut after bin {ncut} at {yr(jc):.3f} (r = {pts[ncut-1,0]:.2f} au); empirical n = {n:.1f}, rest rms {r_emp:.2f}; physical rest rms {r_phy:.2f}")
    L = [f"\\addplot[only marks, mark=*, mark size=1.1pt, color=black] coordinates {{" + " ".join(f"({yr(j):.3f},{v:.2f})" for j, v in zip(J[a], m[a])) + "};",
         f"\\addplot[only marks, mark=o, mark size=1.1pt, color=black] coordinates {{" + " ".join(f"({yr(j):.3f},{v:.2f})" for j, v in zip(J[b], m[b])) + "};"]
    # whole-apparition fits of the physical law, before and after perihelion
    for sel, gsel in ((pre, Jg < c["Tp"]), (~pre, Jg >= c["Tp"])):
        if sel.sum() < 3: continue
        lks = fit1(c, pts[sel], m[sel], s[sel], K, chi); v = M.mag(c, Pg[gsel], [k * 10**lks for k in K], chi)
        rr = np.sqrt(np.mean((m[sel] - M.mag(c, pts[sel], [k * 10**lks for k in K], chi))**2))
        print(f"   {'before' if sel is pre else 'after'} perihelion: physical fit rms {rr:.2f}")
        L.append("\\addplot[black!45, densely dashed, line width=0.9pt] coordinates {" + " ".join(f"({yr(j):.3f},{x:.2f})" for j, x in zip(Jg[gsel], v)) + "};")
    L.append("\\addplot[warm, line width=1.1pt] coordinates {" + " ".join(f"({yr(j):.3f},{x:.2f})" for j, x in zip(Jg, emp_g) if x > -6) + "};")
    L.append("\\addplot[black, line width=1.1pt] coordinates {" + " ".join(f"({yr(j):.3f},{x:.2f})" for j, x in zip(Jg, phy_g)) + "};")
    L.append(f"\\draw[black, dashed, line width=0.6pt] (axis cs:{yr(jc):.3f},\\pgfkeysvalueof{{/pgfplots/ymin}}) -- (axis cs:{yr(jc):.3f},\\pgfkeysvalueof{{/pgfplots/ymax}});")
    L.append(f"\\draw[black!55, densely dotted, line width=0.75pt] (axis cs:{yr(c['Tp']):.3f},\\pgfkeysvalueof{{/pgfplots/ymin}}) -- (axis cs:{yr(c['Tp']):.3f},\\pgfkeysvalueof{{/pgfplots/ymax}});")
    open(f"fig_fc_{key}.tex", "w").write("\n".join(L) + "\n")
    print("   year range", yr(J.min()), yr(J.max()), "mag range", m.min(), m.max(), "perihelion", yr(c["Tp"]))
