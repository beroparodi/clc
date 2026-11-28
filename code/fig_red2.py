"""Fig. 4 (main text): Hale-Bopp (a) and 12P/Pons-Brooks (b) on their way in: reduced magnitude
m - 5 log Delta against r (COBS, binned). Filled: bins fitted; open: the rest of the inbound arc.
Curves fitted to the filled points: empirical law (a straight line here) and physical law
(HB: CO chi=1, CO2 chi=1/4; 12P: water chi=1). Writes fig_red_hb.tex, fig_red_p12.tex."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import model as M, forecast_test as F
from scipy.optimize import minimize_scalar
def fit1(c, pts, m, s, K, chi):
    f = lambda lk: np.sum(((m - M.mag(c, pts, [k * 10**lk for k in K], chi)) / s)**2)
    r = minimize_scalar(f, bounds=(1, 11), method="bounded"); return r.x, r.fun
CASES = {"hb": (6, [([1, 0, 0], 1.0, "black, line width=1.1pt", "CO"), ([0, 1, 0], 0.25, "black, densely dashed, line width=0.9pt", "CO2 chi=1/4")]),
         "p12": (25, [([0, 0, 1], 1.0, "black, line width=1.1pt", "H2O")])}
for key, (ncut, models) in CASES.items():
    c, J, pts, m, s = M.load(key); pre = J < c["Tp"]; a = slice(0, ncut)
    red = m - 5 * np.log10(pts[:, 1])
    Jg = np.linspace(J.min() - 30, c["Tp"], 400); Pg = np.array([F.ephem(c, v) for v in Jg])
    m0, n = M.fit_emp(pts[a], m[a], s[a])
    sel = np.zeros(len(J), bool); sel[ncut:] = True; sel &= pre
    L = ["\\addplot[only marks, mark=*, mark size=1.1pt, color=black] coordinates {" + " ".join(f"({p[0]:.3f},{v:.2f})" for p, v in zip(pts[a], red[a])) + "};",
         "\\addplot[only marks, mark=o, mark size=1.1pt, color=black] coordinates {" + " ".join(f"({p[0]:.3f},{v:.2f})" for p, v in zip(pts[sel], red[sel])) + "};",
         "\\addplot[warm, line width=1.1pt] coordinates {" + " ".join(f"({p[0]:.3f},{x:.2f})" for p, x in zip(Pg, M.emp(Pg, m0, n) - 5 * np.log10(Pg[:, 1]))) + "};"]
    Pp = np.array([F.ephem(c, c["Tp"])])
    print(f"{key}: cut r = {(pts[ncut-1,0]+pts[ncut,0])/2:.2f}, empirical n = {n:.2f}, perihelion {M.emp(Pp, m0, n)[0]:.2f}, observed min {m[pre].min():.2f}, red range {red[pre].min():.2f}..{red[pre].max():.2f}, r {pts[pre,0].min():.2f}..{pts[pre,0].max():.2f}")
    for K, chi, style, name in models:
        lk, chi2 = fit1(c, pts[a], m[a], s[a], K, chi)
        g = M.mag(c, Pg, [k * 10**lk for k in K], chi) - 5 * np.log10(Pg[:, 1])
        L.append(f"\\addplot[{style}] coordinates {{" + " ".join(f"({p[0]:.3f},{x:.2f})" for p, x in zip(Pg, g)) + "};")
        print(f"   {name}: chi2 {chi2:.1f}, perihelion {M.mag(c, Pp, [k * 10**lk for k in K], chi)[0]:.2f}")
    open(f"fig_red_{key}.tex", "w").write("\n".join(L) + "\n")
