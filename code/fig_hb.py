"""Fig. S1 (a, b) of the supplementary material: Hale-Bopp. (a) Production rates of CO and OH (= water) from radio observations
(Biver et al., EMP 78, tabulated data) with constant-area sublimation curves, Q = A eta(r) r^-2,
the amplitude fitted to the data before perihelion (CO: all; water: r < 2 au).
(b) Reduced visual magnitudes (COBS, binned) with the empirical law and the physical law (CO; water)
fitted separately before and after perihelion.  Writes fig_hb_a.tex and fig_hb_b.tex."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import un271_model as U, model as M
from scipy.optimize import minimize_scalar
D = [l.split() for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "hbEMP78_CO_OH.txt")) if l[:2] in ("CO", "OH")]
def get(sp, pre):
    return np.array(sorted((abs(float(d[4])), float(d[5]), float(d[6])) for d in D
                           if d[0] == sp and (float(d[4]) > 0) == pre and float(d[5]) > 0))
rg = np.logspace(np.log10(0.85), np.log10(8), 120)
L = []
def model_amp(a, x, chi, rmax):
    s = a[:, 0] <= rmax; e = np.array([U.eta(r, x, chi) for r in a[s, 0]])
    return float(np.mean(np.log10(a[s, 1]) - np.log10(e * a[s, 0]**-2)))
co_pre, oh_pre = get("CO", True), get("OH", True)
aCO = model_amp(co_pre, "CO", 1.0, 10); aWs = model_amp(oh_pre, "H2O", 1.0, 2.0); aWi = model_amp(oh_pre, "H2O", 0.25, 2.0)
L.append("\\addplot[coCol, line width=1pt] coordinates {" + " ".join(f"({r:.3f},{10**aCO*U.eta(r,'CO',1.0)*r**-2:.4g})" for r in rg) + "};")
L.append("\\addplot[hoCol, line width=1pt] coordinates {" + " ".join(f"({r:.3f},{max(10**aWs*U.eta(r,'H2O',1.0)*r**-2,1e25):.4g})" for r in rg) + "};")
L.append("\\addplot[hoCol, dashed, line width=1pt] coordinates {" + " ".join(f"({r:.3f},{max(10**aWi*U.eta(r,'H2O',0.25)*r**-2,1e25):.4g})" for r in rg) + "};")
for sp, col in (("CO", "coCol"), ("OH", "hoCol")):
    for pre, mk in ((True, "*"), (False, "o")):
        a = get(sp, pre)
        L.append(f"\\addplot[only marks, mark={mk}, mark size=1.2pt, color={col}] coordinates {{" + " ".join(f"({r:.3f},{q:.4g})" for r, q, e in a) + "};")
open("fig_hb_a.tex", "w").write("\n".join(L) + "\n")
print("amplitudes at 1 au: CO %.2e, H2O subsolar %.2e, iso %.2e" % (10**aCO, 10**aWs, 10**aWi))
# (b) light curve
c, J, pts, m, s = M.load("hb"); pre = J < c["Tp"]; red = m - 5 * np.log10(pts[:, 1])
def fit1(sel, K):
    f = lambda lk: np.sum(((m[sel] - M.mag(c, pts[sel], [k * 10**lk for k in K])) / s[sel])**2)
    return minimize_scalar(f, bounds=(1, 11), method="bounded").x
B = []
for lab, sel, mk, sty in (("pre", pre, "*", "solid"), ("post", ~pre, "o", "densely dashed")):
    B.append(f"\\addplot[only marks, mark={mk}, mark size=1.2pt, color=black] coordinates {{" + " ".join(f"({r:.3f},{v:.2f})" for r, v in zip(pts[sel, 0], red[sel])) + "};")
for lab, sel, sty in (("pre", pre, "solid"), ("post", ~pre, "densely dashed")):
    rr = rg[(rg >= pts[sel, 0].min()) & (rg <= pts[sel, 0].max())]
    m0, n = M.fit_emp(pts[sel], m[sel], s[sel])
    B.append(f"\\addplot[accent, {sty}, line width=1pt] coordinates {{" + " ".join(f"({r:.3f},{m0+2.5*n*np.log10(r):.2f})" for r in rr) + "};")
    lk = fit1(sel, [1, 0, 0]); P = np.column_stack([rr, np.ones_like(rr), np.zeros_like(rr)])
    B.append(f"\\addplot[black, {sty}, line width=1pt] coordinates {{" + " ".join(f"({r:.3f},{v:.2f})" for r, v in zip(rr, M.mag(c, P, [10**lk, 0, 0]))) + "};")
    if lab == "pre":
        lk = fit1(sel, [0, 0, 1]); v = M.mag(c, P, [0, 0, 10**lk])
        B.append(f"\\addplot[hoCol, densely dotted, line width=1.1pt] coordinates {{" + " ".join(f"({r:.3f},{x:.2f})" for r, x in zip(rr, v) if x < 12) + "};")
open("fig_hb_b.tex", "w").write("\n".join(B) + "\n")
