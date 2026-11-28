"""Worked example: Hale-Bopp (COBS visual total magnitudes, binned). Fits before and after
perihelion of (a) the empirical law, (b) the physical law with CO, (c) the physical law with water;
reduced magnitudes m - 5 lg D vs r.  Writes hb_fig_data.txt and prints the numbers of Sec. VI."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import model as M
from scipy.optimize import minimize_scalar
c, J, pts, m, s = M.load("hb"); pre = J < c["Tp"]
def fit1(sel, ice):
    K = {"CO": [1, 0, 0], "H2O": [0, 0, 1], "CO2": [0, 1, 0]}[ice]
    f = lambda lk: np.sum(((m[sel] - M.mag(c, pts[sel], [k * 10**lk for k in K])) / s[sel])**2)
    lk = minimize_scalar(f, bounds=(1, 11), method="bounded").x
    res = m[sel] - M.mag(c, pts[sel], [k * 10**lk for k in K])
    m1 = c["HN"] - 2.5 * np.log10(M.conv(c) * 10**lk)           # coma magnitude at r = D = 1 au, eta = 1
    return lk, float(np.sqrt(np.mean(res**2))), m1, K
out = {}
for lab, sel in (("pre", pre), ("post", ~pre)):
    m0, n = M.fit_emp(pts[sel], m[sel], s[sel]); re = m[sel] - M.emp(pts[sel], m0, n)
    out[lab] = dict(emp=(m0, n, float(np.sqrt(np.mean(re**2)))))
    for ice in ("CO", "H2O"):
        out[lab][ice] = fit1(sel, ice)
    print(f"{lab}: N={sel.sum()} r {pts[sel,0].min():.2f}-{pts[sel,0].max():.2f}; empirical m0={m0:.2f} n={n:.2f} rms {out[lab]['emp'][2]:.2f}; "
          + "; ".join(f"{ice}: m1={out[lab][ice][2]:.2f} rms {out[lab][ice][1]:.2f}" for ice in ("CO", "H2O")))
# reduced magnitudes
red = m - 5 * np.log10(pts[:, 1])
rg = np.logspace(np.log10(0.9), np.log10(9.5), 120)
def curve_phys(lk, K, r_lo, r_hi):
    rr = rg[(rg >= r_lo) & (rg <= r_hi)]; P = np.column_stack([rr, np.ones_like(rr), np.zeros_like(rr)])
    return rr, M.mag(c, P, [k * 10**lk for k in K])
L = []
for lab, sel, mk in (("pre", pre, "*"), ("post", ~pre, "o")):
    L.append(f"% data {lab}\n\\addplot[only marks, mark={mk}, mark size=1.3pt, color=black{'!80' if lab=='post' else ''}] coordinates {{"
             + " ".join(f"({r:.3f},{v:.2f})" for r, v in zip(pts[sel, 0], red[sel])) + "};")
    rlo, rhi = pts[sel, 0].min(), pts[sel, 0].max()
    m0, n, _ = out[lab]["emp"]; rr = rg[(rg >= rlo) & (rg <= rhi)]
    L.append(f"% empirical {lab}\n" + " ".join(f"({r:.3f},{m0 + 2.5*n*np.log10(r):.2f})" for r in rr))
    for ice in ("CO", "H2O"):
        rr2, v = curve_phys(out[lab][ice][0], out[lab][ice][3], rlo, rhi)
        L.append(f"% {ice} {lab}\n" + " ".join(f"({r:.3f},{x:.2f})" for r, x in zip(rr2, v)))
open("hb_fig_data.txt", "w").write("\n".join(L) + "\n")
print("reduced magnitude range", red.min(), red.max())
