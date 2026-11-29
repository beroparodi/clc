"""Table II and Fig. 3 of the paper: the dimming -2.5 log(eta) against x = r/r_1/2, and the physical law for
a water-ice comet with the empirical law as its tangent (local slopes).  Writes tab_alt_dimx.tex,
tab_alt_eta.tex and fig_alt_tangent.tex."""
import numpy as np, model as M

# ---- Table: dimming 2.5 log(1/eta) in magnitudes, for chi = 1 and 1/4
rs = [0.5, 0.75, 1, 1.5, 2, 2.5, 3, 4, 5, 7, 10, 15, 20, 30, 50]
def fmt(v):
    if v < 0.005: return "0.00"
    if v > 9.95: return "$>10$"
    return "%.2f" % v if v < 1 else "%.1f" % v
rows = []
for r in rs:
    cells = []
    for ice in ("H2O", "CO2", "CO"):
        for chi in (1.0, 0.25):
            e = M.eta(r, ice, chi); cells.append(fmt(-2.5*np.log10(e)))
    rows.append("%s & %s \\\\" % (("%g" % r), " & ".join(cells)))
open("tab_alt_eta.tex", "w").write("\n".join(rows) + "\n")
print("\n".join(rows))

# ---- Tangent figure: water ice, chi = 1, m1 = 5, nucleus H_N = 15 (alpha = 0)
m1, HN = 5.0, 15.0
nu = 10**(-0.4*(HN - m1))
def red(r):  # m - 5 log Delta
    return m1 + 8.75*np.log10(r) - 2.5*np.log10(M.eta(r, "H2O", 1.0) + nu*r**1.5)
def nloc(r, h=1e-3):
    return (red(r*(1+h)) - red(r*(1-h))) / (2.5*np.log10((1+h)/(1-h)))
R = np.exp(np.linspace(np.log(0.5), np.log(12), 200))
pts = " ".join("(%.4f,%.3f)" % (r, red(r)) for r in R)
asym = " ".join("(%.4f,%.3f)" % (r, m1 + 8.75*np.log10(r)) for r in (0.5, 12))
nuc = " ".join("(%.4f,%.3f)" % (r, HN + 5*np.log10(r)) for r in (0.5, 12))
out = ["\\addplot[black, line width=1.1pt] coordinates {%s};" % pts,
       "\\addplot[black, densely dashed, line width=0.6pt] coordinates {%s};" % asym,
       "\\addplot[black, line width=0.5pt] coordinates {%s};" % nuc]
for r0, anc, extra in ((0.8, "south west", ""), (3.0, "north east", ""), (5.5, "west", ""), (10.0, "south east", ", xshift=6pt, yshift=4pt")):
    n0, y0 = nloc(r0), red(r0)
    f = min(1.9, 10**(2.0/(2.5*n0)))
    a, b = r0/f, r0*f
    seg = " ".join("(%.4f,%.3f)" % (r, y0 + 2.5*n0*np.log10(r/r0)) for r in (a, b))
    out.append("\\addplot[warm, line width=0.8pt] coordinates {%s};" % seg)
    out.append("\\fill[warm] (axis cs:%.4f,%.3f) circle (1.5pt);" % (r0, y0))
    out.append("\\node[font=\\scriptsize, text=warm, anchor=%s, inner sep=%dpt%s] at (axis cs:%.4f,%.3f) {$n = %.1f$};" % (anc, 4 if anc == "west" else 2, extra, r0, y0, n0))
    print("tangent at r=%.1f: n=%.2f, eta=%.3f, nucleus share=%.2f" % (r0, n0, M.eta(r0, "H2O", 1.0), nu*r0**1.5/(M.eta(r0,"H2O",1.0)+nu*r0**1.5)))
open("fig_alt_tangent.tex", "w").write("\n".join(out) + "\n")
print("range of red:", min(red(r) for r in R), max(red(r) for r in R))

# ---- Table II (revised): dimming as a function of x = r / r_1/2. The energy balance contains r and chi
# only as chi/r^2, so D(x) is exactly independent of chi; the three ices agree closely.
from scipy.optimize import brentq
r12 = {i: brentq(lambda r: M.eta(r, i, 1.0) - 0.5, 0.5, 1000) for i in ("H2O", "CO2", "CO")}
xs = [round(0.1*k, 1) for k in range(1, 21)]
Dm, spread = {}, {}
for x in xs:
    d = [-2.5*np.log10(M.eta(x*r12[i], i, 1.0)) for i in r12]
    Dm[x], spread[x] = np.mean(d), max(d) - min(d)
cols = [xs[0:5], xs[5:10], xs[10:15], xs[15:20]]
lines = []
for k in range(5):
    lines.append(" & ".join("%.1f & %.2f" % (c[k], Dm[c[k]]) for c in cols) + " \\\\")
open("tab_alt_dimx.tex", "w").write("\n".join(lines) + "\n")
print("\n".join(lines)); print("max spread up to x=1.6: %.3f; at 1.8: %.3f; at 2.0: %.3f" % (max(spread[x] for x in xs if x <= 1.6), spread[1.8], spread[2.0]))
