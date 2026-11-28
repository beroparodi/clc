"""Fig. S1c of the supplementary material: C/2019 L3 (ATLAS), reduced visual magnitudes (COBS, binned) before (filled) and after (open)
perihelion (q = 3.55 au), with the physical law fitted before perihelion with CO and water on separate
patches (black), with the best single ice (gray dashed), and the empirical law (blue).  Writes fig_l3.tex."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import forecast_test as F
D = F.load(); setup = dict(j=0, ap=20000.0, msun=-26.762)
c = F.COMETS["l3"]; d = np.array(D["l3"]); J = d[:, 0]; m = d[:, 1]; s = d[:, 2]
pre = J < c["Tp"]; pts = np.array([F.ephem(c, v) for v in J]); red = m - 5 * np.log10(pts[:, 1])
P = pts[pre]
pair, KV, KW, c2 = F.fit2(c, P, m[pre], s[pre], setup)
best = min(((x, chi) + F.fit_K(c, P, m[pre], s[pre], x, chi, setup) for x, chi in F.CASES), key=lambda t: t[3])
m0, n = F.fit_empirical(P, m[pre], s[pre])
rg = np.logspace(np.log10(P[:, 0].min()), np.log10(P[:, 0].max()), 80)
G = np.column_stack([rg, np.ones_like(rg), np.zeros_like(rg)])
two = F.model2(c, G, pair, KV, KW, setup); one = F.model(c, G, best[0], best[1], best[2], setup)
rms = lambda a, b: float(np.sqrt(np.mean((a - b)**2)))
print("pair", pair, "rms two", rms(m[pre], F.model2(c, P, pair, KV, KW, setup)), "best one", best[:2], "rms", rms(m[pre], F.model(c, P, best[0], best[1], best[2], setup)), "emp n", n, "rms", rms(m[pre], F.empirical(P, m0, n)))
L = ["\\addplot[only marks, mark=*, mark size=1.2pt, color=black] coordinates {" + " ".join(f"({r:.3f},{v:.2f})" for r, v in zip(pts[pre, 0], red[pre])) + "};",
     "\\addplot[only marks, mark=o, mark size=1.2pt, color=black] coordinates {" + " ".join(f"({r:.3f},{v:.2f})" for r, v in zip(pts[~pre, 0], red[~pre])) + "};",
     "\\addplot[accent, line width=1pt] coordinates {" + " ".join(f"({r:.3f},{m0 + 2.5*n*np.log10(r):.2f})" for r in rg) + "};",
     "\\addplot[black!50, densely dashed, line width=1pt] coordinates {" + " ".join(f"({r:.3f},{v:.2f})" for r, v in zip(rg, one)) + "};",
     "\\addplot[black, line width=1.1pt] coordinates {" + " ".join(f"({r:.3f},{v:.2f})" for r, v in zip(rg, two)) + "};"]
open("fig_l3.tex", "w").write("\n".join(L) + "\n")
print("reduced mag range", red.min(), red.max(), "r range", pts[:, 0].min(), pts[:, 0].max())
