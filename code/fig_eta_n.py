"""Fig. 2: share eta(r) of absorbed sunlight spent on sublimation and the light-curve index
n(r) = 3/2 + n_Q(r) for CO, CO2 and H2O, at the subsolar point (solid) and for an isothermal
nucleus (dashed), and n for three ices on separate patches (black); writes fig_eta_n_part1.tex,
fig_eta_n_part2.tex and fig_mix.tex (pgfplots) and fig_eta_n_data.tex (both panels)."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import un271_model as U
COL = {"CO": "coCol", "CO2": "cotCol", "H2O": "hoCol"}
rs = np.logspace(np.log10(0.3), np.log10(300), 241)
def nQ(r, x, chi):
    A, B, mu = U.ICES[x]; T, z, e = U.balance(r, x, chi); g = B / T - 0.5
    return 2 * g / (4 - (4 - g) * e)
def coords(f, ymax=None):
    out = []
    for r in rs:
        v = f(r)
        if ymax is not None and v > ymax: v = ymax + 0.5        # clipped above the axis
        out.append(f"({r:.4g},{v:.4g})")
    return " ".join(out)
L1, L2 = [], []
for x in ("CO", "CO2", "H2O"):
    for chi, sty in ((1.0, "solid"), (0.25, "dashed")):
        L1.append(f"\\addplot[{COL[x]}, {sty}, line width=1pt] coordinates {{{coords(lambda r: 100 * U.eta(r, x, chi))}}};")
        L2.append(f"\\addplot[{COL[x]}, {sty}, line width=1pt] coordinates {{{coords(lambda r: 1.5 + nQ(r, x, chi), 20)}}};")
open("fig_eta_n_data.tex", "w").write("% eta panel\n" + "\n".join(L1) + "\n% n panel\n" + "\n".join(L2) + "\n")
open("fig_eta_n_part1.tex", "w").write("\n".join(L1) + "\n")      # top panel of Fig. 2
open("fig_eta_n_part2.tex", "w").write("\n".join(L2) + "\n")      # bottom panel of Fig. 2
# black curve of the bottom panel: three ices on separate patches, each giving a third of the dust when
# fully active (chi = 1): n = sum_i w_i n_i with the light shares w_i = eta_i / sum_j eta_j, Eq. (15)
def n_mix(r):
    e = [U.eta(r, x, 1.0) for x in ("CO", "CO2", "H2O")]
    return sum(ei * (1.5 + nQ(r, x, 1.0)) for ei, x in zip(e, ("CO", "CO2", "H2O"))) / sum(e)
rm = np.logspace(np.log10(0.3), np.log10(300), 181)
open("fig_mix.tex", "w").write("\\addplot[black, line width=1.1pt] coordinates {"
                               + " ".join(f"({r:.4g},{n_mix(r):.4g})" for r in rm) + "};\n")
for x in ("CO", "CO2", "H2O"):
    for chi in (1.0, 0.25):
        from scipy.optimize import brentq
        print(x, chi, "eta=1/2 at", round(brentq(lambda r: U.eta(r, x, chi) - 0.5, 0.05, 3000), 2), "au")
