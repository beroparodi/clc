"""C/2014 UN271: Fig. S2b of the supplementary material (pgfplots code, x = year - 2020), written to
un271_fig_block.tex; the paper uses it without the K2-like curve.
Curves every quarter year from 2021.5 to 2032.5:
  the empirical law with m0 and n through the two professional points (black dash-dotted, un271_cobs_table.py);
  CO2 at the subsolar point and on the sunlit hemisphere, constant-area CO, K2-like slow growth
  (blue, blue dotted, gray, gray dashed; cobs_un271.scenarios, anchored on the 2024 point);
  the nucleus alone (light gray; un271_model.m_nucleus).
Points: the two professional magnitudes (black) and the COBS monthly medians for F_C ~ rho (open circles).
Usage: python un271_panel.py"""
import os, sys
from datetime import datetime
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import un271_model as U
import cobs_un271 as C
import un271_cobs_table as T
from un271_orbit import ephem

def year_x(t):
    """date -> x = year - 2020 (fraction of the calendar year)."""
    y0, y1 = datetime(t.year, 1, 1), datetime(t.year + 1, 1, 1)
    return t.year - 2020 + (t - y0).total_seconds() / (y1 - y0).total_seconds()

def x_date(x):
    """x = year - 2020 -> date (inverse of year_x)."""
    Y = int(2020 + x); y0, y1 = datetime(Y, 1, 1), datetime(Y + 1, 1, 1)
    return y0 + (2020 + x - Y) * (y1 - y0)

XS = np.arange(1.5, 12.51, 0.25)

def curve(style, f):
    return f"\\addplot[{style}] coordinates {{" + " ".join(f"({x:.3f},{f(x_date(x)):.3f})" for x in XS) + "};"

def block():
    sc = C.scenarios(); m0, n = T.eq1_two_point()
    def nucleus(t):
        g = ephem(t); return U.m_nucleus(g["r"], g["D"], g["phase"])
    pro = [(U.EP1["date"], U.epoch_values(U.EP1)["m"], U.EP1["sH"]), (U.EP2["date"], U.EP2["m"], U.EP2["sm"])]
    med = T.monthly(1.0)
    L = ["% C/2014 UN271 panel of Fig. 2 (pgfplots, x = year - 2020), written by un271_panel.py: cut line,",
         "% Eq. (1) through the two professional points, CO2 subsolar and sunlit hemisphere, CO, K2-like, nucleus,",
         "% professional points and COBS monthly medians (F_C ~ rho).",
         "\\draw[warm, dashed, line width=0.6pt] (axis cs:4.414,12) -- (axis cs:4.414,22);   % 2024 June 1",
         curve("black, dashdotted, line width=0.8pt", lambda t: T.eq1(t, m0, n)),
         curve("name path=sub4, color=accent, mark=none, line width=1.6pt", lambda t: C.forecast(t, sc["CO2"])),
         curve("name path=hemi, color=accent, densely dotted, mark=none", lambda t: C.forecast(t, sc["CO2 hemi"])),
         curve("color=mid, mark=none", lambda t: C.forecast(t, sc["CO"])),
         curve("color=mid, densely dashed, mark=none", lambda t: C.forecast(t, sc["K2-like"])),
         "\\addplot[accent!15] fill between[of=sub4 and hemi];",
         curve("color=light, mark=none", nucleus),
         "\\addplot[only marks, mark=*, mark size=2.2pt, color=black, forget plot, error bars/.cd, y dir=both, y explicit]",
         "  coordinates {" + " ".join(f"({year_x(t):.3f},{m:.2f}) +- (0,{s:.2f})" for t, m, s in pro) + "};",
         "\\addplot[only marks, mark=o, mark size=1.4pt, color=black!75, mark options={line width=0.5pt}, forget plot]",
         "  coordinates {" + " ".join(f"({year_x(t):.3f},{m:.2f})" for t, m, k in med) + "};"]
    return "\n".join(L) + "\n"

if __name__ == "__main__":
    out = os.path.join(HERE, "un271_fig_block.tex")
    open(out, "w").write(block()); print("written", out)
