"""C/2014 UN271: the table of the COBS consistency check (supplementary material, Sec. S7).
COBS CCD magnitudes converted to r' in a 6" radius aperture (cobs_un271.to_rprime_6) for a coma flux
~ rho^gamma, gamma = 1 (steady coma) and the profile measured from one observer's apertures; monthly
medians of at least three values from 2024 June on (dated at the median time); rms and mean offset of the
medians about the CO2 (subsolar) and CO forecasts anchored on the 2024 point, and about Eq. (1) with m0
and n fitted through the two professional points.  Also the calibration of the filtered observer.
Usage: python un271_cobs_table.py   (the last line printed is the Eq. (1) curve of Fig. 2, x = year - 2020)"""
import sys, os, numpy as np
from datetime import datetime
from collections import defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import un271_model as U
import cobs_un271 as C
from un271_orbit import ephem

rows = C.load()
sc = C.scenarios()
GAM = 0.57

def monthly(gamma):
    mon = defaultdict(list)
    for r in rows:
        p = C.to_rprime_6(r, gamma)
        if p is not None and p[0] >= datetime(2024, 6, 1): mon[(p[0].year, p[0].month)].append((p[0], p[1]))
    out = []
    for key in sorted(mon):
        v = mon[key]
        if len(v) < 3: continue
        ts = sorted(t for t, m in v); ms = np.array([m for t, m in v]); n = len(ts)
        tm = ts[n // 2] if n % 2 else ts[n // 2 - 1] + (ts[n // 2] - ts[n // 2 - 1]) / 2
        out.append((tm, float(np.median(ms)), n))
    return out

def eq1_two_point():
    """Eq. (1), m = m0 + 5 lg D + 2.5 n lg r, through the two professional points."""
    e1, e2 = U.epoch_values(U.EP1), U.epoch_values(U.EP2)      # magnitudes as quoted (two decimals)
    y1, y2 = round(e1["m"], 2) - 5 * np.log10(e1["D"]), round(e2["m"], 2) - 5 * np.log10(e2["D"])
    n = (y1 - y2) / (2.5 * np.log10(e1["r"] / e2["r"])); m0 = y2 - 2.5 * n * np.log10(e2["r"])
    return m0, n

def eq1(t, m0, n):
    g = ephem(t); return m0 + 5 * np.log10(g["D"]) + 2.5 * n * np.log10(g["r"])

if __name__ == "__main__":
    m0, n = eq1_two_point()
    e1 = U.epoch_values(U.EP1)
    print(f"first epoch {U.EP1['date']:%Y-%m-%d}: r = {e1['r']:.2f} au, m = {e1['m']:.2f}; "
          f"Eq. (1) through the two points: m0 = {m0:.2f}, n = {n:.2f}")
    tp = datetime(2031, 1, 26, 9, 46)      # perihelion (Tp of forecast_test.py)
    for name, f in (("CO2", sc["CO2"]), ("CO2 hemi", sc["CO2 hemi"]), ("CO", sc["CO"])):
        print(f"  {name:9s}: at perihelion {C.forecast(tp, f):.2f}")
    print(f"  Eq. (1)  : at perihelion {eq1(tp, m0, n):.2f}")
    # brightest point of each forecast near perihelion
    ts = [datetime(2030, 6, 1) + (datetime(2032, 6, 1) - datetime(2030, 6, 1)) * i / 400 for i in range(401)]
    for name, f in (("CO2", sc["CO2"]), ("CO2 hemi", sc["CO2 hemi"]), ("CO", sc["CO"])):
        v = [C.forecast(t, f) for t in ts]; i = int(np.argmin(v))
        print(f"  {name:9s}: brightest {v[i]:.2f} on {ts[i]:%Y-%m-%d}")
    v = [eq1(t, m0, n) for t in ts]; i = int(np.argmin(v))
    print(f"  Eq. (1)  : brightest {v[i]:.2f} on {ts[i]:%Y-%m-%d}")
    for gamma in (1.0, GAM):
        med = monthly(gamma)
        print(f"\ngamma = {gamma}: {len(med)} monthly medians ({sum(x[2] for x in med)} magnitudes), "
              f"{med[0][0]:%Y-%m} to {med[-1][0]:%Y-%m}")
        for name, fc in (("CO2 subsolar", lambda t: C.forecast(t, sc["CO2"])),
                         ("CO", lambda t: C.forecast(t, sc["CO"])),
                         (f"Eq. (1) n={n:.2f}", lambda t: eq1(t, m0, n))):
            res = np.array([m - fc(t) for t, m, k in med])
            print(f"  {name:16s}: rms {np.sqrt(np.mean(res**2)):.2f}, mean offset {np.mean(res):+.2f}")
    # calibration of the filtered observer MAS01 against the professional points moved along the CO2 curve
    print()
    for (tp, mp), tf in (((U.EP1["date"], round(e1["m"], 2)), datetime(2022, 1, 25)),
                         ((datetime(2024, 2, 15), 17.38), datetime(2023, 12, 9))):
        exp_ = mp + C.forecast(tf, sc["CO2"]) - C.forecast(tp, sc["CO2"]); out = []
        for g in (1.0, GAM):
            v = [p[1] for p in (C.to_rprime_6(r, g) for r in rows)
                 if p is not None and p[2] == "MAS01" and p[0].date() == tf.date()]
            out.append(f"gamma {g}: {min(v) - exp_:+.2f} to {max(v) - exp_:+.2f}")
        print(f"calibration {tf.date()}: professional {mp} moved to it = {exp_:.2f}; MAS01 minus it, " + "; ".join(out))
    # Eq. (1) curve of the UN271 panel of Fig. 2 (x = year - 2020, every quarter year), as in un271_fig_block.tex
    def date(x):
        y = 2020 + x; Y = int(y); n_days = (datetime(Y + 1, 1, 1) - datetime(Y, 1, 1)).days
        return datetime(Y, 1, 1) + (y - Y) * n_days * (datetime(2000, 1, 2) - datetime(2000, 1, 1))
    print("\\addplot[black, dashdotted, line width=0.8pt] coordinates {" +
          " ".join(f"({x:.3f},{eq1(date(x), m0, n):.3f})" for x in np.arange(1.5, 12.51, 0.25)) + "};")
