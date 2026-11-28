"""Whole apparitions in hindsight (supplementary material, Sec. "A forecast test with 24 comets", last
paragraph; paper, Sec. VII).

For the comets of the forecast test that have passed perihelion, both laws are fitted separately before
and after perihelion: the empirical law, Eq. (2), with m0 and n for each arc, and the physical law,
Eq. (14), with one constant for each arc and the ice and heat spread chosen on all points (as in
forecast_test.py).  Printed: the rms of each comet, the fitted indices, the mean and median rms, and how
often each law fits better (by more than 0.05 mag).

Then the same with grain speeds set by gas drag, v ~ (Q_g v_gas)^(1/2) with v_gas ~ r^-1/2, so that
F_C Delta^2 ~ eta^(1/2) r^(-11/4) instead of eta r^(-7/2): the hindsight fits and the forecast test
(first half fitted, second half forecast), each against the standard law.

Usage: python hindsight_arcs.py        (needs numpy and scipy; run from this folder)"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import forecast_test as F
from un271_model import eta

SETUP = dict(j=0, ap=20000.0, msun=-26.762)
STANDARD = F.model


def model_drag(c, pts, x, chi, lk, setup):
    """Eq. (14) with grain speeds set by gas drag: the coma term eta r^-3/2 becomes eta^1/2 r^-3/4."""
    HN, beta, j, ap, msun = c["HN"], 0.04, setup["j"], setup["ap"], setup["msun"]
    mu = 10**lk * (ap * 1e5 / (4 * F.AU_CM**2)) * 10**(0.4 * (HN - msun))
    r, D, al = pts[:, 0], pts[:, 1], pts[:, 2]
    et = np.array([eta(rv, x, chi) for rv in r])
    ph = al * beta
    return HN + 5 * np.log10(r * D) + ph - 2.5 * np.log10(1 + mu * et**0.5 * r**-0.75 * D**j * 10**(0.4 * ph))


def comets():
    data = F.load()
    for key in F.SAMPLE:
        if key == "un271":
            continue
        c = F.COMETS[key]
        obs = sorted(data[key])
        J = np.array([o[0] for o in obs]); m = np.array([o[1] for o in obs]); s = np.array([o[2] for o in obs])
        pts = np.array([F.ephem(c, v) for v in J])
        yield c, J, m, s, pts


def hindsight(c, J, m, s, pts):
    """rms of both laws fitted separately before and after perihelion (None if an arc has < 3 points)."""
    pre, post = J < c["Tp"], J >= c["Tp"]
    if pre.sum() < 3 or post.sum() < 3:
        return None
    x, chi, _, _ = F.best_case(c, pts, m, s, SETUP)
    phys, emp, ns = np.empty_like(m), np.empty_like(m), []
    for sel in (pre, post):
        lk, _ = F.fit_K(c, pts[sel], m[sel], s[sel], x, chi, SETUP)
        phys[sel] = F.model(c, pts[sel], x, chi, lk, SETUP)
        m0, n = F.fit_empirical(pts[sel], m[sel], s[sel])
        emp[sel] = F.empirical(pts[sel], m0, n)
        ns.append(n)
    return dict(ice=x + ("" if chi == 1 else " iso"), phys=F.rms(m - phys), emp=F.rms(m - emp), n=ns,
                arcs=[(F.rms((m - phys)[sel]), F.rms((m - emp)[sel])) for sel in (pre, post)])


def forecast(c, J, m, s, pts):
    """forecast rms of the physical law on the second half, fitted on the first half."""
    h = len(J) // 2
    tr, te = np.arange(h), np.arange(h, len(J))
    x, chi, lk, _ = F.best_case(c, pts[tr], m[tr], s[tr], SETUP)
    return F.rms(m[te] - F.model(c, pts[te], x, chi, lk, SETUP))


def main():
    rows = []
    for c, J, m, s, pts in comets():
        r = hindsight(c, J, m, s, pts)
        if r is None:
            print(f"{c['name']:32s} skipped: has not passed perihelion")
            continue
        rows.append((c["name"], r))
    print(f"\n{'comet':32s} ice        rms: physical  empirical   n before  n after")
    for name, r in rows:
        print(f"{name:32s} {r['ice']:9s} {r['phys']:14.2f} {r['emp']:10.2f} {r['n'][0]:10.1f} {r['n'][1]:8.1f}")
    P = np.array([r["phys"] for _, r in rows]); E = np.array([r["emp"] for _, r in rows])
    print(f"\n{len(rows)} comets: mean (median) rms {P.mean():.2f} ({np.median(P):.2f}) mag physical, "
          f"{E.mean():.2f} ({np.median(E):.2f}) mag empirical")
    print(f"empirical better by > 0.05 mag: {np.sum(E < P - 0.05)}, equal: {np.sum(abs(E - P) <= 0.05)}, "
          f"physical better: {np.sum(P < E - 0.05)}")
    npre = [r["n"][0] for _, r in rows]; npost = [r["n"][1] for _, r in rows]
    print(f"fitted n: median {np.median(npre):.2f} before, {np.median(npost):.2f} after perihelion")

    print("\nGrain speeds set by gas drag (F_C Delta^2 ~ eta^1/2 r^-11/4) against the standard law:")
    print(f"{'comet':32s} hindsight rms: standard  drag     forecast rms: standard  drag")
    hs, hd, fs, fd = [], [], [], []
    for c, J, m, s, pts in comets():
        F.model = STANDARD
        a, fa = hindsight(c, J, m, s, pts), forecast(c, J, m, s, pts)
        F.model = model_drag
        b, fb = hindsight(c, J, m, s, pts), forecast(c, J, m, s, pts)
        F.model = STANDARD
        fs.append(fa); fd.append(fb)
        if a is not None:
            hs.append(a["phys"]); hd.append(b["phys"])
        ha = f"{a['phys']:5.2f} {b['phys']:7.2f}" if a is not None else "    -       -"
        print(f"{c['name']:32s} {ha:>23s} {fa:22.2f} {fb:6.2f}")
    print(f"mean hindsight rms: {np.mean(hs):.2f} standard, {np.mean(hd):.2f} drag ({len(hs)} comets); "
          f"mean forecast rms: {np.mean(fs):.2f} standard, {np.mean(fd):.2f} drag ({len(fs)} comets)")


if __name__ == "__main__":
    main()
