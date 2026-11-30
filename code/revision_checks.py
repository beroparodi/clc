"""Checks added in the revision (supplementary material: Exercises 3, 6, 10 and 11, the sections on 12P and
the 24-comet test, and the caption of Table S2).

1. Forecast test with a fixed activity index n = 2.5, 3, 3.5 and 4 (only m0 fitted on the first half),
   against the physical law and the empirical law with fitted n, for the 24 comets of forecast_test.py.
2. 12P/Pons-Brooks: both laws fitted to all 25 bins up to the end of 2023, and only from the outburst of
   July 2023 on (bins 8-24), with the forecasts for perihelion.
3. The switch-on distance r_1/2 as a second free constant besides m1 (universal shape of eta in x = r/r_1/2,
   Table II), for the six early bins of Hale-Bopp and the 25 bins of 12P.
4. A smaller grain term: the coma term eta r^-3 instead of eta r^-7/2 in Eq. (14) (7.5 instead of 8.75,
   limit n = 3, grains with n_v = 1), in the forecast test and in hindsight (one constant per comet).
5. The switch-on flag with the index of the whole comet, n = 7/2 - d ln(Phi)/d ln(r) (Eq. 15, nucleus
   included), against the index n_i of the ice alone that forecast_test.py uses.

Usage: python revision_checks.py        (needs numpy and scipy; run from this folder; takes a few minutes)"""
import os, sys
import numpy as np
from scipy.optimize import minimize_scalar
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import forecast_test as F
import model as M
from un271_model import eta

SETUP = dict(j=0, ap=20000.0, msun=-26.762)


def fixed_indices():
    data, rows = F.load(), F.run(verbose=False)
    info = {r[0]: r for r in rows}
    res = {nf: [] for nf in (2.5, 3.0, 3.5, 4.0)}; names = []
    for key in F.SAMPLE:
        if key == "un271":
            continue
        c = F.COMETS[key]; obs = sorted(data[key])
        J = np.array([o[0] for o in obs]); m = np.array([o[1] for o in obs]); s = np.array([o[2] for o in obs])
        pts = np.array([F.ephem(c, v) for v in J]); h = len(J) // 2; tr, te = np.arange(h), np.arange(h, len(J))
        for nf in res:
            m0 = F.fit_m0(pts[tr], m[tr], s[tr], nf)
            res[nf].append(F.rms(m[te] - F.empirical(pts[te], m0, nf)))
        names.append(c["name"])
    on = np.array([info[n][12] for n in names])
    phys = np.array([info[n][4] for n in names]); emp = np.array([info[n][5] for n in names])
    print(f"Forecast rms over {len(names)} comets: mean (median); switch-on comets ({on.sum()}); the others")
    print(f"  physical law      {phys.mean():.2f} ({np.median(phys):.2f}); {phys[on].mean():.2f}; {phys[~on].mean():.2f}")
    print(f"  empirical, n free {emp.mean():.2f} ({np.median(emp):.2f}); {emp[on].mean():.2f}; {emp[~on].mean():.2f}")
    for nf, v in res.items():
        v = np.array(v)
        print(f"  fixed n = {nf:3.1f}     {v.mean():.2f} ({np.median(v):.2f}); {v[on].mean():.2f}; {v[~on].mean():.2f}")


def fit1(c, pts, m, s, K, chi):
    f = lambda lk: np.sum(((m - M.mag(c, pts, [k * 10**lk for k in K], chi)) / s) ** 2)
    return minimize_scalar(f, bounds=(1, 11), method="bounded").x


def pons_brooks():
    c, J, pts, m, s = M.load("p12"); K, chi = [0, 0, 1], 1.0
    Pp = np.array([F.ephem(c, c["Tp"])]); idx = np.arange(len(J))
    print("\n12P/Pons-Brooks, forecasts for perihelion (the comet reached 4.5):")
    for sel, lab in ((idx < 25, "all 25 bins up to 2023 Dec"), ((idx >= 8) & (idx < 25), "from the outburst on (bins 8-24)")):
        m0, n = M.fit_emp(pts[sel], m[sel], s[sel]); lk = fit1(c, pts[sel], m[sel], s[sel], K, chi)
        phys = M.mag(c, Pp, [k * 10**lk for k in K], chi)[0]; emp = M.emp(Pp, m0, n)[0]
        chi2 = np.sum(((m[sel] - M.mag(c, pts[sel], [k * 10**lk for k in K], chi)) / s[sel]) ** 2)
        fx = {nf: F.empirical(Pp, F.fit_m0(pts[sel], m[sel], s[sel], nf), nf)[0] for nf in (3.5, 4.0)}
        print(f"  {lab:34s} r {pts[sel, 0].max():.2f}-{pts[sel, 0].min():.2f} au: empirical n = {n:.2f} -> {emp:.2f}; "
              f"water -> {phys:.2f} (chi2 {chi2:.0f}, {sel.sum() - 1} dof); n = 3.5 -> {fx[3.5]:.2f}; n = 4 -> {fx[4.0]:.2f}")


def r_half(key, sel_fn, label):
    """Fit m1 and r_1/2, with the shape of eta taken from water at the subsolar point scaled to r_1/2."""
    data = F.load(); c = F.COMETS[key]; obs = sorted(data[key])
    J = np.array([o[0] for o in obs]); m = np.array([o[1] for o in obs]); s = np.array([o[2] for o in obs])
    pts = np.array([F.ephem(c, v) for v in J]); sel = sel_fn(J, c)
    r, D, al = pts[sel, 0], pts[sel, 1], pts[sel, 2]; mm, ss = m[sel], s[sel]
    mN = c["HN"] + 5 * np.log10(r * D) + 0.04 * al
    grid, chi2 = np.exp(np.linspace(np.log(0.5), np.log(500), 140)), []
    for rh in grid:
        et = np.maximum(np.array([eta(rv * 3.33 / rh, "H2O", 1.0) for rv in r]), 1e-30)
        def f(m1):
            mC = m1 + 5 * np.log10(D) + 8.75 * np.log10(r) - 2.5 * np.log10(et)
            return np.sum(((mm + 2.5 * np.log10(10**(-0.4 * mN) + 10**(-0.4 * mC))) / ss) ** 2)
        chi2.append(minimize_scalar(f, bounds=(-10, 25), method="bounded").fun)
    chi2 = np.array(chi2); i = np.argmin(chi2); dof = sel.sum() - 2
    ok = grid[chi2 <= chi2[i] + max(1.0, chi2[i] / dof)]      # one standard deviation, chi2 scaled if poor
    print(f"  {label:44s} {sel.sum():2d} bins, r {r.min():.2f}-{r.max():.2f} au: r_1/2 = {grid[i]:.2f} au "
          f"({ok.min():.2f}-{ok.max():.2f}); chi2 {chi2[i]:.0f} for {dof} dof")


def limit_three():
    from un271_model import eta as eta_
    std = F.model
    def make(p):
        def model(c, pts, x, chi, lk, setup):
            HN, beta, j, ap, msun = c["HN"], 0.04, setup["j"], setup["ap"], setup["msun"]
            mu = 10**lk * (ap * F.ARCSEC / (4 * F.AU_CM) if j == 1 else ap * 1e5 / (4 * F.AU_CM**2)) * 10**(0.4 * (HN - msun))
            r, D, al = pts[:, 0], pts[:, 1], pts[:, 2]
            et = np.array([eta_(rv, x, chi) for rv in r]); ph = al * beta
            return HN + 5 * np.log10(r * D) + ph - 2.5 * np.log10(1 + mu * et * r**(-p) * D**j * 10**(0.4 * ph))
        return model
    print("\nLimit of the coma index (forecast rms: mean (median); switch-on; others | hindsight, one constant):")
    for p, lab in ((1.5, "7/2, Eq. (14) as derived"), (1.0, "3, 7.5 instead of 8.75")):
        F.model = make(p)
        rows = [r for r in F.run(verbose=False) if "UN271" not in r[0]]
        f = np.array([r[4] for r in rows]); h = np.array([r[7] for r in rows]); on = np.array([r[12] for r in rows])
        print(f"  limit {lab:26s} {f.mean():.2f} ({np.median(f):.2f}); {f[on].mean():.2f}; {f[~on].mean():.2f} | {h.mean():.2f}")
    F.model = std


def flag_with_nucleus():
    data = F.load()
    def n_comet(r, x, chi, mu, h=1e-3):          # Phi = eta + psi r^3/2 with psi = 1/mu, up to a constant factor
        Phi = lambda rr: mu * eta(rr, x, chi) + rr**1.5
        return 3.5 - (np.log(Phi(r * (1 + h))) - np.log(Phi(r * (1 - h)))) / (np.log(1 + h) - np.log(1 - h))
    print("\nSwitch-on flag (n_max > 4.5 on the first half): ice alone n_i against the whole comet n (Eq. 15)")
    same = 0; total = 0
    for key in F.SAMPLE:
        if key == "un271":
            continue
        c = F.COMETS[key]; obs = sorted(data[key])
        J = np.array([o[0] for o in obs]); m = np.array([o[1] for o in obs]); s = np.array([o[2] for o in obs])
        pts = np.array([F.ephem(c, v) for v in J]); tr = np.arange(len(J) // 2)
        x, chi, lk, _ = F.best_case(c, pts[tr], m[tr], s[tr], SETUP)
        mu = 10**lk * (SETUP["ap"] * 1e5 / (4 * F.AU_CM**2)) * 10**(0.4 * (c["HN"] - SETUP["msun"]))
        ni = max(F.n_local(rv, x, chi) for rv in pts[tr, 0]); nc = max(n_comet(rv, x, chi, mu) for rv in pts[tr, 0])
        total += 1; same += (ni > F.N_SWITCH) == (nc > F.N_SWITCH)
        if ni > F.N_SWITCH or nc > F.N_SWITCH:
            print(f"  {c['name']:30s} n_i {ni:5.2f}   n {nc:5.2f}")
    print(f"  same flag for {same} of {total} comets")


if __name__ == "__main__":
    fixed_indices()
    pons_brooks()
    print("\nSwitch-on distance as a free constant (compare Table I: water 3.33/1.66, CO2 13.2/6.61, CO 202/101 au):")
    r_half("hb", lambda J, c: np.arange(len(J)) < 6, "Hale-Bopp, six early bins")
    r_half("p12", lambda J, c: np.arange(len(J)) < 25, "12P/Pons-Brooks, 25 bins up to 2023 Dec")
    limit_three()
    flag_with_nucleus()
