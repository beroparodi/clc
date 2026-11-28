"""Checks of the closed-form index n_Q = 2 gamma / [4 - (4 - gamma) eta] against a numerical
derivative of ln Z(T(r)) for CO, CO2, H2O (subsolar and isothermal), and key numbers."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import un271_model as U
from scipy.optimize import brentq
for x in ("CO", "CO2", "H2O"):
    A, B, mu = U.ICES[x]
    print(f"{x}: A={A:.3g} Pa B={B:.1f} K L={U.latent(x):.3e} J/kg")
    for chi in (1.0, 0.25):
        def nQ_num(r, h=1e-4):
            z1 = U.balance(r*np.exp(-h), x, chi)[1]; z2 = U.balance(r*np.exp(h), x, chi)[1]
            return -(np.log(z2) - np.log(z1)) / (2*h)
        def nQ_cf(r):
            T, z, e = U.balance(r, x, chi); g = B / T - 0.5
            return 2*g / (4 - (4 - g)*e), T, e, g
        # distance where eta = 1/2
        rh = brentq(lambda r: U.eta(r, x, chi) - 0.5, 0.05, 2000)
        out = []
        for r in (1, 3, 5, 10, 20):
            n, T, e, g = nQ_cf(r); out.append(f"r={r}: T={T:.0f} eta={e:.3f} gamma={g:.1f} nQ={n:.2f} (num {nQ_num(r):.2f})")
        print(f"  chi={chi}: eta=1/2 at r={rh:.2f} au;  " + "; ".join(out))
