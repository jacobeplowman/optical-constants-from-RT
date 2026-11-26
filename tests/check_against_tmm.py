"""Check that plasmafit.stack_RT gives the same R and T as the independent 'tmm' package (S. Byrnes).

Three stacks: (1) absorbing Drude film on a thick (incoherent) glass slab, normal incidence;
(2) the same at 30 degrees, unpolarised; (3) two coherent films + incoherent slab + coherent film on the back, 20 degrees.
Needs:  pip install tmm     Run:  python tests/check_against_tmm.py
"""
import os
import sys

import numpy as np
import tmm

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import plasmafit as pf  # noqa: E402

lam = np.linspace(300, 2500, 111)
E = pf.HC_EV_NM / lam
film = np.sqrt(pf.drude_lorentz_eps(E, 3.9, [(1.2, 5.0, 0.6)], [(1.8, 0.12)]))
film2 = np.sqrt(pf.drude_lorentz_eps(E, 2.1, [(0.8, 7.0, 0.3)], []))
glass = np.full(lam.shape, 1.52 + 2e-7j)

cases = [
    ("Drude film / thick glass, 0 deg", [film, glass], [180.0, 1.0e6], [True, False], 0.0),
    ("Drude film / thick glass, 30 deg", [film, glass], [180.0, 1.0e6], [True, False], 30.0),
    ("2 films / thick glass / film, 20 deg", [film2, film, glass, film2], [60.0, 120.0, 0.7e6, 90.0], [True, True, False, True], 20.0),
]
worst = 0.0
for name, nks, ds, coh, ang in cases:
    R, T = pf.stack_RT(nks, ds, coh, lam, ang)
    Rr, Tr = np.zeros(len(lam)), np.zeros(len(lam))
    for i, w in enumerate(lam):
        n_list = [1.0] + [nk[i] for nk in nks] + [1.0]
        d_list = [np.inf] + ds + [np.inf]
        c_list = ["i"] + ["c" if c else "i" for c in coh] + ["i"]
        for pol in "sp":
            o = tmm.inc_tmm(pol, n_list, d_list, c_list, np.radians(ang), w)
            Rr[i] += o["R"] / 2
            Tr[i] += o["T"] / 2
    dR, dT = np.abs(R - Rr).max(), np.abs(T - Tr).max()
    worst = max(worst, dR, dT)
    print("%-40s max |dR| = %.2e   max |dT| = %.2e" % (name, dR, dT))
print("PASS" if worst < 1e-5 else "FAIL", "(largest difference %.2e; R and T are fractions 0-1)" % worst)
