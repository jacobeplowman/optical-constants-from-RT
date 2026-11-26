"""Makes data/example_synthetic_TCO_on_glass.csv: SIMULATED (not measured) T and R of a conducting-oxide-like film on
glass, from KNOWN parameters, with random noise added. Example 1 fits this file and must get the known values back.

Known ("true") values used here:
    film: thickness 250 nm, eps_inf 3.80, one Lorentz oscillator (strength 0.60, E0 4.80 eV, gamma 0.50 eV),
          Drude Ep 1.900 eV, Gamma 0.110 eV
    substrate: 1.1 mm glass, n = 1.52, k = 0 (thick, no interference)
    T at normal incidence, R at 8 degrees, light enters from the film side, unpolarised
    noise: Gaussian, standard deviation 0.3 % absolute on T and on R (seed 12345)
"""
import os

import numpy as np
import pandas as pd

import plasmafit as pf

HERE = os.path.dirname(os.path.abspath(__file__))
TRUE_LAYERS = [
    dict(name="film", thickness_nm=250.0, coherent=True, eps_inf=3.80,
         lorentz=[dict(strength=0.60, E0_eV=4.80, gamma_eV=0.50)],
         drude=[dict(Ep_eV=1.900, gamma_eV=0.110)]),
    dict(name="glass", thickness_nm=1.1e6, coherent=False, n=1.52, k=0.0),
]

if __name__ == "__main__":
    lam = np.arange(300.0, 2500.1, 5.0)
    T = pf.model_RT(TRUE_LAYERS, lam, angle_deg=0.0)[1]
    R = pf.model_RT(TRUE_LAYERS, lam, angle_deg=8.0)[0]
    rng = np.random.default_rng(12345)
    T = T + rng.normal(0, 0.003, len(lam))
    R = R + rng.normal(0, 0.003, len(lam))
    out = os.path.join(HERE, "data", "example_synthetic_TCO_on_glass.csv")
    pd.DataFrame({"wavelength_nm": lam, "T_percent": np.round(100 * T, 4), "R_percent": np.round(100 * R, 4)}).to_csv(out, index=False)
    print("wrote", out)
