"""Makes the SIMULATED (not measured) data of the T-only example, from KNOWN parameters, with random noise added:

    data/example_T_only_bare_glass.csv       bare 3.2 mm glass
    data/example_T_only_film_on_glass.csv    a 60 nm conducting film on the same glass

The T-only example (substrate_nk_from_T_only.py, then example_T_only_film_on_glass.py) uses only the T columns and
must get the known values back. The R columns are written too, so that the R the fit PREDICTS can be compared with
the R of the known film.

Known ("true") values used here:
    film:  thickness 60 nm, eps_inf 5.50, Drude Ep 4.000 eV, Gamma 0.250 eV,
           Lorentz oscillators (strength, E0, width): (0.30, 1.70 eV, 1.00 eV) and (0.25, 4.20 eV, 2.30 eV)
           -> eps1 of this film crosses zero at the energy printed when this script runs (the screened plasma energy)
    glass: 3.2 mm, n and k of materials/soda_lime_glass_clear_Rubin1985.csv (thick, no interference)
    T at normal incidence, R at 8 degrees, light enters from the film side, unpolarised
    noise: Gaussian, standard deviation 0.1 % absolute on T and 0.3 % absolute on R (seed 2026)
"""
import os

import numpy as np
import pandas as pd

import plasmafit as pf

HERE = os.path.dirname(os.path.abspath(__file__))
GLASS = dict(name="glass", thickness_nm=3.2e6, coherent=False, nk_file="materials/soda_lime_glass_clear_Rubin1985.csv")
TRUE_FILM = dict(name="film", thickness_nm=60.0, coherent=True, eps_inf=5.50,
                 lorentz=[dict(strength=0.30, E0_eV=1.70, gamma_eV=1.00), dict(strength=0.25, E0_eV=4.20, gamma_eV=2.30)],
                 drude=[dict(Ep_eV=4.000, gamma_eV=0.250)])

if __name__ == "__main__":
    lam = np.arange(310.0, 2500.1, 5.0)
    rng = np.random.default_rng(2026)
    for name, layers in (("example_T_only_bare_glass.csv", [GLASS]), ("example_T_only_film_on_glass.csv", [TRUE_FILM, GLASS])):
        T = pf.model_RT(layers, lam, angle_deg=0.0, base_dir=HERE)[1] + rng.normal(0, 0.001, len(lam))
        R = pf.model_RT(layers, lam, angle_deg=8.0, base_dir=HERE)[0] + rng.normal(0, 0.003, len(lam))
        out = os.path.join(HERE, "data", name)
        pd.DataFrame({"wavelength_nm": lam, "T_percent": np.round(100 * T, 4), "R_percent": np.round(100 * R, 4)}).to_csv(out, index=False)
        print("wrote", out)
    E = np.linspace(0.05, 10.0, 199001)
    e1 = pf.drude_lorentz_eps(E, 5.50, [(0.30, 1.70, 1.00), (0.25, 4.20, 2.30)], [(4.000, 0.250)]).real
    i = np.where((e1[:-1] < 0) & (e1[1:] >= 0))[0][0]
    print("true screened plasma energy (eps1 = 0 crossing of the known film): %.4f eV = %.0f nm" % (E[i], 1239.84 / E[i]))
