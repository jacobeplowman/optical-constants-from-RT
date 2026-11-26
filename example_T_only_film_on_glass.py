"""example_T_only_film_on_glass.py : fit a thin conducting film on glass from its transmittance T ONLY.

Use this route when the measured reflectance R cannot be trusted. Method, sources and limits: METHOD.md.

Order of work (times on a 2023 laptop):
  1. python substrate_nk_from_T_only.py       (a few seconds)
     bare-substrate T -> materials/example_glass_from_bare_T_only.csv   (n from the literature, k solved from T)
  2. python example_T_only_film_on_glass.py   (about 10 minutes; prints progress)
     film-on-substrate T -> Drude-Lorentz parameters of the film, results/example_T_only_film_on_glass/

As delivered, this file fits SIMULATED data whose true values are known (make_example_T_only_data.py):
film 60 nm, Ep 4.000 eV, Gamma 0.250 eV, eps_inf 5.50, screened plasma energy 1.635 eV.

For your own film: put your two CSV files in data/, set DATA_FILE and the column names in
substrate_nk_from_T_only.py (bare substrate) and here (film on substrate), set FILM_NM and ROUGHNESS_NM from an
independent thickness measurement (XRR, profilometer), give a new RUN_NAME, and run the two steps.
"""

import os

import plasmafit

RUN_NAME = "example_T_only_film_on_glass"

DATA_FILE = "example_T_only_film_on_glass.csv"  # any CSV with one header row, as it came from the instrument
EVERY_NTH_POINT = 1  # e.g. 5 = use every 5th point of data with 1 nm steps (5 times faster)
WAVELENGTH_COLUMN = "wavelength_nm"  # the column headers exactly as written in the CSV
WAVELENGTH_UNIT = "nm"  # nm, um, eV or cm-1
T_COLUMN = "T_percent"
R_COLUMN = None  # None = R is not fitted (T only)
VALUES_IN_PERCENT = True
FIT_RANGE_NM = (310, 2500)  # must lie inside the range of the substrate file

LIGHT_FROM = "top"  # "top" = light hits the film first; "bottom" = light enters through the glass
ANGLE_T_DEG = 0.0
ANGLE_R_DEG = 8.0  # only used for the R that the fit predicts

# IMPORTANT: with T only, the film thickness must come from another measurement and be FIXED (a number).
# T alone does not fix the thickness: see example_T_only_thickness_free.py and METHOD.md.
FILM_NM = 60.0
ROUGHNESS_NM = 0.0  # thickness of a 50 % film / 50 % air surface layer (0 = none)
GLASS_NM = 3.2e6  # the SAME number as THICKNESS_NM in substrate_nk_from_T_only.py (then an error in it cancels)

LAYERS = [
    # surface roughness: Bruggeman mix of air (above) and the film (below), 50 % each
    dict(name="surface_roughness", thickness_nm=ROUGHNESS_NM, coherent=True, ema_fraction_above=0.5),
    # the film. Lorentz oscillators are chosen by AUTO_LORENTZ below, so the list is left empty.
    dict(name="film", thickness_nm=FILM_NM, coherent=True, eps_inf=(1.0, 8.0), lorentz=[],
         drude=[dict(Ep_eV=(0.5, 7.0), gamma_eV=(0.02, 3.0))]),
    # the glass: n,k file written by substrate_nk_from_T_only.py (step 1)
    dict(name="glass", thickness_nm=GLASS_NM, coherent=False, nk_file="materials/example_glass_from_bare_T_only.csv"),
]
if ROUGHNESS_NM == 0:
    LAYERS = [L for L in LAYERS if L["name"] != "surface_roughness"]

# The code tries 0, 1, 2, ... Lorentz oscillators in the film and keeps the largest number that still improves the
# fit by more than 10 %.
AUTO_LORENTZ = dict(layer="film", max_oscillators=4, min_improvement=0.10)

# The bare-substrate measurement, plotted in data_check.png next to the substrate calculated from the n,k file.
BARE_SUBSTRATE_FILE = "example_T_only_bare_glass.csv"
CHECK_ONLY = False

WEIGHT_T = 1.0
WEIGHT_R = 1.0
N_STARTS = 3
DE_MAXITER = 300
DE_POPSIZE = 15
SEED = 1
CHECK_WITHOUT_DRUDE = True
EFFECTIVE_MASS = 1.0  # ASSUMED. Not used in the fit; it only converts Ep into a carrier density and a mobility.

if __name__ == "__main__":
    settings = {k: v for k, v in dict(globals()).items() if k.isupper()}
    settings["BASE_DIR"] = os.path.dirname(os.path.abspath(__file__))
    plasmafit.run_auto(settings)
