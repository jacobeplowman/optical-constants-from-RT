"""run_fit.py : THE FILE YOU EDIT. Fits a Drude plasma frequency to measured T and/or R of a layer stack.

How to use:
  1. Put your data file (CSV) into the folder  data/
  2. Edit the SETTINGS below (file name, column names, layers).
  3. Run:   python run_fit.py
  4. Look in  results/<RUN_NAME>/  : fit.png, parameters.txt, parameters.json, fit_curves.csv, nk_<layer>.csv
     (an existing results folder is never overwritten: the new one gets _2, _3, ...)

As delivered, this file fits the SIMULATED example data (data/example_synthetic_TCO_on_glass.csv), whose true
values are known (see make_example_data.py): Ep 1.900 eV, Gamma 0.110 eV, eps_inf 3.80, thickness 250 nm.
"""
import os

import plasmafit

# =====================================================================================================================
# SETTINGS
# =====================================================================================================================
RUN_NAME = "example_1_synthetic_TCO_on_glass"     # name of the folder made inside results/

# ---- data: one CSV file in data/, one header row, one column of wavelength and one column each for T and R ----------
DATA_FILE = "example_synthetic_TCO_on_glass.csv"
WAVELENGTH_COLUMN = "wavelength_nm"               # the column header exactly as written in the file
WAVELENGTH_UNIT = "nm"                            # "nm", "um", "eV" or "cm-1"
T_COLUMN = "T_percent"                            # None if you have no transmission data
R_COLUMN = "R_percent"                            # None if you have no reflection data
VALUES_IN_PERCENT = True                          # True: 0-100.  False: 0-1
FIT_RANGE_NM = None                               # None = all points, or e.g. (400, 2500)

# ---- how it was measured -------------------------------------------------------------------------------------------
LIGHT_FROM = "top"                                # "top" = light hits the FIRST layer in LAYERS first; "bottom" = the last
ANGLE_T_DEG = 0.0                                 # angle of incidence of the transmission measurement
ANGLE_R_DEG = 8.0                                 # angle of incidence of the reflection measurement (often 8 deg)

# ---- the layer stack, top to bottom. Air is above the first layer and below the last ---------------------------------
# RULE: a number          = fixed value
#       a tuple (lo, hi)  = FITTED between these bounds
# Each layer needs: name, thickness_nm, coherent (True = thin film with interference, False = thick substrate),
# and ONE way to give its optical constants:
#   (a) oscillator model:  eps_inf, lorentz=[...], drude=[...]     <- the film whose plasma frequency you want
#   (b) constant index:    n, k
#   (c) a table:           nk_file="materials/<file>.csv"  (columns wavelength_nm, n, k)
#   (d) roughness layer:   ema_fraction_above=0.5  (Bruggeman mix of the layer above and the layer below)
LAYERS = [
    dict(
        name="film",
        thickness_nm=(150, 400),                   # fitted. Write e.g. 250.0 to fix it (recommended if you measured it)
        coherent=True,
        eps_inf=(1.0, 8.0),                        # high-frequency dielectric constant
        lorentz=[                                  # interband / UV absorption. Add or delete oscillators as needed
            dict(strength=(0.0, 5.0), E0_eV=(3.5, 8.0), gamma_eV=(0.01, 3.0)),
        ],
        drude=[                                    # free carriers. Ep_eV = plasma energy (unscreened) = hbar * omega_p
            dict(Ep_eV=(0.3, 4.0), gamma_eV=(0.01, 1.0)),
        ],
    ),
    dict(name="glass", thickness_nm=1.1e6, coherent=False, n=1.52, k=0.0),
]

# ---- optional: let the code choose the NUMBER of Lorentz oscillators (see example_4_auto_number_of_oscillators.py) ---
# None = use exactly the oscillators written in LAYERS above.
# dict(layer="film", max_oscillators=4, min_improvement=0.10) = try 0..4 oscillators in that layer, each with the
# same wide bounds, and keep the smallest number after which one more lowers the rms by less than 10 %.
AUTO_LORENTZ = None

# ---- data check before the fit --------------------------------------------------------------------------------------
# Every run first prints a check of the data and saves data_check.png: measured T, R and T + R of the sample, and the
# R and T of the substrate alone calculated from the fixed layers in LAYERS.
# BARE_SUBSTRATE_FILE: a measurement of the BARE substrate (file in the data folder, same columns and units as
#   DATA_FILE). It is then plotted next to the calculated substrate curves and the differences are printed. None = no file.
# CHECK_ONLY = True: do only this check (a few seconds) and stop, so you can look at the plot before fitting.
BARE_SUBSTRATE_FILE = None
CHECK_ONLY = False

# ---- fit settings (the defaults are usually fine) -------------------------------------------------------------------
WEIGHT_T = 1.0                                    # relative weight of the T data
WEIGHT_R = 1.0                                    # relative weight of the R data
N_STARTS = 3                                      # independent fits from different random starts (compare them!)
DE_MAXITER = 300                                  # generations of the global search (more = slower, more thorough)
DE_POPSIZE = 15                                   # population per fitted parameter
SEED = 1                                          # random seed, so a rerun gives the same answer
# After the fit, fit again with the Drude term deleted. If the fit is hardly worse without it, the data do not
# need a plasma frequency. Costs one extra fit; set False to skip.
CHECK_WITHOUT_DRUDE = True
# m*/m_e of the carriers, a number YOU supply (ASSUMED here). NOT used in the fit: it only converts the fitted Ep
# into a carrier density and a mobility in parameters.txt.
EFFECTIVE_MASS = 0.35

# =====================================================================================================================
# no need to edit below this line
# =====================================================================================================================
if __name__ == "__main__":
    settings = {k: v for k, v in dict(globals()).items() if k.isupper()}
    settings["BASE_DIR"] = os.path.dirname(os.path.abspath(__file__))
    if settings.get("AUTO_LORENTZ"):
        plasmafit.run_auto(settings)
    else:
        plasmafit.run(settings)
