"""example_T_only_thickness_free.py : the same T-only fit as example_T_only_film_on_glass.py, but with the film
thickness FREE between 20 and 150 nm instead of fixed at its known value (60 nm).

Purpose: to show what T alone can and cannot determine. Compare the thickness and the plasma energy this run finds
with the known values (60 nm, Ep 4.000 eV, screened 1.635 eV) and with the fixed-thickness run. Results: METHOD.md.

Run after substrate_nk_from_T_only.py:   python example_T_only_thickness_free.py   (about 15 minutes)
"""

import os

import plasmafit

import example_T_only_film_on_glass as base

if __name__ == "__main__":
    settings = {k: v for k, v in vars(base).items() if k.isupper()}
    settings["RUN_NAME"] = "example_T_only_thickness_free"
    for L in settings["LAYERS"]:
        if L["name"] == "film":
            L["thickness_nm"] = (20.0, 150.0)
    settings["BASE_DIR"] = os.path.dirname(os.path.abspath(__file__))
    plasmafit.run_auto(settings)
