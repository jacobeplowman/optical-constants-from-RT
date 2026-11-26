# optical-constants-from-RT

Optical constants (n, k) and Drude plasma energy of thin films from measured reflectance R and transmittance T.

A layer stack (film on a thick substrate, with optional roughness and extra layers) is calculated with the
transfer-matrix method, and a Drude-Lorentz model of the film is fitted to T and/or R. The substrate can be taken
from a measurement of the bare substrate. If R cannot be trusted, substrate and film can be done from T only.

Written by Jacob Plowman (University of Liverpool), November 2026. Licence: MIT. To cite: `CITATION.cff`.

**Method, published sources, tests and limits: [`METHOD.md`](METHOD.md).**

All data in this repository are simulated from known parameters. No measured data are included.

## Quick start

1. Set up Python and the packages once (section "Setup from scratch" below, about 10 minutes).
2. Test that it works on your computer (about 3 minutes): `python run_fit.py`
   This fits simulated example 1 and writes `results/example_1_synthetic_TCO_on_glass_2/`.
   It must print `plasma energy Ep (unscreened) = 1.9021 +- 0.0012 eV`.
3. For your own data: put your CSV in `data/`, copy `run_fit.py` to e.g. `run_my_sample.py`, edit the SETTINGS
   block at the top (file name, column names, layers), run it.
4. Results appear in `results/<RUN_NAME>/`. An existing results folder is never overwritten.

If your measured R is not usable, go to "Substrate and film from T only" below.

## Setup from scratch (a computer with no Python)

Tested on 18 Nov 2026 on Windows 11 with Python 3.9.25 in a new, empty environment: numpy 2.0.2, scipy 1.13.1,
pandas 2.3.3, matplotlib 3.9.4, tmm 0.2.0. Any Python from 3.9 up should work; Mac and Linux were not tested.

1. Install Python: download it from https://www.python.org/downloads/ and run the installer.
   On Windows tick **"Add python.exe to PATH"** on the first screen of the installer.
2. Get the code: on the GitHub page click **Code**, then **Download ZIP**, and unzip it somewhere, e.g. your
   Documents folder (or `git clone` the repository).
3. Open a terminal **in the unzipped folder**:
   - Windows: open the folder in File Explorer, click the address bar, type `cmd`, press Enter.
   - Mac: open Terminal, type `cd ` (with a space), drag the folder onto the window, press Enter.
4. Make a private environment for this package and install the four packages it needs (needs internet, about 2 minutes):

   Windows:

       python -m venv .venv
       .venv\Scripts\activate
       pip install -r requirements.txt

   Mac / Linux:

       python3 -m venv .venv
       source .venv/bin/activate
       pip install -r requirements.txt

5. Check the installation (a few seconds; must end with `PASS`):

       python tests/check_against_tmm.py

6. Run the example (about 3 minutes): `python run_fit.py`

Every later time: open the terminal in the folder, activate the environment again (the `activate` line from
step 4), then run your script. If you use Anaconda instead, `conda create -n plasmafit python=3.11` then
`conda activate plasmafit` replaces the two venv lines; the `pip install` line stays the same.

If something fails:
- `python is not recognized`: Python is not on the PATH. Reinstall it with the tick box from step 1, or try `py` in place of `python`.
- `No module named ...`: the environment is not activated (step 4, second line), or step 4 did not finish.
- `column ... not found`: the column name in `run_fit.py` does not match the header in your CSV; the error lists the headers it found.

## Folder contents

| Item | What it is |
|---|---|
| `run_fit.py` | The file you edit and run for a fit of T and R. Every setting is at the top, with a comment. |
| `plasmafit.py` | The model and the fitting code. No need to edit. |
| `substrate_nk_from_RT.py` | Turns measured R and T of a bare substrate into an n,k file in `materials/`. |
| `substrate_nk_from_T_only.py` | The same script set up for T only: n from a literature file, k from the bare-substrate T. |
| `example_T_only_film_on_glass.py` | Fit of a film on glass from T only (run after the script above). |
| `example_T_only_thickness_free.py` | The same with the film thickness left free: shows what T alone cannot determine. |
| `make_example_data.py`, `make_example_T_only_data.py` | Make the simulated example data from known parameters. |
| `data/` | Your data files go here (format: `data/README.txt`). |
| `materials/` | n,k tables for layers you do not fit (see "n,k tables" below). |
| `results/` | One folder per run. The examples are included, already run. |
| `tests/check_against_tmm.py` | Checks the optics against the independent `tmm` package. |
| `METHOD.md` | Method, sources, tests on data with a known answer, limits. |

## The model

Dielectric function of a layer, with E the photon energy in eV:

    eps(E) = eps_inf + sum_j f_j E0_j^2 / (E0_j^2 - E^2 - i g_j E)  -  Ep^2 / (E^2 + i Gamma E)
                       Lorentz oscillators (strength, position, width)   Drude (free carriers)

`Ep_eV` is the **unscreened** plasma energy, Ep = hbar x omega_p, with omega_p^2 = N e^2 / (eps0 m*).
The output also gives omega_p in rad/s, Hz and cm^-1, the screened plasma energy (where eps1 crosses zero), the damping Gamma, the
optical DC resistivity, and (for an effective mass that YOU must supply, `EFFECTIVE_MASS`) carrier density and mobility.

R and T of the stack come from the transfer-matrix method. `coherent=True` layers interfere (thin films);
`coherent=False` layers are added by intensity (thick substrates). Any angle of incidence, unpolarised light.

## Defining the layers (in `run_fit.py`)

Layers are listed top to bottom. **A number is a fixed value. A tuple `(low, high)` is fitted between those bounds.**

```python
LAYERS = [
    dict(name="roughness", thickness_nm=(0, 20), coherent=True, ema_fraction_above=0.5),   # optional
    dict(name="film", thickness_nm=250.0, coherent=True,          # fixed thickness
         eps_inf=(1.0, 8.0),                                      # fitted
         lorentz=[dict(strength=(0, 5), E0_eV=(3.5, 8), gamma_eV=(0.01, 3))],
         drude=[dict(Ep_eV=(0.3, 4.0), gamma_eV=(0.01, 1.0))]),   # <- plasma energy and damping
    dict(name="substrate", thickness_nm=1.0e6, coherent=False, nk_file="materials/my_substrate.csv"),
]
```

Four ways to give a layer its optical constants: oscillator model (`eps_inf`, `lorentz`, `drude`), constant `n` and `k`,
a table `nk_file`, or a roughness layer `ema_fraction_above` (Bruggeman mix of the layers above and below).
Set `LIGHT_FROM = "bottom"` if the light entered through the substrate.

## A substrate with no good model: use a measurement of the bare substrate (`substrate_nk_from_RT.py`)

If you measured R and T of the bare substrate, you do not need a model or a literature file for it. A thick slab
gives two measured numbers per wavelength (R and T) and has two unknowns per wavelength (n and k), so n and k are
solved exactly, wavelength by wavelength. Nothing is fitted.

1. Put the bare-substrate file in `data/`, edit the SETTINGS block of `substrate_nk_from_RT.py` (file name, column
   names, substrate thickness, the two angles of incidence, output name) and run it (a few seconds).
2. Look at `results/substrate_<name>/check.png`.
3. Use the file it wrote in the film fit: `dict(name="substrate", thickness_nm=..., coherent=False, nk_file="materials/<name>.csv")`.

Points to know:
- The result is an EFFECTIVE substrate: one uniform slab that reproduces the measured R and T. A thin layer inside the
  real substrate with almost the same index (a silica barrier on soda-lime glass) is folded into it.
- Use the SAME substrate thickness in both steps. The data fix the product k x thickness, so an error in the
  thickness then cancels.
- Where the measured T + R is above what any absorbing slab can give (a calibration error), k is set to 0 and the
  script prints how many points that was.
- Noise in R goes straight into n, so n is smoothed by default (`SMOOTH_POINTS = 21`; 0 switches it off).
  k is NOT smoothed unless `SMOOTH_K = True`: smoothing k blurs the UV absorption edge of glass, which changed T of
  a simulated 3.2 mm glass by about 6 % below 400 nm (test of 20 Nov 2026).
- A thin coating that is on the substrate in both measurements (a silica barrier): by default it is folded into the
  one effective slab (`BARRIER_NM = 0`). With `BARRIER_NM` above 0 the coating is put in as a known, fixed layer
  (thickness and `BARRIER_NK_FILE` given by you) and n,k of the glass under it are solved; the film fit must then
  contain the same layer. Put the coating into both steps or into neither.
- The measured R and T themselves are never smoothed or changed; only the n and k curves that come out are.

**Is the bare measurement believable?** The script answers two questions about it:
- Does T + R stay at or below 100 %? It prints the lowest and highest measured T + R, plots T + R against wavelength in
  `check.png`, and counts the points that are too high for any absorbing slab.
- Does it look like the material it should be? Set `REFERENCE_NK_FILE` to an n,k file you already have for that kind
  of substrate (for soda-lime glass: `"materials/soda_lime_glass_clear_Rubin1985.csv"`). The script then adds the R, T
  and T + R that a slab of the reference material with your thickness would give to `check.png`, and prints the mean
  and rms differences. A constant offset in R or in T + R points to a calibration error. A different k around
  1000 nm is a real difference: glasses differ in iron content.

## Substrate and film from T only

Use this when the measured R cannot be trusted. Signs of that: the bare substrate does not read what its refractive
index gives (about 8 % for glass, about 14 % for sapphire), T + R is above 100 %, or the sample scan and the
empty-holder scan look the same. Why the route is sound, and where it stops: `METHOD.md`, sections 4b, 5 and 6.

| Step | Command | Time | What it does | What it writes |
|---|---|---|---|---|
| 1 | `python substrate_nk_from_T_only.py` | a few seconds | n of the substrate is taken from a literature file (`N_FROM_FILE`), k is solved at each wavelength from the T of the bare substrate. R is read and plotted but not used. | `materials/<OUTPUT_NAME>.csv` (n, k) and `results/substrate_<OUTPUT_NAME>/check.png` |
| 2 | `python example_T_only_film_on_glass.py` | about 10 minutes | Fits the film (Drude term plus 0 to 4 Lorentz oscillators, chosen automatically) to the T of film on substrate. The substrate is fixed to the file from step 1. | `results/<RUN_NAME>/` (list below) |

As delivered, the two steps run on simulated data with a known answer and return it (`METHOD.md`, test B).

For your own sample: put the two CSV files in `data/` (bare substrate; film on substrate), set `DATA_FILE` and the
column names in both scripts, set the substrate thickness (the same number in both), set `FILM_NM` and
`ROUGHNESS_NM` from an independent measurement, give a new `OUTPUT_NAME` / `RUN_NAME`, and run step 1 then step 2.

Rules for this route:

- **Fix the film thickness** from XRR or profilometry (a number, not a range). T alone does not determine it: in
  the simulated test a film 31 % too thin with a plasma energy 23 % too high fits T almost as well as the truth
  (`METHOD.md`, test C).
- T alone cannot separate reflected from absorbed light, so damping, resistivity and absorption lean on the model.
  The fit plots the R it predicts (top right panel of `fit.png`); check a later R measurement against it.
- **A smooth substrate k:** `K_BRIDGE_NM = (700, 900)` replaces k by a straight line across a jump the instrument
  makes where it changes detector; `K_SMOOTH_FROM_NM = 400` smooths k above that wavelength only (the UV edge below
  it is left as solved), over `K_SMOOTH_POINTS` data points.
- `EVERY_NTH_POINT = 5` in a run file uses every 5th data point (after the `FIT_RANGE_NM` cut): a fit of data with
  1 nm steps is then about 5 times faster.

**Data files need no reformatting:** any CSV with one header row works, in any row order. Write the header names
exactly as they are in the file, for example `WAVELENGTH_COLUMN = "Wavelength (nm)"`, `T_COLUMN = "%T"`.

## n,k tables in `materials/`

A layer that is not fitted gets its n and k from a table: `nk_file="materials/<file>.csv"`. Three ways to get one:

1. **Use an included file.** Clear soda-lime glass (`soda_lime_glass_clear_Rubin1985.csv`, 310-4600 nm) and twenty
   published SiO2 curves (table below). Each file names its source in the comment lines at the top.
2. **Download one from refractiveindex.info** and drop it into `materials/` unchanged: on the page of the material
   use the CSV download. The code reads that format directly (`wl` in micrometres, one block `wl,n,k` or a block
   `wl,n` followed by a block `wl,k`). This repository does not download from the site by itself.
3. **Write your own:** a CSV with a header row and the columns `wavelength_nm, n, k` (k may be left out = 0).
   Lines starting with `#` are comments: use them to record where the numbers come from.

The file must cover the whole fit range; no extrapolation is done.

### Silica (SiO2) files

For a silica layer that is not fitted (for example a barrier layer):
`dict(name="silica_barrier", thickness_nm=25.0, coherent=True, nk_file="materials/SiO2_film_Lemarchand2013.csv")`.
The file must cover the whole fit range (no extrapolation is done). Each file starts with comment lines giving
the source and what the numbers are. Where the source gives n only, k is written as 0. Quartz crystal files
are one ray each (o = ordinary, e = extraordinary).

| File | What | Form | Range (nm) | k given | n at 1000 nm |
|---|---|---|---|---|---|
| `SiO2_Franta2016.csv` | Franta et al. 2016: n,k 0.0248-125 um | bulk_or_unspecified | 25-125141 | yes | 1.4507 |
| `SiO2_film_Franta2016_25C.csv` | Franta et al. 2016: n,k 0.0275-125 um; 25 deg C | thin_film | 28-125141 | yes | 1.4667 |
| `SiO2_film_Franta2016_300C.csv` | Franta et al. 2016: n,k 0.0275-125 um; 300 deg C | thin_film | 28-125141 | yes | 1.4633 |
| `SiO2_film_Gao2013.csv` | Gao et al. 2013: n,k 0.252-1.25 um | thin_film | 252-1250 | yes | 1.4707 |
| `SiO2_film_Kischkat2012_SO14.csv` | Kischkat et al. 2012: SiO2 film SO14-200 (reactive sputtering, 525 nm); n 0.33-1.5 um | thin_film | 335-1513 | yes | 1.4537 |
| `SiO2_film_Kischkat2012_SO16.csv` | Kischkat et al. 2012: SiO2 film SO16-200 (reactive sputtering, 486 nm); n 0.33-1.5 um | thin_film | 334-1515 | yes | 1.4547 |
| `SiO2_film_Kischkat2012_SO18.csv` | Kischkat et al. 2012: SiO2 film SO18-200 (reactive sputtering, 558 nm); n 0.33-1.5 um | thin_film | 334-1518 | yes | 1.4523 |
| `SiO2_film_Kischkat2012_SO20.csv` | Kischkat et al. 2012: SiO2 film SO20-200 (reactive sputtering, 510 nm); n 0.33-1.5 um | thin_film | 335-1513 | yes | 1.4548 |
| `SiO2_film_Kischkat2012_SO40.csv` | Kischkat et al. 2012: SiO2 film SO40-200 (reactive sputtering, 1503 nm); n 0.33-1.5 um | thin_film | 341-1413 | yes | 1.4535 |
| `SiO2_film_Kischkat2012_infrared.csv` | Kischkat et al. 2012: n,k 1.54-14.3 um | thin_film | 1538-14286 | yes | - |
| `SiO2_film_Lemarchand2013.csv` | Lemarchand 2013: n,k 0.25-2.5 um | thin_film | 250-2500 | yes | 1.4675 |
| `SiO2_film_RodriguezdeMarcos2016.csv` | Rodriguez-de Marcos et al. 2016: n,k 0.03-1.5 um | thin_film | 30-1511 | yes | 1.4591 |
| `SiO2_fused_silica_Arosa2020.csv` | Arosa and de la Fuente 2020: n 0.26-1.7 um | bulk_or_unspecified | 260-1700 | no (0) | 1.4504 |
| `SiO2_fused_silica_Malitson1965.csv` | Malitson 1965: n 0.21-6.7 um | bulk_or_unspecified | 210-6700 | no (0) | 1.4504 |
| `SiO2_fused_silica_Nyakuchena2023.csv` | Nyakuchena et al. 2023: n 1.10-1.65 um | bulk_or_unspecified | 1100-1650 | no (0) | - |
| `SiO2_fused_silica_Popova1972_infrared.csv` | Popova et al. 1972: n,k 7-50 um | bulk_or_unspecified | 7000-50000 | yes | - |
| `SiO2_quartz_crystal_Ghosh1999_e.csv` | Ghosh 1999: alpha-Quartz, n(e) 0.198-2.05 um | bulk | 198-2053 | no (0) | 1.5438 |
| `SiO2_quartz_crystal_Ghosh1999_o.csv` | Ghosh 1999: alpha-Quartz, n(o) 0.198-2.05 um | bulk | 198-2053 | no (0) | 1.5350 |
| `SiO2_quartz_crystal_Radhakrishnan1951_e.csv` | Radhakrishnan 1951: alpha-Quartz; n(e) 0.18-3 um | bulk | 180-3000 | no (0) | 1.5439 |
| `SiO2_quartz_crystal_Radhakrishnan1951_o.csv` | Radhakrishnan 1951: alpha-Quartz; n(o) 0.18-3 um | bulk | 180-3000 | no (0) | 1.5351 |

## The data check that runs before every fit

Every run file starts by checking the data, before any fitting. It prints the numbers and saves `data_check.png` in
the results folder of the run. No separate script is needed.

- **Sample:** measured T, R and T + R. T + R above 100 % is impossible and means a calibration error.
- **Substrate alone, calculated:** R and T of the fixed layers in `LAYERS` (the substrate with its `nk_file` or fixed
  oscillators), calculated from their n,k.
- **Bare substrate, measured (optional):** set `BARE_SUBSTRATE_FILE = "my_bare_substrate.csv"` (a file in `data/`,
  same columns and units as `DATA_FILE`). It is plotted next to the calculated substrate curves, and the mean and rms
  differences are printed. If they are well above the noise, the substrate n,k in `LAYERS` do not describe your substrate.

To look at the check without fitting, set `CHECK_ONLY = True` and run the file: it takes a few seconds, writes
`results/<RUN_NAME>_data_check.png`, and stops. Set it back to `False` to fit.

## Letting the code choose the number of oscillators (`AUTO_LORENTZ`)

You do not have to guess how many Lorentz oscillators the film needs, or bounds for each one. Set

```python
AUTO_LORENTZ = dict(layer="film", max_oscillators=4, min_improvement=0.10)
```

The code then fits that layer with 0, 1, 2, ... oscillators, every oscillator with the same wide bounds (position
anywhere from the lowest photon energy in the data to 1.5 x the highest, strength 0-10, width 0.02-5 eV), and accepts
a number of oscillators only if its rms misfit is more than 10 % below the best model with fewer oscillators (the
largest accepted number is chosen, so one try whose search got stuck cannot stop the scan early). It then runs the normal full fit with that number and
saves the table of all tries as `model_comparison.txt`. The Drude term is in every try.

More oscillators always fit a little better, so the number chosen depends on the 10 % rule; change `min_improvement`
if you want a stricter or looser rule. **Read the Ep column of the table**: if Ep changes from row to row, that spread
is the honest uncertainty of the plasma energy. The run takes longer (one fit per try, then the full fit).

## Two settings people ask about

- `CHECK_WITHOUT_DRUDE = True`: after the fit, the code fits once more with the Drude term deleted and reports that
  rms as well. If the fit is hardly worse without it, the data do not need a plasma frequency. Set `False` to skip.
- `EFFECTIVE_MASS`: the mass of the charge carriers divided by the free-electron mass. It is NOT used in the fit. It
  only converts the fitted Ep into a carrier density and a mobility in `parameters.txt`. You must supply it from the
  literature for your material or from another measurement; the values in the examples are ASSUMED.

## What you get in `results/<RUN_NAME>/`

| File | Content |
|---|---|
| `fit.png` | Data and fit for T and R, the refit without a Drude term, n and k, eps1 and eps2 of the fitted film. The title gives both plasma energies. |
| `data_check.png` | The data before fitting, with the substrate calculated from its n,k (and the bare-substrate scan if given). |
| `plasma_summary.csv` | The headline numbers: screened and unscreened plasma energy, damping, rms of the fit. |
| `parameters.txt` | Fit quality, every fitted value with its standard error and bounds, the plasma-frequency block. |
| `parameters.json` | The same numbers for reading into other code. |
| `model_comparison.txt` | With `AUTO_LORENTZ`: the table for each number of oscillators tried. |
| `fit_curves.csv` | Wavelength, data and fitted T and R. |
| `nk_<layer>.csv` | n and k of each fitted layer against wavelength. |

## How the fit is done, and how to judge it

Each start runs a global search (differential evolution, inside your bounds) and then a local least-squares
refinement. `N_STARTS = 3` independent starts are run. Read `parameters.txt` for four checks:

1. **rms of the fit**: compare it with the noise and the calibration error of your instrument.
2. **Spread between the starts**: a parameter the data really fix comes out the same from every start.
3. **"AT BOUND"**: the value ran into a bound you set. Widen the bound, or fix the value from another measurement.
4. **Refit without the Drude term**: if the rms hardly gets worse, the data do not need a plasma frequency.

The printed standard error assumes the model is right and the points are independent. It is a lower limit.
Film thickness, eps_inf and Ep can trade off: if you know the thickness (profilometer, XRR), fix it.
The plasma edge has to be inside or near your wavelength range; a film with a small Ep needs infrared data.

**Comparing with papers.** `Ep_eV` is the unscreened plasma energy. Most papers quote the screened one, read off where
eps1 crosses zero. `parameters.txt` prints that too, for the whole fitted model, in the line
that starts "SCREENED PLASMA ENERGY" (also in `plasma_summary.csv` and in the title of `fit.png`).
Compare that value with literature values, not `Ep_eV`.

## The examples (all simulated, all already run; outputs are in `results/`)

| Example | Files to run | Time | Result |
|---|---|---|---|
| 1: film on glass from T and R | `run_fit.py` | about 3 min | true Ep 1.900 eV, fitted 1.9021 (standard error 0.0012) |
| Substrate from bare R and T | `substrate_nk_from_RT.py` | seconds | file reproduces the bare scan to the noise (rms 0.27 % T and R) |
| T only, thickness fixed | `substrate_nk_from_T_only.py`, then `example_T_only_film_on_glass.py` | seconds, then about 10 min | true Ep 4.000 eV, fitted 4.004; true screened 1.635 eV, fitted 1.630 |
| T only, thickness free | `example_T_only_thickness_free.py` | about 15 min | fits T as well with 41 nm (true 60) and Ep 4.93 eV (true 4.00): the thickness must be fixed |

Full tables: `METHOD.md`, section 6.

## Check of the optics

`python tests/check_against_tmm.py` compares R and T from this code with the `tmm` package (S. Byrnes) for three
stacks, including oblique incidence and a thick incoherent substrate. Result on the author's PC: largest difference
1.6e-15 (R and T as fractions).

## How to cite

If you use this code in published work, please cite the version you used:

> J. Plowman, optical-constants-from-RT: Drude-Lorentz fits of thin-film reflectance and transmittance, version 1.0.0
> (2026). https://github.com/jacobeplowman/optical-constants-from-RT

On the GitHub page, "Cite this repository" (right-hand column) gives the same in BibTeX. Please also cite the
published sources of the method that apply to your work; they are listed at the end of `METHOD.md`.
