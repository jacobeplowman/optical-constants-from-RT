# Method, sources and tests

This page states what the code does, which published methods it follows, what was tested, and where the limits are.
Every number in the test tables comes from a script in this repository and can be reproduced.

## 1. Film model

The dielectric function of a fitted layer, with E the photon energy in eV:

    eps(E) = eps_inf + sum_j f_j E0_j^2 / (E0_j^2 - E^2 - i g_j E)  -  Ep^2 / (E^2 + i Gamma E)

Lorentz oscillators (strength f, position E0, width g) plus one Drude term (unscreened plasma energy Ep, damping
Gamma). n + ik = sqrt(eps). This form obeys the Kramers-Kronig relations by construction, so the fitted n and k of
the film are a consistent pair.

Two plasma energies are reported:

- **Unscreened**, Ep: the Drude parameter. Ep^2 is proportional to carrier density / effective mass.
- **Screened**: the photon energy where the real part of eps of the whole fitted model crosses zero. This is what
  most papers quote. It is found numerically on a 0.5 meV grid (not from Ep / sqrt(eps_inf), which ignores the
  Lorentz terms and is printed only as a rough estimate).

## 2. Optics

R and T of the layer stack are calculated with the transfer-matrix method: thin layers are added coherently
(amplitudes, with interference), thick substrates incoherently (intensities, multiple reflections summed), at any
angle of incidence, for unpolarised light. Surface roughness is a Bruggeman effective-medium layer of film and air.

Test: `tests/check_against_tmm.py` compares R and T with the independent `tmm` package (S. J. Byrnes [3]) for three
stacks, including oblique incidence and a thick incoherent substrate. Largest difference 1.6e-15 (R, T as fractions).

## 3. Fit

Sum of squared differences between model and data (T, R, or both), minimised by a global search inside the bounds
(differential evolution) followed by a bounded local least-squares refinement, from several independent random
starts. With `AUTO_LORENTZ` the number of Lorentz oscillators is scanned (0, 1, 2, ...) and a number is accepted only
if its rms misfit is more than 10 % below the best model with fewer oscillators. After the fit the same model is
refitted with the Drude term removed, to show whether the data need a plasma frequency.

The 10 % threshold is a practical choice, not a statistical criterion. Neighbouring numbers of oscillators can fit
almost equally well and give different plasma energies (the screened value in particular), so compare the rows of
`model_comparison.txt`, refit with the neighbouring numbers, and report that spread as part of the uncertainty.

The standard errors printed are from the least-squares covariance. They assume the model is right and are a lower
limit. The spread between starts, between numbers of oscillators and between runs with different fixed inputs is
the better guide.

## 4. Substrate from a measurement of the bare substrate

### 4a. R and T both usable (`substrate_nk_from_RT.py`)

A thick slab gives two measured numbers per wavelength (R, T) and has two unknowns (n, k). They are solved at each
wavelength; nothing is fitted.

### 4b. T only (`substrate_nk_from_T_only.py`)

For a weakly absorbing slab the reflection of each face depends on n only. With multiple reflections, the
transmittance of the slab is

    T = P x t_i ,   P = 2n / (n^2 + 1) ,   t_i = exp(-alpha d) ,   alpha = 4 pi k / wavelength

(P: "reflection factor"; t_i: internal transmittance; d: thickness). This is the relation glass makers use to get
the absorption of a glass from the transmittance of a plate, Schott TIE-35 [1], equations 1.1 to 1.5. The code uses
the full incoherent-slab expression, of which this is the k << n limit.

So if n is known, one measured number (T) gives the one unknown (k) at each wavelength. n is taken from a published
table for that kind of substrate (`N_FROM_FILE`).

Swanepoel [2] characterises the substrate from its own bare transmittance in the same way, with the same slab
expression (his equations 1 and 2, T_s = 2s / (s^2 + 1)), before fitting a film from transmission data only. He
treats the opposite case: the substrate is taken as non-absorbing and its n is solved. That is only valid where the
substrate is transparent; a substrate with a UV edge or infrared absorption needs route 4b.

Why k does not affect the surface reflection: for n = 1.51 and k = 2e-7 (clear glass near 1000 nm) the reflectance
of one face, ((n - 1)^2 + k^2) / ((n + 1)^2 + k^2), equals the k = 0 value to better than 1 part in 1e10.

Kramers-Kronig: n (literature) and k (solved) of the substrate are not a Kramers-Kronig pair. For a k of 1e-7 to
1e-5 this does not matter: the dispersion of n in the measured range is set by strong absorption in the far UV and
infrared, outside the range, and that is already contained in the published n.

What is trusted: the published n. An error in n is compensated by k so that the slab still reproduces the measured
T (see the test below), which is why the film result is insensitive to it.

Only k x thickness is fixed by the data. Use the same substrate thickness in the substrate step and the film fit;
an error in it then cancels.

## 5. Film from T only

With `R_COLUMN = None` only T is fitted. Then:

- **The film thickness must be known from another measurement (XRR, profilometry) and fixed.** T alone does not
  determine it: a thinner film with a larger plasma energy reproduces the same T (test below).
- T alone cannot separate reflected from absorbed light. That split, and with it the damping and the optical
  resistivity, comes from the model. The fit prints and plots the R it predicts; a later R measurement can be
  checked against it.
- Most to least reliable: screened plasma energy, unscreened plasma energy, damping / resistivity / absorption.

Swanepoel [2] gives the sensitivity to the substrate for his method: "a relative error in s of 1 % leads to a
relative error of about 0.5 % in n" of the film.

## 6. Tests on simulated data with a known answer

All data here are simulated (`make_example_data.py`, `make_example_T_only_data.py`); no measured data are in this
repository.

### Test A: R and T (`run_fit.py`)

250 nm conducting film on glass, 0.3 % noise.

| Parameter | True | Fitted (standard error) |
|---|---|---|
| Ep (eV) | 1.900 | 1.9021 (0.0012) |
| Gamma (eV) | 0.1100 | 0.1100 (0.0001) |
| eps_inf | 3.80 | 3.807 (0.010) |
| thickness (nm), fitted | 250.0 | 249.7 (0.2) |

### Test B: T only, thickness fixed (`substrate_nk_from_T_only.py`, then `example_T_only_film_on_glass.py`)

60 nm film on 3.2 mm clear soda-lime glass (n, k of Rubin 1985 [4]), noise 0.1 % on T. Step 1 returns a glass file
that reproduces the bare T with an rms difference of 0.10 % (the noise). Step 2, with the number of oscillators
chosen automatically (2, the true number):

| Quantity | True | Fitted, thickness fixed at 60 nm |
|---|---|---|
| Unscreened plasma energy Ep (eV) | 4.000 | 4.004 (standard error 0.003) |
| Screened plasma energy (eV) | 1.635 | 1.630 |
| Gamma (eV) | 0.250 | 0.252 |
| eps_inf | 5.50 | 5.57 |
| Lorentz 1: strength / E0 / width (eV) | 0.30 / 1.70 / 1.00 | 0.31 / 1.70 / 1.02 |
| Lorentz 2: strength / E0 / width (eV) | 0.25 / 4.20 / 2.30 | 0.22 / 4.08 / 2.09 |
| rms of the fit, T | noise 0.10 % | 0.096 % |

All three random starts gave the same solution. So with the thickness known, T alone recovers the film.

### Test C: T only, thickness free (`example_T_only_thickness_free.py`)

The same data, film thickness free between 20 and 150 nm.

| Quantity | True | Fitted, thickness free |
|---|---|---|
| Film thickness (nm) | 60.0 | 41.3 |
| Unscreened plasma energy Ep (eV) | 4.000 | 4.930 |
| Screened plasma energy (eV) | 1.635 | 1.793 |
| eps_inf | 5.50 | 7.42 |
| rms of the fit, T | noise 0.10 % | 0.110 % |

A film 31 % too thin with a plasma energy 23 % too high fits T almost as well as the truth (0.110 % against
0.096 %). At a realistic noise level T cannot tell them apart. This is the reason for the rule in section 5.

### Test D: substrate k with a wrong n

A slab with known n and k (the glass file of test B) was turned into T with the full calculation, and k was solved
back from that T.

| n used when solving back | k put in at 1000 nm | k solved back |
|---|---|---|
| the right n | 1.71e-7 | 1.71e-7 (identical at every wavelength, largest difference 9e-17) |
| n too low by 0.01 | 1.71e-7 | 2.35e-7 |
| n too high by 0.01 | 1.71e-7 | 1.06e-7 |

(This test was run by the author on 25 Nov 2026 with a glass file that is not in the repository; the script is not
included. Tests A to C can be rerun from the repository.)

## 7. What this code does not do

- No ellipsometry data, only R and T.
- No thickness non-uniformity, no anisotropy, no graded layers.
- One Drude term per layer is reported; the screened value is the first upward zero crossing of eps1.
- A T-only result is not a substitute for a measured R; see section 5.

## Sources

[1] SCHOTT AG, Technical Information TIE-35: Transmittance of optical glass, October 2005. Section 1, eq. 1.1-1.5.

[2] R. Swanepoel, Determination of the thickness and optical constants of amorphous silicon, J. Phys. E: Sci.
Instrum. 16, 1214-1222 (1983). doi:10.1088/0022-3735/16/12/023

[3] S. J. Byrnes, Multilayer optical calculations, arXiv:1603.02720 (2016); `tmm` Python package.

[4] M. Rubin, Optical constants and bulk optical properties of soda lime silica glasses for windows, Solar Energy
Materials 12, 275-288 (1985); numerical
data as distributed by refractiveindex.info (M. N. Polyanskiy, Refractiveindex.info database of optical constants,
Sci. Data 11, 94 (2024), doi:10.1038/s41597-023-02898-2).

The n,k tables in `materials/` each carry their own source in the comment lines at the top of the file.
