"""substrate_nk_from_T_only.py : the same script as substrate_nk_from_RT.py, with the settings for the T-ONLY
route: n of the substrate is TAKEN from a literature file (N_FROM_FILE) and only k is solved, from the measured T of
the bare substrate. Use it when the measured R cannot be trusted. Method and sources: METHOD.md.

Run:   python substrate_nk_from_T_only.py      (a few seconds)

The text below describes the normal route (N_FROM_FILE = None), where n and k are both solved from R and T.

Why: a thick slab gives two measured numbers per wavelength (R and T) and has two unknowns per wavelength (n and k),
so n and k are SOLVED at every wavelength. Nothing is fitted: no oscillators, no bounds, no starting guesses.
R mostly fixes n (reflection at the two faces); T mostly fixes k (absorption on the way through).

The result is an EFFECTIVE substrate: one uniform slab that reproduces the measured R and T. Thin index-matched
layers inside the real substrate (for example a silica barrier on soda-lime glass) are folded into it.

What it writes:
    materials/<OUTPUT_NAME>.csv                 columns wavelength_nm, n, k  -> use as nk_file="materials/<OUTPUT_NAME>.csv"
    results/substrate_<OUTPUT_NAME>/check.png   n, k, the measured T + R, and measured vs recalculated R and T

Use the SAME thickness here and in the film fit. Then an error in the thickness cancels (the data fix k x thickness).
"""

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.signal import savgol_filter

import plasmafit as pf

# =========================== SETTINGS (edit these) ===========================
DATA_FILE = "example_T_only_bare_glass.csv"  # file in the data folder: the BARE substrate
WAVELENGTH_COLUMN = "wavelength_nm"  # the column headers exactly as written in the CSV
WAVELENGTH_UNIT = "nm"  # nm, um, eV or cm-1
T_COLUMN = "T_percent"
R_COLUMN = "R_percent"  # read and plotted, but NOT used (N_FROM_FILE is set below)
VALUES_IN_PERCENT = True
RANGE_NM = None  # e.g. (310, 2500); None = all points

THICKNESS_NM = 3.2e6  # substrate thickness in nm (3.2 mm = 3.2e6). Use the same number in the film fit.
ANGLE_T_DEG = (
    0.0  # angle of incidence of the T measurement (ASSUMED 0 for the example data)
)
ANGLE_R_DEG = (
    8.0  # angle of incidence of the R measurement (8 degrees in the example data)
)

# Noise in R goes straight into n (0.3 % absolute noise in R is about 0.03 in n). A substrate has smooth n and k,
# so the curves may be smoothed. 0 = no smoothing. An odd number, e.g. 21 = Savitzky-Golay smoothing over that many
# data points (2nd-order polynomial). Look at check.png: the smoothed line must follow the points, not cut features.
SMOOTH_POINTS = 21
# k is NOT smoothed unless this is True. Smoothing k blurs a steep absorption edge (the UV edge of glass), and for a
# mm-thick substrate that changes T by several % there. Noise in k does no harm: the file then simply reproduces
# the measured T point by point.
SMOOTH_K = False
# A smooth k that does not copy instrument artefacts (all three are off when None):
# K_BRIDGE_NM = (700, 900): between these wavelengths k is replaced by a straight line. Use it across a jump that
#     the instrument makes where it changes detector (often near 800 nm), which is not a property of the substrate.
# K_SMOOTH_FROM_NM = 400: k is smoothed only ABOVE this wavelength (Savitzky-Golay over K_SMOOTH_POINTS data points,
#     2nd order), so a steep UV absorption edge below it is left as solved. The join is blended over 50 nm.
K_BRIDGE_NM = None  # e.g. (700, 900) for a detector-change jump at 800 nm
K_SMOOTH_FROM_NM = 400
K_SMOOTH_POINTS = 21  # data points (the example data have 5 nm steps; for 1 nm steps about 151)

OUTPUT_NAME = "example_glass_from_bare_T_only"

# A thin coating that is on the substrate in BOTH measurements (bare substrate, and film on substrate), for example
# the silica barrier of barrier-coated glass. 0 = none: the coating is folded into the one effective slab.
# Above 0 = the coating is put in as a known layer on the side the light hits (ASSUMED: the coated side faces the
# light), and n,k of the glass UNDER it are solved. Then put the SAME layer (same thickness, same file) between
# the film and the glass in the film fit.
BARRIER_NM = 0.0
BARRIER_NK_FILE = "materials/SiO2_film_Lemarchand2013.csv"  # only read when BARRIER_NM is above 0

# Optional sanity check against n,k you already have for this kind of substrate (a file in the materials folder,
# columns wavelength_nm, n, k). The script then also shows the R, T and T + R that a slab of THAT material with the
# thickness above would give, next to your measurement, and prints the differences. None = no comparison.
# Example for soda-lime glass:  REFERENCE_NK_FILE = "materials/soda_lime_glass_clear_Rubin1985.csv"
REFERENCE_NK_FILE = None

# Use this when the measured R cannot be trusted (negative values, steps, T + R far above 100 %).
# None = normal route: n and k are both solved from R and T.
# A file name = n is TAKEN from that file (smooth, from the literature) and only k is solved, from T alone.
# The measured R is then not used at all; it is only plotted next to the R that the result predicts.
# Example for soda-lime glass:  N_FROM_FILE = "materials/soda_lime_glass_clear_Rubin1985.csv"
N_FROM_FILE = "materials/soda_lime_glass_clear_Rubin1985.csv"
# =============================================================================


def _slab(n, a, angle_deg, lam=None, nk_barrier=None, barrier_nm=0.0):
    """R, T of one thick (incoherent) slab in air. n real, a = internal transmittance at normal incidence (may be
    above 1 when the measured T + R is above 100 %). Fresnel reflection of each face with k neglected (k << n).
    With barrier_nm above 0: a thin coherent layer (complex index nk_barrier) on the face the light hits."""
    s = np.sin(np.radians(angle_deg))
    c0, c1 = np.cos(np.radians(angle_deg)), np.sqrt(1 - (s / n) ** 2)
    ap = a ** (1 / c1)  # longer path at oblique incidence
    R, T = 0.0, 0.0
    if barrier_nm:
        one = np.ones(lam.shape, dtype=complex)
        ng = n * one
        for pol in ("s", "p"):
            Rf, Tf = pf._coherent(one, [nk_barrier], [barrier_nm], ng, lam, s, pol)  # air -> glass
            Rb, Tb = pf._coherent(ng, [nk_barrier], [barrier_nm], one, lam, s, pol)  # glass -> air, coated face
            R2, T2 = pf._coherent(ng, [], [], one, lam, s, pol)  # glass -> air, back face
            den = 1 - Rb * R2 * ap**2
            R, T = R + 0.5 * (Rf + Tf * Tb * R2 * ap**2 / den), T + 0.5 * Tf * T2 * ap / den
        return R, T
    for r in ((c0 - n * c1) / (c0 + n * c1), (n * c0 - c1) / (n * c0 + c1)):  # s and p
        R0 = r**2
        Tp = (1 - R0) ** 2 * ap / (1 - R0**2 * ap**2)
        R, T = R + 0.5 * R0 * (1 + ap * Tp), T + 0.5 * Tp
    return R, T


def solve_slab(lam, R, T, angle_R, angle_T, nk_barrier=None, barrier_nm=0.0):
    """n and internal transmittance a of one incoherent slab in air, from R and T, wavelength by wavelength.
    Start: closed-form solution at normal incidence. Then Newton steps for the real angles of incidence (and for
    the thin coating on the front face, if barrier_nm is above 0)."""

    def model(n, a, angle):  # the model actually solved
        return _slab(n, a, angle, lam, nk_barrier, barrier_nm)

    a = np.ones_like(lam)
    for _ in range(200):  # fixed-point iteration, normal incidence
        R0 = R / (1 + a * T)  # single-face reflectance
        a = (-((1 - R0) ** 2) + np.sqrt((1 - R0) ** 4 + 4 * T**2 * R0**2)) / (
            2 * T * R0**2
        )
    n = (1 + np.sqrt(R0)) / (1 - np.sqrt(R0))
    h = 1e-6
    for _ in range(30):  # Newton, 2 unknowns per wavelength, numerical derivatives
        fR, fT = model(n, a, angle_R)[0] - R, model(n, a, angle_T)[1] - T
        J11 = (model(n + h, a, angle_R)[0] - R - fR) / h
        J12 = (model(n, a + h, angle_R)[0] - R - fR) / h
        J21 = (model(n + h, a, angle_T)[1] - T - fT) / h
        J22 = (model(n, a + h, angle_T)[1] - T - fT) / h
        det = J11 * J22 - J12 * J21
        n, a = n - (J22 * fR - J12 * fT) / det, a - (-J21 * fR + J11 * fT) / det
    eR = float(np.abs(model(n, a, angle_R)[0] - R).max())
    eT = float(np.abs(model(n, a, angle_T)[1] - T).max())
    return n, a, eR, eT


def solve_a_from_T(lam, T, n, angle_T, nk_barrier=None, barrier_nm=0.0):
    """Internal transmittance a of the slab from T alone, with n given. One unknown per wavelength, Newton steps."""
    a = np.ones_like(lam)
    h = 1e-6
    for _ in range(60):
        f = _slab(n, a, angle_T, lam, nk_barrier, barrier_nm)[1] - T
        df = (_slab(n, a + h, angle_T, lam, nk_barrier, barrier_nm)[1] - T - f) / h
        a = np.clip(a - f / df, 1e-12, None)
    return a, float(np.abs(_slab(n, a, angle_T, lam, nk_barrier, barrier_nm)[1] - T).max())


if __name__ == "__main__":
    base = os.path.dirname(os.path.abspath(__file__))
    lam, T, R = pf.load_data(
        os.path.join(base, "data", DATA_FILE),
        WAVELENGTH_COLUMN,
        T_COLUMN,
        R_COLUMN,
        WAVELENGTH_UNIT,
        VALUES_IN_PERCENT,
        RANGE_NM,
    )
    if T is None or R is None:
        raise ValueError("both T_COLUMN and R_COLUMN are needed")
    nk_b = None
    if BARRIER_NM:
        wb, nb, kb = pf.load_nk_file(os.path.join(base, BARRIER_NK_FILE))
        if lam.min() < wb.min() - 1e-9 or lam.max() > wb.max() + 1e-9:
            raise ValueError(
                "%s covers %.0f-%.0f nm but the data cover %.0f-%.0f nm: set RANGE_NM or use another file"
                % (BARRIER_NK_FILE, wb.min(), wb.max(), lam.min(), lam.max())
            )
        nk_b = np.interp(lam, wb, nb) + 1j * np.interp(lam, wb, kb)
    if N_FROM_FILE:
        wn, nn, _ = pf.load_nk_file(os.path.join(base, N_FROM_FILE))
        if lam.min() < wn.min() - 1e-9 or lam.max() > wn.max() + 1e-9:
            raise ValueError(
                "%s covers %.0f-%.0f nm but the data cover %.0f-%.0f nm: set RANGE_NM"
                % (N_FROM_FILE, wn.min(), wn.max(), lam.min(), lam.max())
            )
        n = np.interp(lam, wn, nn)
        a, eT = solve_a_from_T(lam, T, n, ANGLE_T_DEG, nk_b, BARRIER_NM)
        eR = float("nan")  # R is not used on this route
    else:
        n, a, eR, eT = solve_slab(lam, R, T, ANGLE_R_DEG, ANGLE_T_DEG, nk_b, BARRIER_NM)
    k_raw = -np.log(a) * lam / (4 * np.pi * THICKNESS_NM)
    n_neg = int(np.sum(k_raw < 0))
    k = np.clip(k_raw, 0.0, None)
    n_out, k_out = n.copy(), k.copy()
    if SMOOTH_POINTS and not (N_FROM_FILE and not SMOOTH_K):
        w = int(SMOOTH_POINTS) | 1
        if not N_FROM_FILE:
            n_out = savgol_filter(n, w, 2)
        if SMOOTH_K:
            k_out = np.clip(savgol_filter(k, w, 2), 0.0, None)

    if K_BRIDGE_NM or K_SMOOTH_FROM_NM:
        kb = k_raw.copy()  # not clipped yet, so that noise around zero averages out
        if K_BRIDGE_NM:
            b0, b1 = K_BRIDGE_NM
            inside = (lam > b0) & (lam < b1)
            left, right = (lam >= b0 - 20) & (lam <= b0), (lam >= b1) & (lam <= b1 + 20)
            if not (left.any() and right.any()):
                raise ValueError("K_BRIDGE_NM %s must lie inside the data range" % (K_BRIDGE_NM,))
            kb[inside] = np.interp(lam[inside], [b0, b1], [kb[left].mean(), kb[right].mean()])
        ks = kb.copy()
        if K_SMOOTH_FROM_NM:
            hi = lam >= K_SMOOTH_FROM_NM
            wk = min(int(K_SMOOTH_POINTS) | 1, (int(hi.sum()) - 1) | 1)
            ks[hi] = savgol_filter(kb[hi], wk, 2)
            blend = np.clip((lam - K_SMOOTH_FROM_NM) / 50.0, 0.0, 1.0)
            ks = (1 - blend) * kb + blend * ks
        k_out = np.clip(ks, 0.0, None)

    nk = n_out + 1j * k_out
    if BARRIER_NM:
        R_chk = pf.stack_RT([nk_b, nk], [BARRIER_NM, THICKNESS_NM], [True, False], lam, ANGLE_R_DEG)[0]
        T_chk = pf.stack_RT([nk_b, nk], [BARRIER_NM, THICKNESS_NM], [True, False], lam, ANGLE_T_DEG)[1]
    else:
        R_chk = pf.stack_RT([nk], [THICKNESS_NM], [False], lam, ANGLE_R_DEG)[0]
        T_chk = pf.stack_RT([nk], [THICKNESS_NM], [False], lam, ANGLE_T_DEG)[1]
    rmsR, rmsT = (
        float(np.sqrt(np.mean((R_chk - R) ** 2))),
        float(np.sqrt(np.mean((T_chk - T) ** 2))),
    )

    ref = None
    if REFERENCE_NK_FILE:
        wr, nr, kr = pf.load_nk_file(os.path.join(base, REFERENCE_NK_FILE))
        m = (lam >= wr.min()) & (
            lam <= wr.max()
        )  # only where the reference file has data
        nkr = np.interp(lam[m], wr, nr) + 1j * np.interp(lam[m], wr, kr)
        ref = dict(
            lam=lam[m],
            n=nkr.real,
            k=nkr.imag,
            m=m,
            R=pf.stack_RT([nkr], [THICKNESS_NM], [False], lam[m], ANGLE_R_DEG)[0],
            T=pf.stack_RT([nkr], [THICKNESS_NM], [False], lam[m], ANGLE_T_DEG)[1],
        )

    os.makedirs(os.path.join(base, "materials"), exist_ok=True)
    out_csv = os.path.join(base, "materials", OUTPUT_NAME + ".csv")
    with open(out_csv, "w", newline="\n") as fh:
        fh.write(
            "# effective n,k of a bare substrate, solved wavelength by wavelength from measured R and T (substrate_nk_from_RT.py)\n"
            if not N_FROM_FILE
            else "# bare substrate: n TAKEN from %s, k solved wavelength by wavelength from measured T only; measured R NOT used (substrate_nk_from_RT.py)\n"
            % N_FROM_FILE
        )
        fh.write(
            "# data file: data/%s ; thickness used %.6g nm ; angle of incidence T %.1f deg, R %.1f deg\n"
            % (DATA_FILE, THICKNESS_NM, ANGLE_T_DEG, ANGLE_R_DEG)
        )
        fh.write(
            "# smoothing: %s ; points where measured T + R gave k below 0 (set to 0): %d of %d\n"
            % (
                "Savitzky-Golay, %d points, order 2, applied to %s"
                % (int(SMOOTH_POINTS) | 1, "n and k" if SMOOTH_K else "n only")
                if SMOOTH_POINTS
                else "none",
                n_neg,
                len(lam),
            )
        )
        fh.write(
            "# k is only meaningful together with the thickness above: the data fix the product k x thickness\n"
        )
        if BARRIER_NM:
            fh.write(
                "# this is the glass UNDER a %.6g nm coating (%s) that was put in as a known layer: use the same layer in the film fit\n"
                % (BARRIER_NM, BARRIER_NK_FILE)
            )
        pd.DataFrame({"wavelength_nm": lam, "n": n_out, "k": k_out}).to_csv(
            fh, index=False, float_format="%.8g", lineterminator=chr(10)
        )

    res_dir = os.path.join(base, "results", "substrate_" + OUTPUT_NAME)
    os.makedirs(res_dir, exist_ok=True)
    fig, ax = plt.subplots(2, 2, figsize=(12, 8.5))
    ax[0, 0].plot(lam, n, "k.", ms=3, label="n solved from R and T, point by point" if not N_FROM_FILE else "n taken from %s" % os.path.basename(N_FROM_FILE))
    ax[0, 0].plot(lam, n_out, "r-", lw=1.5, label="n written to the file")
    ax[0, 0].set_ylabel("n")
    ax[0, 0].legend(fontsize=8)
    ax[0, 1].plot(
        lam,
        k_raw,
        "k.",
        ms=3,
        label=("k solved from T only" if N_FROM_FILE else "k solved from R and T") + " (thickness %.4g mm)" % (THICKNESS_NM / 1e6),
    )
    ax[0, 1].plot(
        lam, k_out, "r-", lw=1.5, label="k written to the file (never below 0)"
    )
    ax[0, 1].axhline(0, color="grey", lw=0.5)
    ax[0, 1].set_ylabel("k")
    ax[0, 1].legend(fontsize=8)
    ax[1, 0].plot(
        lam, 100 * (T + R), "k.", ms=3, label="measured T + R (data/%s)" % DATA_FILE
    )
    ax[1, 0].axhline(100, color="grey", lw=0.5)
    ax[1, 0].set_ylabel("T + R (%)   above 100 = calibration error")
    ax[1, 0].legend(fontsize=8)
    ax[1, 1].plot(lam, 100 * T, "k.", ms=3, label="T measured")
    ax[1, 1].plot(
        lam,
        100 * T_chk,
        "r-",
        lw=1.2,
        label="T recalculated from the file (rms %.2f %%)" % (100 * rmsT),
    )
    ax[1, 1].plot(lam, 100 * R, "b.", ms=3, label="R measured")
    ax[1, 1].plot(
        lam,
        100 * R_chk,
        "m-",
        lw=1.2,
        label="R recalculated from the file (rms %.2f %%)" % (100 * rmsR),
    )
    ax[1, 1].set_ylabel("T, R (%)")
    ax[1, 1].legend(fontsize=8)
    if ref is not None:
        lab = "reference: %s" % os.path.basename(REFERENCE_NK_FILE)
        ax[0, 0].plot(ref["lam"], ref["n"], "g--", lw=1.2, label=lab)
        ax[0, 1].plot(ref["lam"], ref["k"], "g--", lw=1.2, label=lab)
        ax[1, 0].plot(
            ref["lam"],
            100 * (ref["T"] + ref["R"]),
            "g--",
            lw=1.2,
            label="T + R of a slab of the reference, same thickness",
        )
        ax[1, 1].plot(
            ref["lam"],
            100 * ref["T"],
            "g--",
            lw=1.2,
            label="T, R of a slab of the reference",
        )
        ax[1, 1].plot(ref["lam"], 100 * ref["R"], "g--", lw=1.2)
        for a_ in ax.flat:
            a_.legend(fontsize=8)
    for a_ in ax.flat:
        a_.set_xlabel("wavelength (nm)")
    fig.suptitle("bare substrate -> effective n,k : %s" % OUTPUT_NAME)
    fig.tight_layout()
    fig.savefig(os.path.join(res_dir, "check.png"), dpi=150)
    plt.close(fig)

    print(
        "data: %s, %d points, %.0f-%.0f nm"
        % (DATA_FILE, len(lam), lam.min(), lam.max())
    )
    print(
        "exact solution found at every wavelength: largest leftover difference R %.1e, T %.1e (fractions)"
        % (eR, eT)
        if not N_FROM_FILE
        else "n taken from %s; k solved from T at every wavelength (largest leftover difference T %.1e). The measured R was NOT used."
        % (N_FROM_FILE, eT)
    )
    print(
        "n: %.4f to %.4f (median %.4f)" % (n_out.min(), n_out.max(), np.median(n_out))
    )
    print(
        "k: %.3g to %.3g (median %.3g) for thickness %.6g nm"
        % (k_out.min(), k_out.max(), np.median(k_out), THICKNESS_NM)
    )
    print(
        "measured T + R: %.2f %% to %.2f %%"
        % (100 * (T + R).min(), 100 * (T + R).max())
    )
    print(
        "points where the measured T + R is too high for an absorbing slab, so k was set to 0: %d of %d"
        % (n_neg, len(lam))
    )
    print(
        "   (those points mean a calibration error in T or R of the size of the excess; n there is still solved from R and T)"
    )
    print(
        "file vs measurement after smoothing: rms T %.3f %%, rms R %.3f %%"
        % (100 * rmsT, 100 * rmsR)
    )
    if ref is not None:
        m = ref["m"]
        print(
            "compared with %s over %.0f-%.0f nm (%d points):"
            % (REFERENCE_NK_FILE, ref["lam"].min(), ref["lam"].max(), int(m.sum()))
        )
        print(
            "   measured minus reference slab: T mean %+.2f %% (rms %.2f %%), R mean %+.2f %% (rms %.2f %%), T + R mean %+.2f %%"
            % (
                100 * np.mean(T[m] - ref["T"]),
                100 * np.sqrt(np.mean((T[m] - ref["T"]) ** 2)),
                100 * np.mean(R[m] - ref["R"]),
                100 * np.sqrt(np.mean((R[m] - ref["R"]) ** 2)),
                100 * np.mean(T[m] + R[m] - ref["T"] - ref["R"]),
            )
        )
        print(
            "   n from your data minus reference n: mean %+.4f (rms %.4f)"
            % (
                np.mean(n_out[m] - ref["n"]),
                np.sqrt(np.mean((n_out[m] - ref["n"]) ** 2)),
            )
        )
        print(
            "   a constant offset in R or in T + R points to a calibration error; a different k near 1000 nm is a real difference in iron content"
        )
    if BARRIER_NM:
        print(
            "a %.6g nm coating (%s) was put in as a known layer: the file is the glass UNDER it. Use the same layer in the film fit."
            % (BARRIER_NM, BARRIER_NK_FILE)
        )
    print("written: %s" % out_csv)
    print("written: %s" % os.path.join(res_dir, "check.png"))
