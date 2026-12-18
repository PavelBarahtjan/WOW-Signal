"""Checks on the noise estimate, thermal radiation and hydrogen excitation."""

import itertools
import numpy as np
from math import log, log1p, sqrt, pi
from scipy.constants import c, h, k, parsec
from . import event as tp
from .tables import read, write, DATA


def bounds(nb, nr, frac=0.4, cut=3.0, mode="excess", rms_counts=0):
    codes = tp.x[tp.ind, 1]
    assert codes.tolist() == [6, 14, 26, 30, 19, 5]
    assert tp.x[56, 1] == tp.x[63, 1] == 0 and min(codes) > cut
    # Neighbor before the '6' is within ±1 noise unit of the OLD baseline.
    # It can move the baseline by less than 1/nb and changes the noise to
    # sqrt((nr-1 + z^2)/nr). Relative to the updated baseline and noise, its
    # absolute deviation is |z|*(1-1/nb)*sqrt(nr/(nr-1+z^2)), monotone in |z|.
    # The sharp supremum for continuous arithmetic is thus 1-1/nb.
    # With integer noise values, rounding cannot decrease the estimate for
    # a one-unit preceding blank at ordinary scales. Use a conservative bound
    # including half an instrument count and the smallest unrounded noise.
    pre = 1 - 1 / nb
    if rms_counts:
        pre *= (1 + 0.5 / rms_counts) / np.sqrt(1 - 1 / nr)
    post = 1.0
    if mode == "freeze":
        lo = hi = np.zeros(6)
    else:
        lo = (cut + frac * (codes - cut)) / nb
        hi = lo + frac / nb
    for b in itertools.product([1, -1], repeat=5):
        signs = np.r_[1, b]
        low = np.where(signs > 0, lo, -hi).sum()
        high = np.where(signs > 0, hi, -lo).sum()
        lower = max(0.0, low, -high)
        yield dict(
            rule=mode,
            N_base=nb,
            N_noise=nr,
            threshold=cut,
            excess=frac,
            rms_counts=rms_counts,
            signs="".join("+" if a == 1 else "-" for a in signs),
            changes=int(sum(np.diff(signs) != 0)),
            shift_inf=low,
            shift_sup=high,
            quiet_before_bound=pre,
            quiet_after_bound=post,
            min_abs_change_inputs=max(0.0, lower - pre - post),
            min_abs_final_input_relative_to_initial_base=max(0.0, lower - post),
        )


def echo():
    rows = []
    for nb, nr in ((6, 60), (15, 15), (50, 50), (60, 60)):
        for frac, mode in [
            (0.4, "excess"),
            (0, "freeze"),
            (0.0, "cap"),
            (1.0, "full_base_only"),
        ]:
            for counts in (0, 10, 100):
                g = list(bounds(nb, nr, frac, mode=mode, rms_counts=counts))
                rows += g
                if counts or mode != "excess":
                    continue
                q = g[0]
                print(
                    f"{nb}/{nr} same sign, shift {q['shift_inf']:.4f} to {q['shift_sup']:.4f}, flanking raw change >={q['min_abs_change_inputs']:.4f}, sign patterns with zero allowed {sum(t['min_abs_change_inputs']==0 for t in g)}/32"
                )
    assert np.isclose(rows[0]["shift_inf"], 50.8 / 6)
    assert np.isclose(rows[0]["shift_sup"], 53.2 / 6)
    assert np.isclose(rows[0]["min_abs_change_inputs"], 6.633333333333334)
    write("echo_bounds", rows)


nu = 1420405751.768
lam = c / nu
A = 2.85e-15
B = 10000
f = 5.8e-7
eta = 3 * f / (4 + 3 * f)


def hydrogen():
    # Standard spin-temperature convention n1/n0 = 3 exp[-Tstar/Ts].
    star = h * nu / k
    ratio = 3 * (1 + f)
    upper = ratio / (1 + ratio)
    assert abs((upper - 3 * (1 - upper)) - eta) < 2.0e-15
    # Pump threshold exactly in the paper's conventions, without adding a geometrical dilution factor.
    deriv = 8 * pi * k / (h * c**3) * 1e10 * (30000 / (0.1 * parsec)) ** 2
    gain = 3 * lam**2 * A * 100 * 1e6 / (32 * pi * B)
    Eq15 = gain * (4.0e5 / 100) * parsec * f
    return dict(
        Tstar_K=star,
        Eq5_per_m_per_f_at100=gain,
        Eq11_slope=deriv,
        Eq13_slope_threshold=2e-26,
        f_from_lyman_ratio=nu * 121.567e-9 / c,
        f_adopted=f,
        Ts_standard_K=-star / log1p(f),
        n1_to_n0=ratio,
        excited_fraction=upper,
        statistical_upper_fraction=0.75,
        excess_weighted_eta=eta,
        eta_if_unweighted_substate=eta / 3,
        Eq15_gain_exponent=Eq15,
        hydrogen_for_ninv01_if_eta_matches=0.1 / eta,
        n_inv_if_nH100=100 * eta,
        excess_for_0p1_in_nH10=0.1 / 10,
        weak_inversion_ratio=(0.1 / 10) / eta,
    )


def pulse(tr, dt, bw, ninv):
    # ApJ Eqs 16-18, 21. Density and area in SI throughout, column in cm^-2 below.
    per = 8 * pi / (3 * A * lam**2 * tr)
    slices = max(1, bw * dt)
    neff = ninv * 1e6 / slices
    L = per / neff
    area = lam * L
    N = area * per
    theta = 2 / sqrt(N)
    # Sp is expressed per original 10 kHz receiver channel in this exercise.
    Sp = 4 * N * h * nu / (area * tr * B * log(theta / (2 * pi)) ** 2) * 1e26
    return dict(
        TR_s=tr,
        pulse_duration_assumed_s=dt,
        occupied_Hz=bw,
        total_inv_cm3=ninv,
        slice_count=slices,
        slice_inv_m3=neff,
        inv_column_per_slice_cm2=per / 1e4,
        all_inv_cm2=per * slices / 1e4,
        path_pc=L / parsec,
        HI_column_if_weak_pump_cm2=per * slices / 1e4 / eta,
        HI_column_if_eta01_cm2=per * slices / 1e4 / 0.01,
        area_m2=area,
        atoms=N,
        Sp_Jy_for_10kHz=Sp,
        Sobs_Jy_1kpc_10kHz=Sp * (L / parsec / 1000) ** 2,
    )


def main():
    echo()
    write("inversion", [hydrogen()])
    write("burst_example", [pulse(10.0, 180.0, B, 0.1)])
    write(
        "radiated_power",
        [
            dict(
                distance=distance,
                unit=unit,
                bandwidth_Hz=B,
                flux_Jy=338,
                EIRP_W=4 * pi * (distance * scale) ** 2 * 338e-26 * B,
            )
            for distance, scale, unit in [
                (20000, 1000, "km"),
                (1.3, parsec, "pc"),
                (10, parsec, "pc"),
                (100, parsec, "pc"),
                (1000, parsec, "pc"),
            ]
        ],
    )
    write(
        "event_windows",
        [
            dict(
                window=window,
                first=int(ix[0]),
                last=int(ix[-1]),
                blank_ch2=sum(tp.x[ix, 1] == 0),
                maximum_ch2=tp.x[ix, 1].max(),
                upper_limit_ch1_to_3=tp.x[ix, :3].max() + 1,
            )
            for window, ix in [
                ("earlier", np.arange(43, 49)),
                ("later", np.arange(71, 77)),
                ("outside", np.r_[0:57, 63:82]),
                ("next_six", np.arange(63, 69)),
            ]
        ],
    )
    # Locations of the noise tube marks on the horizontal axis of Fig. 4.
    ticks = read("tube_ticks", DATA)
    x = np.array([float(q["x"]) for q in ticks if q["y"] == "2800"])[1:-1]
    slope, intercept = np.polyfit(np.arange(25.0), x, 1)
    assert max(abs(x - slope * np.arange(25.0) - intercept)) < 0.7
    markers = read("tube_pixels", DATA)
    (wow,) = [float(q["x"]) for q in markers if q["mark"] == "wow"]
    bar = np.array([float(q["x"]) for q in markers if q["mark"] == "cal"])
    dt = (wow - bar) * 3600 / (tp.s * slope)
    dt[dt < 13.35 * 3600 - 80165.8282187499] += 86400 / tp.s
    write(
        "tube_centers",
        [dict(x=bar[j], offset_from_wow_s=dt[j]) for j in np.argsort(dt)],
    )
