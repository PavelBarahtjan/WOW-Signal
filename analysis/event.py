"""A point source crossing two beams. Times are relative to the U exposure."""

import numpy as np
from scipy.optimize import least_squares, linprog
from scipy.stats import chi2
from .tables import read, write, decode, ORIGINAL, DATA

p = dict(
    sidereal_per_solar=1.00273790935,
    separation_sidereal_s=172.37,
    exposure_s=10,
    peak_over_TR=437,
    TR_s=6.6,
    published_f_MHz=1420.726,
)
c = 299792.458
rows = read("event", ORIGINAL)
x = np.asarray([decode(q["channels_1_to_50"]) for q in rows])
dt = np.asarray([int(q["t_s_from_U"]) for q in rows])
lo = np.asarray([round((float(q["LO2_MHz"]) - 120) * 1000) for q in rows])
assert x.shape == (82, 50)
assert "".join(q["channels_1_to_50"][1] for q in rows[57:63]) == "6EQUJ5"
tau, rel, _ = np.loadtxt(DATA / "flare.tsv", skiprows=1).T
s = p["sidereal_per_solar"]
gap = p["separation_sidereal_s"] / s

ind = np.arange(57, 63)
t = (np.arange(len(dt)) - 60) * 12 / s
y = x[ind, 1] + 0.5
z, w = np.polynomial.legendre.leggauss(32)
dz = z * p["exposure_s"] / 2
w = w / 2
k = np.sqrt(8 * np.log(2))


def gauss(t, sigma):
    return np.exp(-0.5 * (t / sigma) ** 2)


def beam(t, b):
    return gauss(t, b / k)


def fit(tx, sv, form="gauss", fixed_width=None):
    a = tx[:, None] + dz

    def pred(par):
        amp, mu, b = par if fixed_width is None else [*par, fixed_width]
        r = (a - mu) / b
        v = gauss(r, 1 / k) if form == "gauss" else np.sinc(0.885892941 * r) ** 2
        return amp * (v @ w)

    opts = [31.0, -4.7, 38.0] if fixed_width is None else [31.0, -4.7]
    res = least_squares(
        lambda q: pred(q) - sv, opts, xtol=1e-13, gtol=1e-12, ftol=1e-13
    )
    par = res.x
    mu = pred(par)
    se = (np.linalg.inv(res.jac.T @ res.jac).diagonal() * (1 + 1 / 12)) ** 0.5
    df = len(tx) - len(opts)
    return dict(
        fit=par.tolist(),
        se_assuming_unit_noise=se.tolist(),
        model=mu.tolist(),
        resid=(sv - mu).tolist(),
        sse=np.sum((mu - sv) ** 2),
        dof=df,
        illustrative_p=chi2.sf(np.sum((mu - sv) ** 2) / (1 + 1 / 12), df),
    )


def true_trace(time):
    return np.interp(
        p["peak_over_TR"] + time / p["TR_s"], tau, rel, left=0.0, right=0.0
    )


def pulse(time, name):
    if name == "traced":
        return true_trace(time)
    if name == "steady":
        return np.ones_like(time)
    if name == "finite":
        return (np.abs(time) < 65).astype(float)
    return gauss(time, name)


def integrated(beamtime, ampl, bt, width, flare_t, kind, gain=1):
    integration = beamtime[:, None] + dz
    return (
        gain
        * ampl
        * ((pulse(integration - flare_t, kind) * beam(integration - bt, width)) @ w)
    )


def fit_model(kind, offset, order, tt=t):
    # The flare time is offset from the actual detected horn's boresight crossing.
    def residual(q):
        a, bt, b = q
        return integrated(tt[ind], np.exp(a), bt, b, bt + offset, kind) - y

    a0 = np.log(31 / max(0.001, pulse(np.array([-offset]), kind)[0]))
    ls = least_squares(
        residual,
        [a0, -4.8, 38],
        bounds=([-1, -28, 30], [15, 24, 46]),
        xtol=1e-12,
        gtol=1e-12,
        ftol=1e-12,
    )
    a, bt, b = ls.x
    a = float(np.exp(a))
    t2 = bt + order * gap
    other = integrated(tt, a, t2, b, bt + offset, kind)
    primary = integrated(tt, a, bt, b, bt + offset, kind)
    inner = np.linspace(-36, 36, 601)
    v = pulse(bt + inner - bt - offset, kind)
    both = np.abs(primary - other)
    return dict(
        model=str(kind),
        peak_offset_s=offset,
        order=order,
        beam_fwhm_s=b,
        crossing_s=bt,
        peak_scale=a,
        variation_72=1.0 - min(v) / max(v),
        sse=float(ls.fun @ ls.fun),
        second_sample_peak=max(other),
        second_row=int(other.argmax()),
        relative_second=max(other) / max(primary),
        counterpart_center_s=t2,
        profile=both,
        other=other,
        primary=primary,
    )


def compact(d):
    return {k: v for k, v in d.items() if not isinstance(v, np.ndarray)}


# Coordinates are [absolute rate in kHz/s, detuning at midpoint of U in kHz].
def interval(order, threshold):
    q = fit_model("steady", 0, order)
    ii = np.flatnonzero(q["other"] >= threshold)
    first = np.ravel(t[ind, None] + np.array([-5.0, 5.0]))
    latter = np.ravel(t[ii, None] + np.array([-5.0, 5.0]))
    # Within channel 2 for every live second of the six samples.
    mat = np.column_stack((order * first, np.ones_like(first)))
    l = np.repeat(lo[ind] - lo[60], 2)
    # Outside the high end of channel 1 throughout the relevant live exposures of the other beam.
    other = np.column_stack((order * latter, np.ones_like(latter)))
    m = np.vstack((mat, -mat, -other))
    v = np.r_[5 + l, 5 - l, -15 - np.repeat(lo[ii] - lo[60], 2)]
    solutions = []
    for sign in [1, -1]:
        r = linprog(
            [sign, 0], A_ub=m, b_ub=v, bounds=[(0, None), (None, None)], method="highs"
        )
        assert r.success
        solutions.append(r.x)
    # Choose the point with maximal margin to all edges. kHz, not an angular margin.
    r = linprog(
        [0, 0, -1],
        A_ub=np.column_stack((m, np.ones(len(m)))),
        b_ub=v,
        bounds=[(0, None), (None, None), (0, None)],
        method="highs",
    )
    assert r.success
    rr = order * 1000 * r.x[0]
    return dict(
        order=order,
        cutoff=threshold,
        start_row=int(ii[0]),
        end_row=int(ii[-1]),
        min_abs_drift_Hz_s=solutions[0][0] * 1e3,
        max_abs_drift_Hz_s=solutions[1][0] * 1e3,
        example_Hz_s=rr,
        U_offset_kHz=r.x[1],
        edge_margin_kHz=r.x[2],
        equiv_abs_accel_m_s2=abs(rr) * c / (p["published_f_MHz"] * 1.0e3),
    )


def main(full=False):
    print("Beam fit", fit(t[ind], y)["fit"])
    profiles = {}
    models = []
    for order in [-1, 1]:
        for kind in ["steady", "finite", "traced", 199.32, 132.0, 80.0, 60.0]:
            q = fit_model(kind, 0, order)
            models.append(compact(q))
            profiles[f"{kind}_{order}"] = q["profile"]
    write("pulse_models", models)
    write(
        "pass_predictions",
        [
            dict(
                time_rel_U_s=tt,
                ch2_code=n,
                **{name: value[j] for name, value in profiles.items()},
            )
            for j, (tt, n) in enumerate(zip(t, x[:, 1]))
        ],
    )
    write("drift", [interval(order, 1.0) for order in [-1, 1]])
    if full:
        write(
            "flare_phase",
            [
                compact(fit_model("traced", step, order))
                for order in [-1, 1]
                for step in range(-620, 621, 5)
            ],
        )
