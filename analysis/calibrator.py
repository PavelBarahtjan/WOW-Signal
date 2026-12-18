"""Beam check using the digitized 1994 OY372 observation."""

from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.optimize import minimize_scalar, brentq, least_squares
import numpy as np
from . import event as tp
from .event import x, t, ind, y, dz, w, gap
from .tables import write, read, DATA


def data():
    rows = read("oy372", DATA)
    return tuple(
        np.array([float(z[field]) for z in rows]) for field in ["x_pixel", "units"]
    )


def shapes(u, v, method):
    spline = CubicSpline if method == "cubic" else PchipInterpolator

    def calibrate(q):
        sel = u < 446 if q == "N" else u > 446
        f = spline(u[sel], v[sel] * (-1 if q == "N" else 1), extrapolate=False)
        j = np.argmax(f(u[sel]))
        c = u[sel][j]
        c = minimize_scalar(
            lambda k: -float(f(k)), bounds=(c - 10, c + 10), method="bounded"
        ).x
        a = float(f(c))

        def half(i):
            return f(i) / a - 0.5

        width = brentq(half, c, c + 40) - brentq(half, c - 40, c)
        return f, c, a, width

    f, c, a, width = zip(*[calibrate(q) for q in ["N", "P"]])
    # Scale the two horns together by separation or, alternatively, their mean width.
    return f, np.array(c), np.array(a), np.array(width)


def main():

    u, v = data()
    results = []
    for interp in ["cubic", "pchip"]:
        f, c, a, width = shapes(u, v, interp)
        for scale in ["separation", "width"]:
            secpix = (
                gap / (c[1] - c[0]) if scale == "separation" else 37.9 / width.mean()
            )

            def beam(q, time):
                return np.clip(
                    np.nan_to_num(f[q](time / secpix + c[q])) / a[q], 0.0, 1.001
                )

            for live in ["sampled", "integrate_10s"]:
                tau, weights = (
                    (np.array([0.0]), np.array([1.0])) if live == "sampled" else (dz, w)
                )
                for j in [0, 1]:
                    order = 1 - 2 * j
                    for pulse in ["steady", "traced", 60.0]:

                        def model(args):
                            amp, tc = args
                            ts = t[:, None] + tau - tc
                            p = amp * tp.pulse(ts, pulse)
                            main = p * beam(j, ts)
                            alt = p * beam(1 - j, ts - order * gap) * a[1 - j] / a[j]
                            return main @ weights, alt @ weights

                        res = least_squares(
                            lambda q: model(q)[0][ind] - y,
                            [31.0, -4.8],
                            bounds=([20.0, -15], [55.0, 6.0]),
                        )
                        main, other = model(res.x)
                        diff = model(res.x)[0][ind] - y
                        lo = np.where(abs(t - res.x[1] - order * gap) <= 37)[0]
                        row = dict(
                            interpolation=interp,
                            normalization=scale,
                            exposure=live,
                            detected="NP"[j],
                            order=order,
                            pulse=pulse,
                            gain_P_over_N=a[1] / a[0],
                            negative_width_s=width[0] * secpix,
                            positive_width_s=width[1] * secpix,
                            amplitude=res.x[0],
                            cross_s=res.x[1],
                            SSE_6=diff @ diff,
                            other_peak=max(other),
                            row0=np.argmax(other),
                            max_observed_ch2=max(x[lo, 1]),
                            **{f"p{k}": main[jj] for k, jj in enumerate(ind)},
                        )
                        results.append(row)
    for kind in ("steady", "traced", 60.0):
        for order in [-1, 1]:
            sel = [r for r in results if r["order"] == order and r["pulse"] == kind]

            def span(key):
                return np.round([min(z[key] for z in sel), max(z[key] for z in sel)], 4)

            print(
                kind,
                order,
                "Range gain, widths, SSE, other",
                *[
                    span(k)
                    for k in [
                        "gain_P_over_N",
                        "negative_width_s",
                        "positive_width_s",
                        "SSE_6",
                        "other_peak",
                    ]
                ],
            )
    write("calibrator_predictions", results)
