"""A line at fixed frequency, observed with a stepped local oscillator.

For each filter refit the scale using the fitted beam width and time.
Reversing both signs reflects the detunings of the symmetric filters.
"""

from .tables import write, read, OUT
from .receiver import (
    byname,
    times,
    tp,
    voltage,
    ind,
    before,
    after,
    quiet,
    deterministic,
)
from scipy.special import ndtr
from scipy.ndimage import gaussian_filter1d
import numpy as np
from itertools import product


def transfer(offset, kind, wid):
    # kHz from filter center. wid is the Gaussian FWHM of the input line.
    sigma = wid / np.sqrt(8 * np.log(2))
    if kind == "rectangle":
        if not wid:
            return np.where(
                np.abs(offset) < 5, 1.0, np.where(np.abs(offset) == 5, 0.5, 0.0)
            )
        return ndtr((5 - offset) / sigma) - ndtr((-5 - offset) / sigma)
    if kind == "gaussian":
        return (
            np.exp(-4 * np.log(2) * offset**2 / (10**2 + wid**2))
            * 10
            / np.hypot(wid, 10)
        )
    # Butterworth-like power response. Convolve numerically on a uniform kHz grid.
    xx = np.arange(-6000, 6001) * 0.01
    r = 1 / (1 + (xx / 5) ** (2 * int(kind[-1])))
    if wid:
        r = gaussian_filter1d(r, sigma * 100, truncate=6)
    return np.interp(offset, xx, r)


def output(x, r):
    # Dimension zero is time. Subsequent axes are simulations and/or channels.
    if r.mode == "none":
        return x
    b = np.zeros_like(x[0])
    s = np.ones_like(b)
    z = np.empty_like(x)
    for i, a in enumerate(x):
        v = a - b
        ok = abs(v) <= r.cut * s
        add = 0.0
        if r.mode == "partial":
            add = np.sign(v) * (r.cut * s + r.frac * (abs(v) - r.cut * s))
        if not r.post:
            z[i] = v / s
        b = b + np.where(ok, v, add) / r.nb
        d = a - b if r.post else v
        s = np.where(ok, np.sqrt(((r.nr - 1) * s * s + 1.0 + d * d) / r.nr), s)
        if r.post:
            z[i] = (a - b) / s
    return z


def stack():
    df = np.arange(-50, 51) / 10.0
    # Raw detuning offsets relative to channel 2 at U, using the printed kHz settings.
    shift = tp.lo - tp.lo[60]
    assert np.max(abs(shift)) < 30
    index = (
        df[None, :, None]
        - shift[:, None, None]
        + 10 * (np.arange(3)[None, None, :] - 1)
    )
    names = ["rectangle", "gaussian", "butter3", "butter6"]
    widths = [0, 1, 3, 6, 10]
    h = []
    bands = []
    for f, w in product(names, widths):
        x = transfer(index, f, w)
        assert np.max(abs(transfer(-index, f, w) - x)) < 2.0e-12
        bands.extend(dict(filter=f, width=w, offset=d) for d in df)
        h.append(x)
    write("passband_grid", [dict(case=i, **q) for i, q in enumerate(bands)])
    return np.concatenate(h, axis=1), bands


def rescale(v, r, nominal):
    # Multiplicative least squares on signed outputs. Retain the best iterate.
    z = v[: ind[-1] + 1, :, 1]
    ref = nominal[ind, None]
    base = z[ind]
    scale = (ref * base).sum(0) / np.maximum(1.0e-8, (base * base).sum(0))
    best = np.full_like(scale, np.inf)
    chosen = scale
    for iteration in range(6):
        got = output(z * scale, r)[ind]
        loss = ((got - tp.y[:, None]) ** 2).sum(0)
        chosen = np.where(loss < best, scale, chosen)
        best = np.minimum(best, loss)
        scale = scale * np.clip(
            (tp.y[:, None] * got).sum(0) / np.maximum(1.0e-8, (got * got).sum(0)),
            0.65,
            1.55,
        )
    return chosen, best


def simulate(q, gain, h):
    r = byname[q["rule"]]
    order = int(q["order"])
    kind = q["kind"]
    if kind == "60.0":
        kind = 60.0
    z = [float(q[k]) for k in ["amplitude", "center_s", "width_s"]]
    unfiltered = voltage(times, z, order, kind, other_gain=gain)
    sig = h * unfiltered[:, None, None]
    scale, loss = rescale(sig, r, unfiltered)
    u = sig * scale[None, :, None]
    y = output(u, r)
    for k in [3, 538, 1010, 2000]:
        for c in range(3):
            straight = deterministic(u[:, k, c], r)[:, 0]
            assert np.max(abs(straight - y[:, k, c])) < 1.0e-9
    assert abs(((y[ind, :, 1] - tp.y[:, None]) ** 2).sum(0) - loss).max() < 1.0e-8
    alt = before if order < 0 else after
    a = abs(y)
    core = a[ind]
    win = a[alt]
    other = core[:, :, [0, 2]].max((0, 2))
    peak = win.max((0, 2))
    hit = win.max(0).argmax(1) + 1
    # Each measured code represents a half-open magnitude interval.
    paper = tp.x[alt, :3]
    assert np.max(paper) <= 2 and not paper[:, 1].any()
    over = (win - paper[:, None, :] - 1.0).max((0, 2))
    first = a[63, :, 1]
    pre = a[56, :, 1]
    post = a[quiet, :, 1].max(0)
    accepted = (loss <= 11.55) & (other < 5) & (scale > 0)
    strict = accepted & (pre < 2) & (first < 2) & (post < 3)
    return dict(
        scale=scale,
        loss=loss,
        leak=other,
        alternate=peak,
        ch=hit,
        excess=over,
        pre=pre,
        first=first,
        post=post,
        accept=accepted,
        quiet=strict,
    )


def main(full=False):
    h, bands = stack()
    names = [
        "fixed",
        "listing6",
        "partial50",
        "partial60",
        "freeze6",
        "freeze50",
        "freeze60",
        "post6",
        "post50",
    ]
    fits = [q for q in read("responses") if q["rule"] in names]
    assert len(fits) == 8 * len(names)
    groups = []
    results = []
    saved = []
    for q in fits:
        for gain in [0.9, 1.0]:
            k = len(groups)
            g = dict(
                group=k,
                rule=q["rule"],
                kind=q["kind"],
                order=q["order"],
                gain=gain,
                crossing_s=q["center_s"],
                width_s=q["width_s"],
                amplitude=q["amplitude"],
            )
            groups.append(g)
            z = simulate(q, gain, h)
            a = np.empty(
                len(bands), dtype=[(name, val.dtype) for name, val in z.items()]
            )
            for name, val in z.items():
                a[name] = val
            saved.append(a)
            for key in ["accept", "quiet"]:
                rows = np.flatnonzero(z[key])
                d = dict(**g, criterion=key, n=len(rows), tested=len(bands))
                if len(rows):
                    j = rows[np.argmin(z["alternate"][rows])]
                    d.update(
                        min_peak=z["alternate"][j],
                        min_excess=min(z["excess"][rows]),
                        peak_case=j,
                        best_sse=z["loss"][j],
                        ch=z["ch"][j],
                        **bands[j]
                    )
                results.append(d)

    write("passband_groups", groups)
    write("passband_results", results)
    grid = bands
    array = np.stack(saved)
    if full:
        np.save(OUT / "passband_cases.npy", array, allow_pickle=False)
    total = []
    for kind, order, key in product(
        ["steady", "traced", "60.0", "finite"], [-1, 1], ["accept", "quiet"]
    ):
        rows = [
            int(q["group"])
            for q in groups
            if q["kind"] == kind and int(q["order"]) == order
        ]
        a = array[rows, :]
        arg = np.argwhere(a[key])
        pred = a[a[key]]["alternate"]
        z = arg[np.argmin(pred)]
        x, y = rows[z[0]], z[1]
        b = array[x, y]
        g = grid[y]
        h = groups[x]
        total.append(
            dict(
                kind=kind,
                order=order,
                criterion=key,
                accepted=len(arg),
                tested=a.size,
                minimum=b["alternate"],
                maximum=pred.max(),
                median=np.median(pred),
                lowest_excess=a[a[key]]["excess"].min(),
                rule=h["rule"],
                gain=h["gain"],
                filter=g["filter"],
                offset=g["offset"],
                width=g["width"],
                sse=b["loss"],
                leak=b["leak"],
            )
        )
    write("passband", total)
