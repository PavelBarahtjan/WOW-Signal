"""Conditional readout test. This estimates a readout probability for a given pulse and rule.

Sample the continuous residual compatible with each printed bin by drawing
a uniform quantile from its truncated Normal (or scaled t4) distribution.
Disjoint intervals for ±1 are mixed in proportion to their masses. Propagate
the observed history, with normalized weights, by stratified resampling.
Compare two held-out features of the next six positions, conditional on the
blank before '6', the bright sequence of one sign, and the specified input.
"""

from .tables import write
from .receiver import (
    byname,
    fit,
    voltage,
    deterministic,
    times,
    ch,
    ind,
    quiet,
    before,
    after,
)
import numpy as np
from scipy.special import ndtr, ndtri, stdtr, stdtrit


def step(b, s, x, r, rounding=0):
    if r.mode == "none":
        return b, s
    v = x - b
    good = abs(v) <= s * r.cut
    high = np.zeros_like(v)
    if r.mode == "partial":
        high = np.sign(v) * (r.cut * s + r.frac * (abs(v) - r.cut * s))
    b = b + np.where(good, v, high) / r.nb
    ss = (x - b if r.post else v) ** 2
    new = np.sqrt(((r.nr - 1) * s * s + ss) / r.nr)
    if rounding:
        new = np.maximum(1.0, np.floor(new * rounding + 0.5)) / rounding
    return b, np.where(good, new, s)


def threshold(k, r):
    # Invert an output boundary on the updated branch. This is used only
    # for k <= 2 inside the gate or k >= 5 on the excluded branch.
    if r.post and k < r.cut:
        x = k * np.sqrt((r.nr - 1) / (r.nr - k**2)) / (1 - 1 / r.nb)
        assert x < r.cut
        return x
    return k


def truncate(mu, b, s, interval, noise, heavy=False):
    """Return a left-tail representation. Switch symmetry to avoid 1-CDF loss."""
    l, h = interval
    lo = (b + s * l - mu) / noise
    hi = (b + s * h - mu) / noise
    sign = np.where(hi + lo > 0.0, -1.0, 1.0)
    u0 = np.where(sign < 0, -hi, lo)
    u1 = np.where(sign < 0, -lo, hi)
    if heavy:
        p = stdtr(4, u0 * np.sqrt(2.0))
        dp = stdtr(4, u1 * np.sqrt(2.0)) - p
    else:
        p = ndtr(u0)
        dp = ndtr(u1) - p
    return sign, p, dp


def project(b, s, x, intervals, r, rng, noise=1.0, heavy=False, rounding=0):
    assert not (r.post and rounding)
    n = len(b)
    a = [truncate(x, b, s, q, noise, heavy) for q in intervals]
    weight = sum(t[2] for t in a)
    probability = np.mean(weight)
    assert 1.0e-260 < probability <= 1.0000001, probability
    # Keep an independent random shift for each stratum.
    cdf = np.cumsum(weight)
    idx = np.searchsorted(cdf, (np.arange(n) + rng.random(n)) * cdf[-1] / n)
    u = rng.random(n) * weight[idx]
    sign, p, dp = [j[idx] for j in a[0]]
    quantile = p + u
    if len(a) == 2:
        pick = u >= dp
        sign = np.where(pick, a[1][0][idx], sign)
        quantile = np.where(pick, a[1][1][idx] + (u - dp), quantile)
    quantile = quantile.clip(1.0e-300, 1.0 - 1.0e-15)
    v = stdtrit(4, quantile) / np.sqrt(2.0) if heavy else ndtri(quantile)
    val = x + noise * sign * v
    prior = b[idx]
    sd = s[idx]
    z = (val - prior) / sd
    assert np.logical_or.reduce(
        [(z >= l - 1.0e-7) & (z <= h + 1.0e-7) for l, h in intervals]
    ).all()
    b, s = step(prior, sd, val, r, rounding)
    return b, s, probability, weight.sum() ** 2 / (n * np.sum(weight**2))


def forecast(r, signal, rng, n, noise, heavy, rounding):
    # Start before the first conditioned blank. The deterministic history
    # accounts for any faint leading wing, not for unknown length receiver memory.
    det = deterministic(signal, r)
    b = np.full(n, det[56, 1])
    s = np.full(n, det[56, 2])
    if rounding:
        s = np.round(s * rounding) / rounding
    limit = threshold(1, r)
    pprior = []
    ess = []
    for i in range(56, 63):
        k = ch[i]
        bins = [(-limit, limit)] if k == 0 else [(k, k + 1)]
        b, s, p, f = project(b, s, signal[i], bins, r, rng, noise, heavy, rounding)
        pprior.append(p)
        ess.append(f)
    info = dict(
        entering_base=det[56, 1],
        entering_rms=det[56, 2],
        after_mean_b=np.mean(b),
        after_mean_rms=np.mean(s),
        first_blank=pprior[0],
        log_fit_bins=sum(np.log(pprior)),
    )
    two = threshold(2, r)
    hist = []
    for which in ["below2", "exact"]:
        m, q = b, s
        ps = []
        for i in quiet:
            if which == "below2":
                bins = [(-two, two)]
            elif ch[i] == 0:
                bins = [(-limit, limit)]
            else:
                bins = [(-two, -limit), (limit, two)]
            m, q, p, f = project(m, q, signal[i], bins, r, rng, noise, heavy, rounding)
            ps.append(p)
            ess.append(f)
            hist.append(dict(test=which, row=i, prob_given_previous=p, ess=f))
        info[which] = np.prod(ps)
        info["first_" + which] = ps[0]
    info["minimum_ess_ratio"] = min(ess)
    return info, hist


def example(name, shape, kind, noise, heavy, rounding, seed, n):
    r = byname[name]
    result, signal, _ = fit(r, 1, kind, shape)
    info, hist = forecast(
        r, signal, np.random.default_rng(seed), n, noise, heavy, rounding
    )
    if name == "fixed" and not heavy:
        assert np.isclose(
            info["below2"],
            np.prod(
                ndtr((2.0 - signal[quiet]) / noise)
                - ndtr((-2.0 - signal[quiet]) / noise)
            ),
            rtol=1e-11,
        )
    return (
        dict(
            rule=name,
            kind=kind,
            beam=shape,
            scale=noise,
            law="t4" if heavy else "normal",
            counts=rounding,
            n=n,
            seed=seed,
            amplitude=result["amplitude"],
            center=result["center_s"],
            width=result["width_s"],
            **info
        ),
        hist,
    )


def main():
    rows = []
    history = []
    settings = [("gauss", "finite", s, False, 0) for s in [0.8, 1.0, 1.2, 1.5]]
    settings += [
        ("sinc", "finite", 1.0, False, 0),
        ("gauss", 60.0, 1.0, False, 0),
        ("gauss", "finite", 1.0, True, 0),
    ]
    for name in [
        "fixed",
        "listing6",
        "partial50",
        "partial60",
        "freeze6",
        "freeze50",
        "post6",
        "post50",
        "partial15",
        "cap6",
    ]:
        other = (
            []
            if name in ("fixed", "post6", "post50")
            else [
                ("gauss", "finite", 1.0, False, 10),
                ("gauss", "finite", 1.0, False, 100),
            ]
        )
        for params in settings + other:
            main_case = params == settings[1]
            for rep in range(4 if main_case else 1):
                row, hist = example(
                    name, *params, 20261218 + rep, 32768 if main_case else 16384
                )
                rows.append(row)
                for h in hist:
                    history.append(dict(simulation=len(rows) - 1, **h))
                if rep == 0 and main_case:
                    print(
                        name,
                        "first blank, all below 2, all exact, min ESS",
                        *[
                            format(row[k], ".5g")
                            for k in (
                                "first_exact",
                                "below2",
                                "exact",
                                "minimum_ess_ratio",
                            )
                        ],
                        flush=True
                    )
    write("conditioned", rows)
    write("conditioning_sequence", history)
    print(
        "Smallest normalized effective sample prior to resampling",
        min(q["minimum_ess_ratio"] for q in rows),
    )
