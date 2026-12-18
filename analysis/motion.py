"""Compare printouts at the same declination without a survey map.

The relative shift tests the oscillator and channel signs. A constant
frequency offset cancels from the comparison.
"""

import numpy as np
from collections import defaultdict
from itertools import combinations, product
from scipy.interpolate import interp1d
from scipy.signal.windows import tukey
from .coordinates import (
    SkyCoord,
    Time,
    u,
    oh,
    p,
    original,
    c,
    ref,
    corr,
    solar,
    point,
    FK5,
)
from .calibration import center
from .tables import read, decode, DATA, write


class Field:
    def __init__(self, name, t, lo, x, dec, day):
        self.name = name
        self.t = t
        self.lo = lo
        self.x = x
        s = Time(day, scale="utc")
        self.when = s + (t + 18000 - 5) * u.s
        eq = FK5(equinox=s)
        anchor = point(p["ra_deg"][0]).transform_to(FK5(equinox=original))
        d = (
            anchor.ra.deg * 240
            - original.sidereal_time("mean", longitude=oh.lon).hour * 3600
        )
        pos = self.when.sidereal_time("mean", longitude=oh.lon).hour * 3600 + d
        dec_of_date = point(np.mod(pos / 240, 360), dec).transform_to(eq).dec
        sky = SkyCoord(ra=pos / 240 * u.deg, dec=dec_of_date, frame=eq).icrs
        self.ra = sky.ra.deg * 240
        self.de = sky.dec.deg
        self.cr = corr(sky, self.when) + solar(sky)
        assert np.all(np.diff(self.ra) > 0)
        self.pos = np.stack([self.lo, self.cr, self.de], axis=1)

    def interp(self, grid, data):
        return interp1d(self.ra, data, axis=0)(grid)


def offset(a, b, g):
    la, va, da = a.interp(g, a.pos).T
    lb, vb, db = b.interp(g, b.pos).T
    df = 1000 * ref * (vb - va) / (c + va)
    return lb - la, df, (db - da) * 60


def readings():
    fields = defaultdict(list)
    for q in read("scans", DATA):
        if int(q["score"]):
            fields[q["field"], int(q["day"])].append(q)
    for name in ["plane", "near"]:
        f = {}
        steps = {}
        for (field, d), rows in sorted(fields.items()):
            if field != name:
                continue
            steps[d] = int(rows[0]["dec_step"])
            t = np.array([int(q["time"]) for q in rows])
            lo = np.array([int(q["lo_khz"]) for q in rows])
            data = np.array([decode(q["codes"]) for q in rows])
            assert np.all(np.diff(t) > 0)
            if name == "near":
                data = data[:, 4:]
            f[d] = Field(
                str(d), t, lo, data, p["dec_deg"] + steps[d] / 60, "1977-08-15"
            )
        for i, j in combinations(f, 2):
            if steps[i] == steps[j]:
                yield name, i, j, f[i], f[j], steps[i]


def overlap(a, b):
    lo = max(a.ra.min(), b.ra.min())
    hi = min(a.ra.max(), b.ra.max())
    margin = 19.0
    g = np.arange(np.ceil((lo + margin) / 12.0) * 12.0, hi - margin, 12.0)
    mask = np.ones(len(g), bool)
    for q in [a, b]:
        for i in np.flatnonzero(np.diff(q.ra) > 20.1):
            mask &= (g < q.ra[i] - margin) | (g > q.ra[i + 1] + margin)
    return g[mask]


def band(x, field, subset):
    if subset == "inner":
        start = 7 if field == "plane" else 3
        return x[:, start : start + 36]
    return x


def prep(z, taper):
    w = center(z)
    if taper:
        w = w * tukey(w.shape[-1], 0.30)
    return w / np.linalg.norm(w)


def fourier(x, y, taper=True):
    a = prep(x, taper)
    b = prep(y, taper)
    n = 129
    fs = np.fft.fft(a, n=n, axis=-1).conj() * np.fft.fft(b, n=n, axis=-1) / n
    omega = 2j * np.pi * np.fft.fftfreq(n)

    def score(lag):
        lag = np.asarray(lag)
        if lag.ndim == 0:
            return (fs.sum(0) @ np.exp(omega * lag)).real.item()
        return np.sum(fs * np.exp(omega * lag[:, None])).real

    assert abs(score(0) - np.sum(a * b)) < 1.0e-10
    assert abs(score(1) - np.sum(a[:, :-1] * b[:, 1:])) < 1.0e-10
    assert abs(score(-2) - np.sum(a[:, 2:] * b[:, :-2])) < 1.0e-10

    def scan(grid):
        return (np.exp(omega[None, :] * grid[:, None]) @ fs.sum(0)).real

    return score, scan


def self_check():
    # Zero marginal sums keep the normalization from adding a tapered pedestal.
    a = np.zeros((2, 48))
    a[0, 16] = 1
    a[1, 16] = -1
    a[:, 18] = -a[:, 16]
    b = np.roll(a, 3, axis=1)
    score, scan = fourier(a, b)
    grid = np.linspace(-5, 5, 101)
    assert grid[np.argmax(scan(grid))] == 3 and score(3) > 0.9999


def main():
    self_check()
    pairs = []
    traces = []
    foot = []
    for region, i, j, a, b, step in readings():
        g = overlap(a, b)
        base = dict(field=region, first=i, second=j, dec_offset=step, rows=len(g))
        foot.append(base)
        if len(g) < 36:
            continue
        dl, df, dc = offset(a, b, g)
        assert abs(dc).max() < 0.01
        # df = predicted change in observed frequency of a line fixed in the LSR.
        # The small use of the rest frequency instead of a frequency within its
        # neighboring 0.5 MHz is immaterial here. Both LO differences are measured.
        signs = {
            "low": (-1, 1),
            "published": (1, -1),
            "lower_reverse": (-1, -1),
            "upper_reverse": (1, 1),
        }
        shifts = {k: (df - k1 * dl) / (10 * k2) for k, (k1, k2) in signs.items()}
        shifts["static"] = 0.0
        for mode, subset in product(["cap3", "ink"], ["all", "inner"]):
            aa = band(a.x, region, subset).clip(max=3 if mode == "cap3" else 1)
            bb = band(b.x, region, subset).clip(max=3 if mode == "cap3" else 1)
            for lag, taper in [(0, True), (0, False), (-24, True), (24, True)]:
                va = a.interp(g - lag / 2, aa)
                vb = b.interp(g + lag / 2, bb)
                score, curve = fourier(va, vb, taper)
                d0 = dict(
                    **base,
                    measure=mode,
                    channels=subset,
                    lag=lag,
                    taper=int(taper),
                    dL=np.median(dl),
                    dF=np.median(df),
                    median_low=np.median(shifts["low"]),
                    median_pub=np.median(shifts["published"])
                )
                r = {k: score(delta) for k, delta in shifts.items()}
                grid = np.arange(-150, 151) / 50.0
                vals = curve(grid)
                best = np.argmax(vals)
                pairs.append(
                    dict(
                        **d0,
                        **r,
                        winner=max(r, key=r.get),
                        peak_r=vals[best],
                        peak_shift=grid[best],
                        low_minus_pub=r["low"] - r["published"],
                        edge=int(best in [0, len(grid) - 1])
                    )
                )
                if lag == 0 and taper and subset == "all":
                    for g0, v in zip(grid, vals):
                        traces.append(dict(**base, measure=mode, delta=g0, r=v))
    write("motion_footprint", foot)
    write("motion_pairs", pairs)
    write("motion_curves", traces)
    grp = defaultdict(list)
    for q in pairs:
        k = tuple(q[x] for x in ("field", "measure", "channels", "lag", "taper"))
        grp[k].append(q)
    results = []
    for key, rr in grp.items():
        dirs = sorted({q["dec_offset"] for q in rr})
        for unit in ["date pair", "declination"]:
            row = dict(zip(("field", "measure", "channels", "lag", "taper"), key))
            row.update(
                average=unit,
                pairs=len(rr),
                declinations=len(dirs),
                low_beats_published=sum(q["low_minus_pub"] > 0 for q in rr),
                best=sum(q["winner"] == "low" for q in rr),
            )
            for name in [
                "low",
                "published",
                "lower_reverse",
                "upper_reverse",
                "static",
                "low_minus_pub",
            ]:
                if unit == "date pair":
                    vals = [q[name] for q in rr]
                else:
                    vals = [
                        np.mean([q[name] for q in rr if q["dec_offset"] == d])
                        for d in dirs
                    ]
                row[name] = np.mean(vals)
            results.append(row)
    write("motion_pooled", results)
