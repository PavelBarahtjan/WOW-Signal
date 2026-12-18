"""Test how the channel and oscillator conventions vary between dates."""

from itertools import product
from collections import defaultdict
import numpy as np
from scipy.integrate import cumulative_trapezoid

from .tables import DATA, read, write
from .calibration import C, HYDROGEN, CHANNELS, interpolate, template, unit
from .coordinates import Time, SkyCoord, corr, solar, u, vlsr


def compare(s, month, pointing):
    tag = month + "_" + pointing if month == "Feb" else month
    sky = s[tag + "_sky"]
    cr = s[tag + "_correction"]
    lo = s[month + "_oscillator"]
    ink = s[month + "_ink"]
    axis = s["Feb_velocity" if month == "Feb" else "velocity"]
    integral = cumulative_trapezoid(sky, axis, axis=-1, initial=0)
    obs = unit(ink[12:])
    q = HYDROGEN / 1e6 * (1 + cr[:, :, None] / C)
    half = 0.005 * C / q
    for a, b, ref in product([-1, 1], [1, -1], range(119800, 120201, 4)):
        freq = (
            1420.4056
            + (
                a * (lo[None, :, None] - 120000)
                + a * (120000 - ref)
                + 10 * b * (CHANNELS - 25.5)
            )
            * 0.001
        )
        v = C * (1 - freq / q)
        if (v - half).min() < axis[0] or (v + half).max() >= axis[-1]:
            continue
        beams = (
            interpolate(axis, integral, v + half, "plane")
            - interpolate(axis, integral, v - half, "plane")
        ) / (2 * half)
        row = dict(
            month=month, pointing=pointing, rows=len(obs), a=a, b=b, reference_kHz=ref
        )
        for key, alpha in zip(
            ["direct", "three", "ten", "fast"], [None, 1 / 15, 1 / 50, 1 / 6]
        ):
            model = template(beams, alpha)[12:]
            row[key] = np.sum(obs * unit(model))
        yield row


def january(cloud):
    # The January comparison sightline and the two oscillator readings
    # are from the January signal in Figs. 5 and 6 of the Arecibo preprint.
    sc = SkyCoord("01h18m10s -23d53m04s")
    time = Time("1978-01-17T23:00:00", scale="utc")
    correction = corr(
        sc, time + np.array([-86400.0, -900.0, 0.0, 900.0, 86400.0]) * u.s
    ) + solar(sc)
    peak = cloud[0, np.argmax(cloud[1])]
    for lo in [119.722, 119.723]:
        for a, b, ref in [
            (-1, 1, 120.0),
            (1, 1, 119.9),
            (1, -1, 119.9),
            (1, -1, 120.1),
        ]:
            freq = 1420.4056 + a * (lo - ref) + b * (24 - 25.5) * 0.01
            values = vlsr(freq, correction)
            yield dict(
                LO_MHz=lo,
                a=a,
                b=b,
                reference_MHz=ref,
                sky24_MHz=freq,
                lsr=values[2],
                jan_min=values.min(),
                jan_max=values.max(),
                actual_peak_kms=peak,
            )


def seconds(value):
    return int(value[:2]) * 3600 + int(value[2:4]) * 60 + int(value[-2:])


def main():
    seams = read("february", DATA)
    assert len(seams) == 59
    for i, row in enumerate(seams):
        assert row["left"] == f"025-{607+i}" and row["right"] == f"025-{608+i}"
        for field, key in [("RA", "dr"), ("EST", "dt")]:
            diff = (seconds(row[field + "2"]) - seconds(row[field + "1"])) % 86400
            assert diff == int(row[key]) and 12 <= diff <= 14
    with np.load(DATA / "season.npz") as s:
        write("january", january(s["Jan_cloud"]))
        grid = []
        for month in ["Sep", "Dec", "Feb"]:
            for pointing in (
                ["clock", "unchanged", "printed"] if month == "Feb" else ["printed"]
            ):
                grid.extend(compare(s, month, pointing))
    write("season_grid", grid)
    groups = defaultdict(list)
    for row in grid:
        groups[row["month"], row["pointing"]].append(row)
    best = []
    for (month, method), group in groups.items():
        for mode in ["direct", "three", "ten", "fast"]:
            opt = max(group, key=lambda q: q[mode])
            best.append(
                dict(
                    month=month,
                    pointing=method,
                    mode=mode,
                    a=opt["a"],
                    b=opt["b"],
                    reference_kHz=opt["reference_kHz"],
                    r=opt[mode],
                    rows=opt["rows"],
                )
            )
    write("season_best", best)
