"""Predict the Milky Way signal in the 50 channels and test the frequency scale.

Inputs are in print order. The two fields have separate HI4PI velocity axes.
The LAB array follows the entire row table. All frequencies below are in Hz
unless the variable or column gives a different unit.
"""

from collections import defaultdict
from itertools import groupby, product
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.signal import lfilter

from .tables import DATA, ORIGINAL, decode, read, write

C = 299792.458
HYDROGEN = 1420405751.768
REFERENCE = 1420405600.0
SIDEREAL = 1.00273790935
CENTER = 80165.8282187499
LOW = (-1, 1, 120000)
PUBLISHED = (1, -1, 120100)
CHOICES = list(product([-1, 1], [1, -1], [119900, 120000, 120100]))
CHANNELS = np.arange(1, 51)
MODES = {"direct": None, "slow": 1 / 50, "fast": 1 / 6}


def MHz(setting):
    """Channel 2 at the row marked U."""
    a, b, zero = setting
    return round(1420.4056 + (a * (120185 - zero) - 235 * b) / 1000, 7)


def center(z):
    return z - z.mean(0, keepdims=True) - z.mean(1, keepdims=True) + z.mean()


def unit(z, split=0):
    if split:
        x = np.vstack((center(z[:split]), center(z[split:])))
    else:
        x = center(z)
    return x / np.linalg.norm(x)


def template(beams, alpha):
    wave = beams[0] - beams[1]
    if alpha is None:
        return abs(wave)
    mean, _ = lfilter([alpha], [1, alpha - 1], wave, axis=0, zi=(1 - alpha) * wave[:1])
    return abs(wave - mean)


class Run:
    def __init__(self, records, spectra):
        self.records = records
        self.field = records[0]["field"]
        self.day = int(records[0]["day"])
        self.index = int(records[0]["run"])
        self.channels = CHANNELS if self.field == "plane" else CHANNELS[CHANNELS != 2]
        self.obs = np.asarray([decode(q["codes"]) for q in records])
        self.time = np.asarray([int(q["time"]) for q in records])
        self.lo = np.asarray([int(q["lo_khz"]) for q in records])
        self.cr = np.asarray(
            [[float(q[s + "_kms"]) for q in records] for s in ("P", "N")]
        )
        self.v, sky, self.v_lab, self.lab = spectra
        self.integral = cumulative_trapezoid(sky, self.v, axis=-1, initial=0.0)
        assert all(int(q["score"]) == int(i >= 12) for i, q in enumerate(records))

    def predict(self, survey, a, b, zero, channels=CHANNELS):
        nu = (
            REFERENCE
            + 1000 * a * (self.lo[:, None] - zero)
            + 10000 * b * (channels[None, :] - 25.5)
        )
        factor = 1 + self.cr[:, :, None] / C
        if survey == "LAB":
            speed = C * (1 - nu[None, :, :] / HYDROGEN / factor)
            return interpolate(self.v_lab, self.lab, speed)
        n0 = HYDROGEN * factor
        speed = C * (1 - nu[None, :, :] / n0)
        delta = C * 5000 / n0
        # Integrate the sampled spectrum over the 10 kHz passband.
        top = interpolate(self.v, self.integral, speed + delta, self.field)
        bottom = interpolate(self.v, self.integral, speed - delta, self.field)
        return (top - bottom) / (2 * delta)

    def windows(self):
        yield self.field, np.arange(12, len(self.obs)), 0
        if self.field != "near":
            return
        if self.day == 15:
            page = np.array(
                [i for i, q in enumerate(self.records) if q["page"] == "wow-034"]
            )
            raw = read("event", ORIGINAL)
            assert len(page) == len(raw) == 82
            for i, q in zip(page, raw):
                assert self.records[i]["codes"] == q["channels_1_to_50"]
                assert self.lo[i] == round(float(q["LO2_MHz"]) * 1000)
                assert self.time[i] - self.time[page[60]] == int(q["t_s_from_U"])
            yield "outside", np.r_[page[:57], page[63:]], 0
            yield "before", page[:57], 0
            yield "after", page[63:], 0
        dt = self.time - (CENTER + (self.day - 15) * 86400 / SIDEREAL)
        valid = np.arange(len(dt)) >= 12
        left = np.flatnonzero((dt >= -180) & (dt < -36) & valid)
        right = np.flatnonzero((dt >= 36) & (dt < 180) & valid)
        if min(len(left), len(right)) >= 10:
            if self.day == 15:
                assert np.array_equal(
                    np.r_[left, right], np.r_[page[45:57], page[63:75]]
                )
            yield "flanks", np.r_[left, right], 0
            yield "separate", np.r_[left, right], len(left)


def interpolate(axis, y, target, field=None):
    if field == "plane":
        idx = (target - axis[0]) / (axis[1] - axis[0])
        i = idx.astype(int)
        f = idx - i
    else:
        i = np.searchsorted(axis, target) - 1
        if i.min() < 0 or i.max() + 1 >= len(axis):
            raise ValueError("Velocity outside survey coverage")
        f = (target - axis[i]) / (axis[i + 1] - axis[i])
    if i.min() < 0 or i.max() + 1 >= len(axis):
        raise ValueError("Velocity outside survey coverage")
    lo = np.take_along_axis(y, i, -1)
    hi = np.take_along_axis(y, i + 1, -1)
    if field == "near":
        return lo + (hi - lo) * f
    return (1 - f) * lo + f * hi


def runs():
    records = read("scans", DATA)
    offset = 0
    with np.load(DATA / "lab.npz") as f:
        lab, vel_lab = f["kelvin"], f["velocity"]
    for field, subset in groupby(records, lambda q: q["field"]):
        with np.load(DATA / f"{field}.npz") as f:
            sky, vel = f["kelvin"], f["velocity"]
        pos = 0
        for _, chunk in groupby(subset, lambda q: (q["day"], q["run"])):
            rows = list(chunk)
            n = len(rows)
            yield Run(
                rows, (vel, sky[:, pos : pos + n], vel_lab, lab[:, offset : offset + n])
            )
            offset += n
            pos += n
        assert pos == sky.shape[1]
    assert offset == lab.shape[1] == len(records)


def fixed_scores(run, scores):
    ix = run.channels - 1
    windows = list(run.windows())
    weight = {}
    for part, rows, split in windows:
        x = run.obs[rows][:, ix]
        weight[part] = (unit(x.clip(max=3), split), unit(x.clip(max=1), split))
    for survey, choice in product(["HI4PI", "LAB"], CHOICES):
        beams = run.predict(survey, *choice)
        for mode, alpha in MODES.items():
            model = template(beams, alpha)
            for part, rows, split in windows:
                v = unit(model[rows][:, ix], split)
                values = [np.sum(v * x) for x in weight[part]]
                scores[survey, part, run.day, mode, choice].append((len(rows), *values))


def aggregate(scores):
    groups = defaultdict(dict)
    daily, ranks = [], []
    for (survey, part, day, mode, choice), data in sorted(scores.items()):
        n, x, y = np.asarray(data).T
        r, binary = np.average([x, y], axis=1, weights=n)
        a, b, zero = choice
        row = dict(
            survey=survey,
            field=part,
            day=day,
            mode=mode,
            rows=int(n.sum()),
            a=a,
            b=b,
            zero_khz=zero,
            ch2_MHz=MHz(choice),
            r=r,
            binary=binary,
        )
        daily.append(row)
        groups[survey, part, day, mode][choice] = row
    for (survey, part, day, mode), group in groups.items():
        assert len(group) == 12
        for metric in ["r", "binary"]:
            order = sorted(group, key=lambda key: -group[key][metric])
            other = next(k for k in order if k not in (LOW, PUBLISHED))
            ranks.append(
                dict(
                    survey=survey,
                    field=part,
                    mode=mode,
                    day=day,
                    metric=metric,
                    rows=group[LOW]["rows"],
                    low=group[LOW][metric],
                    published=group[PUBLISHED][metric],
                    other=group[other][metric],
                    other_ch2=MHz(other),
                    winner=MHz(order[0]),
                    rank_low=order.index(LOW) + 1,
                    rank_pub=order.index(PUBLISHED) + 1,
                )
            )
    write("frequency_scores", daily)
    write("frequency_ranks", ranks)
    return ranks


def grid_scores(run, grid):
    """Evaluate each distinct sky frequency once for a given oscillator sign."""
    field = run.field
    channels = run.channels
    data = unit(run.obs[12:, channels - 1].clip(max=3))
    pivots = np.arange(-280, 126, 5) if field == "plane" else np.arange(-360, 246, 5)
    for a in [-1, 1]:
        shift = 180 * a if field == "near" else 0
        offsets = pivots - shift
        support = np.unique(
            [10 * b * (channels[:, None] - 25.5) + offsets for b in [1, -1]]
        )
        beams = run.predict("HI4PI", a, 1, 120000, 25.5 + support / 10)
        signal = template(beams, MODES["slow"])[12:]
        for b, offset in product([-1, 1], offsets):
            select = np.searchsorted(support, 10 * b * (channels - 25.5) + offset)
            r = np.sum(data * unit(signal[:, select]))
            grid[field, a, b, offset, offset + shift][run.day].append((len(data), r))


def averages(grid):
    for (field, a, b, offset, pivot), days in sorted(grid.items()):
        values = []
        for samples in days.values():
            n, r = np.asarray(samples).T
            values.append(np.average(r, weights=n))
        yield dict(
            field=field,
            a=a,
            b=b,
            alpha=offset,
            at_pivot=pivot,
            ch2=MHz((a, b, 120000 - a * offset)),
            days=len(days),
            r=np.mean(values),
        )


def main():
    scores = defaultdict(list)
    grid = defaultdict(lambda: defaultdict(list))
    for run in runs():
        fixed_scores(run, scores)
        grid_scores(run, grid)
    ranks = aggregate(scores)
    write("offset_average", averages(grid))
    for survey, field in product(
        ["HI4PI", "LAB"], ["plane", "near", "flanks", "separate", "outside"]
    ):
        rows = [
            r
            for r in ranks
            if (r["survey"], r["field"], r["mode"], r["metric"])
            == (survey, field, "slow", "r")
        ]
        print(
            survey,
            field,
            len(rows),
            sum(q["rank_low"] == 1 for q in rows),
            *[round(np.mean([q[k] for q in rows]), 6) for k in ["low", "published"]],
        )
