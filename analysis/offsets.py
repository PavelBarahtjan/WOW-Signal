"""Select an offset on 13 to 17 August and test the other dates separately."""

from collections import defaultdict
import numpy as np
from .calibration import runs, unit, template
from .tables import write


def frequency(a, b, z):
    return round(1420.4056 + (185 * a - 235 * b + z) / 1e3, 7)


def choices(field, subset):
    if subset == "inner":
        ch = np.arange(8, 44)
        grid = np.unique(np.r_[np.arange(-200, 126, 5), np.arange(-12, 13)])
    elif field == "plane":
        ch = np.arange(1, 51)
        grid = np.arange(-280, 126, 5)
    else:
        ch = np.delete(np.arange(1, 51), 1)
        grid = np.arange(-360, 246, 5)
    return ch, grid


def grid(field, d, j, x, make):
    rows = []
    for subset in ["inner", "full"]:
        ch, offsets = choices(field, subset)
        y = x[12:, ch - 1]
        u = unit(y.clip(max=3))
        v = unit(y.clip(max=1))
        for a in [-1, 1]:
            delta = 180 * a if field == "near" and subset == "full" else 0
            alphas = offsets - delta
            # Interpolate once, gathering identical frequencies wherever they recur.
            all_offsets = np.unique(
                np.concatenate(
                    [10 * b * (ch[:, None] - 25.5) + alphas for b in [1, -1]]
                )
            )
            h0 = make(a, 1, 120000, 25.5 + all_offsets / 10.0)
            for b in [1, -1]:
                for alpha in alphas:
                    req = 10 * b * (ch - 25.5) + alpha
                    ix = np.searchsorted(all_offsets, req)
                    assert np.array_equal(all_offsets[ix], req)
                    w = h0[:, :, ix]
                    if alpha in [0, -100]:
                        assert (
                            np.max(abs(w - make(a, b, 120000 - a * alpha, ch))) < 1.0e-7
                        )
                    base = dict(
                        field=field,
                        day=d,
                        run=j,
                        n=len(y),
                        channels=subset,
                        a=a,
                        b=b,
                        alpha=alpha,
                        at_pivot=alpha + delta,
                        ch2=frequency(a, b, alpha),
                    )
                    for mode, h in [
                        ("direct", abs(w[0] - w[1])),
                        ("slow", template(w, alpha=0.02)),
                        ("fast", template(w, 1 / 6)),
                    ]:
                        m = unit(h[12:])
                        rows.append(
                            dict(
                                **base, mode=mode, r=np.sum(u * m), binary=np.sum(v * m)
                            )
                        )
    return rows


def average(cases):
    byday = defaultdict(list)
    pooled = defaultdict(list)
    perday = []
    means = []

    def key(q):
        return (q["field"], q["channels"], q["mode"], q["a"], q["b"], q["alpha"])

    for q in cases:
        byday[(*key(q), q["day"])].append(q)
    for g in byday.values():
        a = g[0]
        weights = np.array([q["n"] for q in g])
        rec = {
            k: a[k]
            for k in (
                "field",
                "day",
                "channels",
                "mode",
                "a",
                "b",
                "alpha",
                "at_pivot",
                "ch2",
            )
        }
        rec.update(n=weights.sum(), runs=len(g))
        for name in ["r", "binary"]:
            rec[name] = np.average([q[name] for q in g], weights=weights)
        perday.append(rec)
        split = "original" if 13 <= int(a["day"]) <= 17 else "additional"
        for part in ["all", split]:
            pooled[(*key(a), part)].append(rec)
    write("offset_dates", perday)
    for k, g in pooled.items():
        a = g[0]
        rec = {
            j: a[j]
            for j in ("field", "channels", "mode", "a", "b", "alpha", "at_pivot", "ch2")
        }
        rec.update(which=k[-1], days=len(g), n=sum(q["n"] for q in g))
        for name in ["r", "binary"]:
            rec[name] = np.mean([q[name] for q in g])
        means.append(rec)
    write("offset_sensitivity", means)
    return means


def digest(means):
    winners = []
    pred = []
    lut = {}
    groups = defaultdict(list)
    for q in means:
        key = tuple(q[k] for k in ["field", "which", "channels", "mode", "a", "b"])
        groups[key].append(q)
        lut[(*key, q["alpha"])] = q
    for key, group in groups.items():
        field, which, cols, mode, a, b = key
        for met in ["r", "binary"]:
            opt = max(group, key=lambda q: q[met])
            extremes = [min(q["alpha"] for q in group), max(q["alpha"] for q in group)]
            rec = dict(
                **opt,
                metric=met,
                best=opt[met],
                gridlen=len(group),
                edge=int(opt["alpha"] in extremes)
            )
            winners.append(rec)
            if field == "plane" and which == "original" and cols == "inner":
                row = dict(
                    a=a,
                    b=b,
                    mode=mode,
                    metric=met,
                    alpha=opt["alpha"],
                    ch2=opt["ch2"],
                    train=opt[met],
                )
                label = ["plane_other", "near_old", "near_other", "near_all"]
                for lab, (f, w) in zip(
                    label,
                    [
                        ("plane", "additional"),
                        ("near", "original"),
                        ("near", "additional"),
                        ("near", "all"),
                    ],
                ):
                    z = lut[f, w, cols, mode, a, b, opt["alpha"]]
                    row[lab] = z[met]
                pred.append(row)
                if met == "r":
                    print(
                        "training",
                        mode,
                        a,
                        b,
                        "alpha",
                        opt["alpha"],
                        "U",
                        opt["ch2"],
                        "r",
                        *np.round(
                            [row[k] for k in ["train", "plane_other", "near_all"]], 4
                        )
                    )
            if which == "all" and cols == "full" and met == "r":
                print(
                    "full",
                    field,
                    mode,
                    a,
                    b,
                    "alpha",
                    opt["alpha"],
                    "U",
                    opt["ch2"],
                    "r",
                    round(opt[met], 4),
                )
    write("offset_best", winners)
    write("offset_predictions", pred)


def main():
    cases = []
    for run in runs():

        def make(a, b, z, ch):
            return run.predict("HI4PI", a, b, z, ch)

        cases.extend(grid(run.field, run.day, run.index, run.obs, make))
    digest(average(cases))
