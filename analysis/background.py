"""Test the background and a constant frequency in the long August run.

The high character readings outside the event page are approximate.
The exclusion column marks cells rejected on visual inspection.
"""

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
from scipy.stats import norm
from .tables import read, write, DATA, decode
from .returns import clock, width, sep, epoch, data
from . import event as tp

slide = sliding_window_view


def checked():
    r = read("long_run", DATA)
    t = np.array([int(q["seconds"]) for q in r])
    l = np.array([int(q["lo_khz"]) for q in r])
    x = np.array([decode(q["chars"]) for q in r])
    pg = np.array([q["page"] for q in r])
    k = next(i for i, q in enumerate(r) if q["page"] == "wow-034" and q["row0"] == "57")
    good = np.ones_like(x, bool)
    for i, q in enumerate(r):
        if q["excluded"]:
            for j in q["excluded"].split(","):
                good[i, int(j) - 1] = False
    assert (x[pg == "wow-034"] == tp.x).all()
    assert (~good).sum() == 19
    return r, t, l, x, pg, good, k


def noise():
    r, t, l, x, pg, good, k = checked()
    active = x.clip(max=6).mean(1)
    measurements = []
    runs = []
    trans = []
    assert (np.diff(t) >= 10).all()
    away = (np.arange(len(t)) < k) | (np.arange(len(t)) >= k + 6)
    sets = [
        ("all", away),
        ("outside1.2", away & (active < 1.2)),
        ("outside0.8", away & (active < 0.8)),
        ("same_page", away & (pg == "wow-034")),
    ]
    for subset, mask in sets:
        for label, ix in [
            ("all", np.arange(50)),
            ("channel2", [1]),
            ("neighbors", [0, 2]),
            ("other", np.delete(np.arange(50), 1)),
        ]:
            a = x[:, ix]
            base = mask[:, None] & good[:, ix]
            seq = slide(a, 6, axis=0)
            eligible = slide(base, 6, axis=0).all(-1)
            pred = seq[eligible]
            w = a[base]
            mags = dict(
                sample=subset,
                channels=label,
                rows=int(mask.sum()),
                cells=len(w),
                valid_sixes=len(pred),
            )
            thresholds = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]
            for m in thresholds:
                j = mags.copy()
                j.update(
                    threshold=m,
                    exceed=int(sum(w >= m)),
                    frac=np.mean(w >= m),
                    unit_normal=2 * norm.sf(m),
                    scale_from_tail=(
                        m / norm.isf(0.5 * np.mean(w >= m)) if np.any(w >= m) else None
                    ),
                    runs_ge=int(np.sum((pred >= m).all(1))),
                    runs_less=int(np.sum((pred < m).all(1))),
                )
                measurements.append(j)
            rec = dict(
                **mags,
                blank=np.mean(w == 0),
                p_ge2=np.mean(w >= 2),
                p_ge5=np.mean(w >= 5),
                max_code=np.max(w),
                p6_below2=np.mean((pred < 2).all(1)),
                exact6=np.mean((pred == [0, 1, 1, 0, 0, 1]).all(1)),
                n6_above4=np.sum((pred >= 5).all(1)),
                p6_blank=np.mean((pred == 0).all(1))
            )
            runs.append(rec)
            if label in ("all", "channel2"):
                print(
                    subset,
                    label,
                    "n, blank, >=2, >=5, max, 6 below 2, 6 blank, >=5x6",
                    rec["cells"],
                    *[
                        round(rec[key], 5)
                        for key in (
                            "blank",
                            "p_ge2",
                            "p_ge5",
                            "max_code",
                            "p6_below2",
                            "p6_blank",
                            "n6_above4",
                        )
                    ]
                )
        for limit in [2, 3, 4, 5, 6]:
            # Strict local maxima relative to the previous point. No assumptions about the sign.
            for group, idx in [("channel2", [1]), ("all", np.arange(50))]:
                z = x[:, idx]
                b = mask[:, None] & good[:, idx]
                u = slide(z, 13, axis=0)
                w = slide(b, 13, axis=0).all(-1)
                s = (
                    w
                    & (u[:, :, 6] >= limit)
                    & (u[:, :, 5] < limit)
                    & (u[:, :, 7] < limit)
                )
                m = u[s]
                if not len(m):
                    continue
                trans.append(
                    dict(
                        sample=subset,
                        channels=group,
                        first_code=limit,
                        n=len(m),
                        blank_next=np.mean(m[:, 7] == 0),
                        next6_below2=np.mean(np.max(m[:, 7:], axis=1) < 2),
                        prev6_below2=np.mean(np.max(m[:, :6], axis=1) < 2),
                        mean_both=round(m[:, [5, 7]].mean(), 6),
                    )
                )
    write("noise_cells", measurements)
    write("noise_sequences", runs)
    write("noise_singles", trans)
    # Broad excursions. Keep full windows, including threshold crossings.
    high = np.flatnonzero(active >= 1.6)
    episodes = []
    examples = []
    for idx in np.split(high, np.flatnonzero(np.diff(high) > 5) + 1):
        left, right = idx[0], idx[-1]
        peak = idx[np.argmax(active[idx])]
        row = dict(
            group=len(episodes),
            first=left,
            last=right,
            start=clock(t[left]),
            end=clock(t[right]),
            start_page=pg[left],
            end_page=pg[right],
            n_high=len(idx),
            peak_int=peak,
            peak=active[peak],
            post_mean=(
                active[right + 1 : right + 7].mean() if right + 7 < len(t) else None
            ),
        )
        if len(idx) >= 8:
            print(
                "broad",
                row["group"],
                left,
                right,
                row["start"],
                row["end"],
                pg[peak],
                round(active[peak], 2),
            )
            for ii in range(max(0, left - 18), min(len(x), right + 31)):
                examples.append(
                    dict(
                        group=row["group"],
                        i=ii,
                        clock=clock(t[ii]),
                        page=pg[ii],
                        row0=r[ii]["row0"],
                        oscillator=l[ii],
                        mean=active[ii],
                        median=np.median(x[ii]),
                        below2=np.mean(x[ii] < 2),
                        ge3=(x[ii] >= 3).sum(),
                        ge5=(x[ii] >= 5).sum(),
                        ch2=x[ii, 1],
                        codes=r[ii]["chars"],
                    )
                )
        episodes.append(row)
    write("noise_episodes", episodes)
    write("noise_profiles", examples)


def fixed():
    s, t, lo, x, pg, good, k = checked()
    x[~good] = 0
    event = np.arange(k, k + 6)
    j0 = event[3]
    assert 120185 == lo[j0]
    a = np.arange(len(t))

    # Unit offset on the printed frequency grid. Positive is a higher frequency
    # under the 2025 paper and a lower frequency for the proposed low first LO.
    def indices(delta):
        return np.floor(1.5 + (lo - 120185 - delta) / 10).astype(int)

    def values(j):
        return x[a, j.clip(0, 49)]

    def maximum_run(b):
        return int(np.diff(np.r_[-1, np.flatnonzero(~b), len(b)]).max() - 1)

    rows = []
    high = []
    mid = []
    control = []
    tolerance = []
    dt = t - t[j0]
    steps = np.arange(-54.5, 45, 1) * 0.1
    for d in np.r_[steps, 0.0, -1.4]:
        ix = indices(d)
        good = (ix >= 0) & (ix < 50)
        z = values(ix)
        centered = np.all(ix[event] == 1)
        sample = good.copy()
        sample[event] = False
        chosen = np.flatnonzero(good)
        first = chosen[0]
        last = chosen[-1]
        assert len(chosen) == last - first + 1
        n = sample.sum()
        sel = z[sample]
        q = sliding_window_view(sample, 6).all(1)
        w = sliding_window_view(z, 6)
        yy = w[q]
        benefit = yy.clip(max=6).sum(1)
        pick = np.flatnonzero(q)[benefit.argmax()]
        rows.append(
            dict(
                offset_kHz=round(d, 3),
                valid_six=int(centered),
                short_of_boundary=int(-5 < d < 4),
                start=clock(t[first]),
                end=clock(t[last]),
                n_total=len(chosen),
                other_rows=n,
                live_seconds=n * 10,
                printed=int((sel > 0).sum()),
                ch_max=int(ix[good].max() + 1),
                max_print=sel.max(),
                ge5=(sel >= 5).sum(),
                run_ge3=maximum_run((z >= 3) & sample),
                run_ge5=maximum_run((z >= 5) & sample),
                best_six_sum=benefit.max(),
                max_min6=yy.min(1).max(),
                best_start=clock(t[pick]),
                best_page=pg[pick],
                codes=",".join(map(str, z[pick : pick + 6])),
            )
        )
        for b in np.flatnonzero((z >= 5) & sample):
            high.append(
                dict(
                    offset=round(d, 3),
                    valid=int(centered),
                    page=pg[b],
                    row0=s[b]["row0"],
                    EST=clock(t[b]),
                    ch=int(ix[b] + 1),
                    LO=lo[b],
                    code=z[b],
                    row_mean=x[b].clip(max=6).mean(),
                )
            )
        # If the command were rounded, every exposure could move by half a kHz.
        # Take the larger code at an ambiguous edge. This is a generous envelope.
        weights = (
            np.abs(10 * (np.arange(1, 51)[None, :] - 2) - (lo[:, None] - 120185 - d))
            <= 5.5
        )
        extended = np.where(weights, x, -1).max(1)
        allowed = weights.any(1)
        allowed[event] = False
        keep = np.all(sliding_window_view(allowed, 6), axis=1)
        u = sliding_window_view(extended, 6)[keep]
        tolerance.append(
            dict(
                offset_kHz=round(d, 3),
                okay_for_Wow=int(np.all(weights[event, 1])),
                other_rows=allowed.sum(),
                six_min_max=u.min(1).max(),
                peak=extended[allowed].max(),
                max_run5=maximum_run((extended >= 5) & allowed),
            )
        )
        if d == 0:
            for b in chosen:
                mid.append(
                    dict(
                        page=pg[b],
                        row0=s[b]["row0"],
                        EST=clock(t[b]),
                        dt=dt[b],
                        LO=lo[b],
                        channel=ix[b] + 1,
                        code=z[b],
                        tied=int((lo[b] - 120185) % 10 == 5),
                        used=int(sample[b]),
                    )
                )
        # Same rows for every shifted track. Use all positions for which all
        # columns from -2 to +32 are in the receiver. Exclude +/- 2 min.
        if not centered:
            continue
        ok = (ix >= 2) & (ix <= 17) & (abs(dt) > 120)
        for step in range(-2, 33):
            arr = values(ix + step)
            use = ok & good
            v = arr[use]
            keep = sliding_window_view(use, 6).all(1)
            u = sliding_window_view(arr, 6)[keep]
            control.append(
                dict(
                    offset=round(d, 3),
                    channel_offset=step,
                    n=use.sum(),
                    windows=len(u),
                    sum=int(v.clip(max=6).sum()),
                    detected=int((v > 0).sum()),
                    strong5=int((v >= 5).sum()),
                    maxmin=u.min(1).max(),
                    maxsum=u.clip(max=6).sum(1).max(),
                )
            )
    r = [b for b in rows if b["valid_six"]]
    assert all(b["max_min6"] < 5 for b in r)
    for key in [
        "n_total",
        "other_rows",
        "ch_max",
        "max_print",
        "ge5",
        "run_ge3",
        "run_ge5",
        "best_six_sum",
        "max_min6",
    ]:
        print(key, min(g[key] for g in r), max(g[key] for g in r))
    print("Nominal", rows[-2])
    print("GBT receiver offset under lower solution", rows[-1])
    # Use only marks near the oscillator at the relevant time. Compare a single
    # transit profile to nonoverlapping event windows along the same tracks.
    stamps = sliding_window_view(t, 17)
    kept = stamps - stamps[:, 8, None]
    trials = []
    post = []
    for d in np.arange(-4.5, 4, 1.0):
        d = round(float(d), 2)
        j = indices(d)
        valid = (j >= 0) & (j < 50) & (abs(dt) > 65)
        mask = sliding_window_view(valid, 17).all(1)
        v = sliding_window_view(values(j), 17)
        h = np.exp(-4 * np.log(2) * (kept / width) ** 2)
        h -= h.mean(1, keepdims=True)
        sig = (h * v).sum(1) / (h * h).sum(1)
        peak = int(np.argmax(np.where(mask, sig, -np.inf)))
        print("profile", d, mask.sum(), round(sig[peak], 2), clock(t[peak + 8]))
        for i in np.flatnonzero(mask):
            trials.append(
                dict(
                    offset_kHz=d,
                    page=pg[i + 8],
                    row0=s[i + 8]["row0"],
                    EST=clock(t[i + 8]),
                    ch=j[i + 8] + 1,
                    amplitude=sig[i],
                )
            )
        post.append(
            dict(
                offset_kHz=d,
                n=mask.sum(),
                peak=sig[peak],
                EST=clock(t[peak + 8]),
                page=pg[peak + 8],
                event_center=sig[j0 - 8],
            )
        )
    write("fixed_rounding", tolerance)
    print(
        "Including possible rounding, strongest six minimum",
        max(r["six_min_max"] for r in tolerance),
    )
    for n, a0 in [
        ("fixed_rows", mid),
        ("fixed_tracks", rows),
        ("fixed_high", high),
        ("fixed_controls", control),
        ("fixed_profiles", trials),
        ("fixed_peaks", post),
    ]:
        write(n, a0)


def kernels(t, targets, fw=width):
    return np.exp((-4 * np.log(2) / fw**2) * (t[None, :] - targets[:, None]) ** 2)


def amp(t, x, c0, model="both", base=100.0, fw=width):
    # Match each crossing locally, with its own constant baseline. Values remain signed.
    def one(target):
        g = kernels(t, target, fw)
        selected = abs(t[None, :] - target[:, None]) <= base
        assert selected.sum(1).min() > 10
        z = (g - (g * selected).sum(1)[:, None] / selected.sum(1)[:, None]) * selected
        return (z @ x) / (z * z).sum(1)[:, None]

    a = one(c0)
    if model == "first":
        return a
    b = one(c0 + sep)
    if model == "min":
        return np.minimum(a, b)
    if model == "second":
        return b
    if model == "both":
        return 0.5 * (a + b)
    raise ValueError


def coefficients(dt, target):
    g = np.exp((-4 * np.log(2) / width**2) * (dt - target) ** 2)
    valid = abs(dt - target) <= 100
    assert np.min(valid.sum(1)) > 10
    z = (g - (g * valid).sum(1)[:, None] / valid.sum(1)[:, None]) * valid
    return z / (z * z).sum(1)[:, None]


def pairs(series, t, x, page):
    # Center on each printed row. A half window is 100 s. A spacing is 171.90 s.
    # Ten seconds is the minimum inter-row step in this set.
    first = 10
    last = 28
    w = first + last + 1
    k = np.arange(first, len(t) - last)
    dt = slide(t, w) - t[k, None]
    assert dt[:, 0].max() <= -100 and dt[:, -1].min() > sep + 100
    a, b = [coefficients(dt, q) for q in [0, sep]]
    # Exclude all channels whenever either reference window could contain any of the six Wow rows.
    valid = (
        t[k] + sep + 100
        < t[
            [
                j
                for j, r in enumerate(series)
                if r["page"] == "wow-034" and int(r["row0"]) == 57
            ][0]
        ]
    ) | (t[k] - 100 > 22 * 3600 + 16 * 60 + 34)
    # A local quiet test implemented independently of the scores.
    active = slide(x.clip(max=6).mean(1), w)
    low = active.max(1) < 1.2
    results = []
    high = []
    comparisons = []
    for d, r, t0, l, y0, _ in data():
        if d == 13:
            base = t0 - epoch(d)
            y = y0
            break
    for cap in [4, 1, 6]:
        z = slide(x.clip(max=cap), w, axis=0)
        f = np.einsum("ijk,ik->ij", z, a)
        g = np.einsum("ijk,ik->ij", z, b)
        for ii in [0, 100, 2097, len(k) - 1]:
            for key, val in [("first", f), ("second", g)]:
                q = amp(t - t[k[ii]], x.clip(max=cap), np.array([0.0]), key)
                assert np.max(abs(q[0] - val[ii])) < 1e-10
        for model, s in [("both", 0.5 * (f + g)), ("min", np.minimum(f, g))]:
            for offset in [0, 24, 28]:
                threshold = amp(base, y.clip(max=cap), np.array([offset]), model)[0, 1]
                for mode, good in [("all", valid), ("lower_background", valid & low)]:
                    ok = (s >= threshold) & good[:, None]
                    cnt = ok.sum(0)
                    sep_runs = (ok & ~np.vstack((np.zeros(50, bool), ok[:-1]))).sum(0)
                    m = np.argmax(np.where(good, s[:, 1], -np.inf))
                    i = k[m]
                    q = dict(
                        cap=cap,
                        metric=model,
                        goal_sec=offset,
                        controls=mode,
                        level=threshold,
                        per_ch=int(good.sum()),
                        all_channels=int(cnt.sum()),
                        ch2=int(cnt[1]),
                        all_groups=int(sep_runs.sum()),
                        ch2_groups=int(sep_runs[1]),
                        max_ch2=s[m, 1],
                        ch2_peak_page=page[i],
                        ch2_peak_row=series[i]["row0"],
                        ch2_peak_EST=clock(t[i]),
                    )
                    results.append(q)
                    if cap == 4 and offset == 28 and mode == "all":
                        for ii, j in zip(*np.where(ok)):
                            i = k[ii]
                            high.append(
                                dict(
                                    metric=model,
                                    EST=clock(t[i]),
                                    page=page[i],
                                    row0=series[i]["row0"],
                                    ch1=j + 1,
                                    first=f[ii, j],
                                    second=g[ii, j],
                                    score=s[ii, j],
                                    low=int(low[ii]),
                                )
                            )
                        for j in range(50):
                            m = np.argmax(np.where(valid, s[:, j], -np.inf))
                            i = k[m]
                            comparisons.append(
                                dict(
                                    metric=model,
                                    ch1=j + 1,
                                    n=int(cnt[j]),
                                    groups=int(sep_runs[j]),
                                    maximum=s[m, j],
                                    first=f[m, j],
                                    second=g[m, j],
                                    page=page[i],
                                    row0=series[i]["row0"],
                                    EST=clock(t[i]),
                                )
                            )
    write("run_pair_stats", results)
    write("run_pair_controls", high)
    write("run_pair_peaks", comparisons)


def adjacent_channels():
    """Count large values off channel 2 on the same page."""
    x = np.delete(tp.x, 1, axis=1)
    w = slide((x >= 6).sum(1), 6).sum(1)
    assert w[57] == 2 and (x >= 6).sum() == 4
    write(
        "neighbors",
        [dict(row0=i, high=int(high), event=int(i == 57)) for i, high in enumerate(w)],
    )
    print(
        "Windows with at least two large values off channel 2",
        sum(w >= 2),
        "of",
        len(w),
    )


def main():
    adjacent_channels()
    series, seconds, lo, obs, page, good, k = checked()
    pairs(series, seconds, np.where(good, obs, 0), page)

    noise()
    fixed()
