"""Reproduce the targeted 2022 power searches and test their strongest peaks.

Default input is the per-window maximum for each search in the fine spectra.
The medium spectra and the lower receiver window are available offline.
The optional wide run calculates all fine maxima directly from the source blocks.
"""

import argparse
from collections import defaultdict
from itertools import product
import numpy as np
from .tables import write, read, DATA, ORIGINAL, OUT
from .green_bank import local, mad, dc, tunes, nu0, freq, power

fine_plan = dict(
    trial_drift_Hz_s=4, half_width_kHz=10, guard_dc_Hz=60, nominal_threshold=10
)
medium_plan = dict(
    guard_dc_bins=0,
    sum_channels=[1, 2, 4],
    integration_counts=[279, 67],
    half_width_kHz=10,
    nominal_threshold=7,
)


def search(z, ff, dt, mid, n, first_id=0):
    nt = len(z)
    fstep = (ff[1] - ff[0]) * 1e6
    assert fstep < 0 and np.max(abs(np.diff(ff) * 1e6 - fstep)) < 1e-6
    # One-bin drift resolution across centers of first and last integrations.
    nd = int(np.ceil(fine_plan["trial_drift_Hz_s"] * (n - 1) * dt / abs(fstep)))
    lo, hi = np.flatnonzero(abs(ff - mid) <= fine_plan["half_width_kHz"] * 1e-3)[
        [0, -1]
    ]
    hi += 1
    assert lo > nd + 32 and hi < len(ff) - nd - 32
    assert (
        np.min(np.abs(ff[lo - nd - 20 : hi + nd + 20] - dc))
        > fine_plan["guard_dc_Hz"] * 1e-6
    )
    cs = np.pad(z.cumsum(1), ((0, 0), (1, 0)))
    best = np.full(nt - n + 1, -np.inf)
    details = [None for _ in best]
    nflag = np.zeros(len(best), int)
    # A fixed drift has the same relative indices in every start window.
    av = np.empty((len(best), hi - lo), float)
    for endshift in range(-nd, nd + 1):
        shifts = np.rint(np.linspace(0, endshift, n)).astype(int)
        r = int(np.floor(0.5 + abs(endshift) / (2 * (n - 1))))
        w = 2 * r + 1
        av.fill(0.0)
        for i, k in enumerate(shifts):
            if r == 0:
                av += z[i : i + len(best), lo + k : hi + k]
            else:
                av += cs[i : i + len(best), lo + k + r + 1 : hi + k + r + 1]
                av -= cs[i : i + len(best), lo + k - r : hi + k - r]
        av /= np.sqrt(n * w)
        idx = np.argmax(av, 1)
        pk = av[np.arange(len(best)), idx]
        nflag += (av >= fine_plan["nominal_threshold"]).sum(1)
        for j in np.flatnonzero(pk > best):
            best[j] = pk[j]
            details[j] = dict(
                start_sample=int(j + first_id),
                first_center_MHz=ff[lo + idx[j]],
                drift_Hz_s=endshift * fstep / (dt * (n - 1)),
                width_bins=w,
                peak_score=pk[j],
                per_start_trials=(2 * nd + 1) * (hi - lo),
                max_abs_drift_Hz_s=abs(nd * fstep / (dt * (n - 1))),
            )
    return [dict(**k, flags=int(m)) for k, m in zip(details, nflag)]


def synthetic(ff, p, dt, mid, n, rate, start, level):
    # Move a sinusoid through an ideal Fourier grid. Power response of a rectangular Fourier transform.
    cp = p.copy()
    step = abs(ff[1] - ff[0]) * 1e6
    for j in range(n):
        ctr = mid * 1e6 + rate * dt * j
        idx = np.flatnonzero(abs(ff * 1e6 - ctr) < step * (40 + abs(rate) * dt / step))
        offset = (ff[idx] * 1e6 - ctr) / step
        integrated = (
            np.sinc(
                offset[:, None]
                - rate * dt * np.linspace(-0.5, 0.5, 1001)[None, :] / step
            )
            ** 2
        )
        delta = integrated.mean(1)
        assert 0.975 < delta.sum() <= 1.001
        cp[start + j, idx] += level * np.median(p[start + j]) * delta
    return cp


def dynamic(ff, P, dt, mid, tag):
    # Linear tracks over four integrations. Remove stationary structure by
    # normalization to the time mean in each bin. This reduces signal response.
    ok = abs(ff - dc) > 60e-6
    z = P / np.median(P[:, ok], axis=1)[:, None]
    z /= np.mean(z, axis=0)
    z -= 1
    z /= mad(z[:, ok])[:, None]
    z[:, ~ok] = 0.0
    cs = np.pad(z.cumsum(axis=1), ((0, 0), (1, 0)))
    counts = np.r_[0, ok.cumsum()]
    dx = 1.0e6 * abs(ff[1] - ff[0])
    df = (ff[0] - mid) * 1.0e6
    res = []
    for rates in [np.r_[-40:-4:1, 5:41:1], np.r_[-180:-41:2, 42:181:2]]:
        best = np.full(13, -np.inf)
        records = [None] * 13
        total = 0
        nflag = np.zeros(13, int)
        total2 = np.zeros(13)
        frac = 1.0
        for rate in rates:
            # Midpoint step at most 100 Hz or about one sixth of an integration sweep.
            nc = int(np.ceil(10000.0 / min(100.0, abs(rate) * dt / 6)))
            ctr = np.linspace(-10000.0, 10000.0, 2 * nc + 1)
            index = np.rint(
                (df - ctr[None, :] - rate * dt * (np.arange(5) - 2)[:, None]) / dx + 0.5
            ).astype(int)
            assert np.min(index) >= 0 and np.max(index) <= len(ff)
            a, b = np.minimum(index[:-1], index[1:]), np.maximum(index[:-1], index[1:])
            n = np.sum(counts[b] - counts[a], 0)
            val = sum(
                cs[k : k + 13, b[k]] - cs[k : k + 13, a[k]] for k in range(4)
            ) / np.sqrt(n)
            frac = min(frac, np.min(n / np.sum(b - a, axis=0)))
            im = np.argmax(val, 1)
            s = val[np.arange(13), im]
            for q in np.where(s > best)[0]:
                best[q] = s[q]
                records[q] = (rate, ctr[im[q]])
            total += len(ctr)
            nflag += (val >= 10).sum(1)
            total2 += np.sum(val**2, 1)
        for q, (r, offset) in enumerate(records):
            res.append(
                dict(
                    **tag,
                    samples=4,
                    start=q,
                    range_Hz_s=f"{min(abs(rates))}_to_{max(abs(rates))}",
                    drift_Hz_s=r,
                    mid_Hz_offset=offset,
                    score=best[q],
                    trials=total,
                    flags=int(nflag[q]),
                    rms=np.sqrt(total2[q] / total),
                    min_unmasked=frac,
                )
            )
    return res


def inject(p, ff, dt, mid, rate):
    q = p.copy()
    for k in range(4):
        mask = abs((ff - mid) * 1e6 - 2100 - rate * (k - 1.5) * dt) < abs(rate) * dt / 2
        q[3 + k, mask] += 36 * np.median(p[3 + k]) / mask.sum()
    return q


def detrend(p, f, mid, half=24, degree=2, guard=6):
    # Use an outer annulus. All target windows are held out of the fit.
    df = abs(f[1] - f[0])
    x = (f - mid) / df
    ok = abs(f - dc) > (medium_plan["guard_dc_bins"] + 0.1) * df
    sel = (abs(x) <= half) & ok
    outer = sel & (abs(x) > guard)
    M = np.vander(x / half, degree + 1)
    G = M @ np.linalg.pinv(M[outer, :])
    fit = (G @ p[:, outer].T).T
    u = p[:, sel] / fit[:, sel] - 1
    return f[sel], u, x[sel], G[sel]


def narrow(p, f, mid, tag):
    df = abs(f[1] - f[0])
    ff, z, x, G = detrend(p, f, mid)
    # A trial is a contiguous spectral interval with center in the requested window.
    # Estimate its time scatter from intervals of the same width on the sides.
    result = []
    stack = []
    for w in medium_plan["sum_channels"]:
        Z = np.lib.stride_tricks.sliding_window_view(z, w, axis=1).mean(-1)
        F = np.lib.stride_tricks.sliding_window_view(ff, w, axis=0).mean(-1)
        contig = abs(abs(ff[w - 1 :] - ff[: len(ff) + 1 - w]) - (w - 1) * df) < 1e-9
        ctr = abs(F - mid) <= medium_plan["half_width_kHz"] * 0.001
        outer = (abs(F - mid) > df * (6 + w / 2)) & contig
        sig = np.median(mad(Z[:, outer], axis=0))
        # Correct for the uncertainty of evaluating the quadratic at these frequencies.
        # Estimate unfiltered per-bin scatter from the sideband sample differences.
        single = np.median(mad(np.diff(z[:, abs(x) > 6], axis=0), axis=0)) / np.sqrt(2)
        weights = np.lib.stride_tricks.sliding_window_view(G, w, axis=0).mean(-1)
        full = single * np.sqrt(1 / w + np.sum(weights**2, axis=1))
        full = np.maximum(full, sig)
        ii = np.where(ctr & contig)[0]
        for n in medium_plan["integration_counts"]:
            c = np.pad(Z[:, ii].cumsum(0), ((1, 0), (0, 0)))
            val = (c[n:] - c[:-n]) / n
            sc = val * np.sqrt(n) / full[ii]
            i, j = np.unravel_index(sc.argmax(), sc.shape)
            result.append(
                dict(
                    **tag,
                    bins=w,
                    samples=n,
                    trials=sc.size,
                    peak_score=sc[i, j],
                    start_sample=i,
                    center_MHz=F[ii[j]],
                    excess_fraction=val[i, j],
                    noise_mean=full[ii[j]] / np.sqrt(n),
                    flags=int(sum((sc >= medium_plan["nominal_threshold"]).ravel())),
                )
            )
            if n == p.shape[0]:
                for j, k in enumerate(ii):
                    stack.append(
                        dict(
                            **tag,
                            bins=w,
                            center_MHz=F[k],
                            excess_fraction=val[0, j],
                            noise_mean=full[k] / np.sqrt(n),
                        )
                    )
    return result, stack


def windows(wide):
    if not wide:
        for scan, h, ff, p in power("fine"):
            yield scan, freq, "receiver", h, ff, p
        return
    blocks = read("green_bank_blocks", ORIGINAL)
    for row in read("green_bank", ORIGINAL):
        if row["product"] != "fine":
            continue
        scan = int(row["scan"])
        starts = [q for q in blocks if int(q["scan"]) == scan]
        h = {k: float(row[k]) for k in ("foff", "fch1", "tsamp")}
        with np.load(OUT / "green_bank" / f"fine{scan}.npz") as arrays:
            assert len(arrays.files) == 14
            for key in sorted(arrays.files):
                assert len(set(q[key] for q in starts)) == 1
                first = int(starts[0][key])
                nu, frame = key.split("_")
                ff = h["fch1"] + (first + np.arange(24576)) * h["foff"]
                yield scan, float(nu), frame, h, ff, arrays[key].astype(float)


def fine_tests(wide):
    slow, fast, injs, summary = [], [], [], []
    persistent = {}
    last = None
    for scan, nu, frame, h, ff, P in windows(wide):
        if last != scan:
            print("Testing fine spectra", scan, flush=True)
        last = scan
        tune = tunes[scan - 16]
        assert int(tune["scan"]) == scan
        dt = h["tsamp"]
        mid = nu * (float(tune["predicted_MHz"]) / nu0 if frame == "bary" else 1.0)
        tag = dict(
            scan=scan,
            on=int(scan % 2 == 0),
            assignment_MHz=nu,
            frame=frame,
            center_MHz=mid,
        )
        z, _ = local(ff, P)
        for n in (16, 4):
            hits = search(z, ff, dt, mid, n)
            slow.extend(dict(**tag, samples=n, **k) for k in hits)
        fast.extend(dynamic(ff, P, dt, mid, tag))
        ts = (np.arange(16) + 0.5) * dt - 279 / 34.0 * dt
        drift = float(tune["drift_Hzs"]) * nu / nu0 if frame == "bary" else 0.0
        delta = abs(h["foff"]) * np.arange(-3579, 3580)
        ix = np.rint(
            ((mid - ff[0]) + drift * ts[:, None] / 1e6 + delta[None, :]) / h["foff"]
        ).astype(int)
        assert np.min(abs(ff[ix] - dc)) > 60e-6
        persistent.setdefault((nu, frame, int(scan % 2 == 0)), []).append(
            np.take_along_axis(z, ix, axis=1).sum(0)
        )
        if scan == 16:
            inj = synthetic(ff, P, dt, mid + 0.002, 16, -0.12, 0, 1.5)
            a = search(local(ff, inj)[0], ff, dt, mid, 16)[0]
            injs.append(
                dict(
                    **tag,
                    rate=-0.12,
                    recovered=a["drift_Hz_s"],
                    offset_Hz=(a["first_center_MHz"] - mid) * 1e6,
                    score=a["peak_score"],
                )
            )
            assert (
                abs(a["drift_Hz_s"] + 0.12) < 0.04
                and 1960 < (a["first_center_MHz"] - mid) * 1e6 < 2040
                and a["peak_score"] >= 10
            )
            for r in [-89.53, 143.25, 12]:
                a = max(
                    dynamic(ff, inject(P, ff, dt, mid, r), dt, mid, tag),
                    key=lambda t: t["score"],
                )
                assert (
                    a["score"] > 10
                    and a["start"] == 3
                    and abs(a["drift_Hz_s"] - r) < max(2.0, abs(r) * 0.1)
                    and abs(a["mid_Hz_offset"] - 2100) < 250
                )
                injs.append(
                    dict(
                        **tag,
                        rate=r,
                        recovered=a["drift_Hz_s"],
                        offset_Hz=a["mid_Hz_offset"],
                        score=a["score"],
                    )
                )
    for (nu, frame, on), v in sorted(persistent.items()):
        assert len(v) == 6
        for b in [1, 3]:
            val = np.convolve(np.sum(v, 0), np.ones(b), "valid") / np.sqrt(96 * b)
            summary.append(
                dict(
                    assignment_MHz=nu,
                    frame=frame,
                    on=on,
                    width=b,
                    rms=val.std(),
                    trials=len(val),
                    peak_score=val.max(),
                    offset_Hz=delta[val.argmax() + b // 2] * 1e6,
                    flags=int((val >= 10).sum()),
                )
            )

    return [
        dict(test=name, **r)
        for name, rows in [
            ("slow", slow),
            ("fast", fast),
            ("stacks", summary),
            ("injections", injs),
        ]
        for r in rows
    ]


def check_fine(trials, wide):
    keys = (
        "test",
        "assignment_MHz",
        "frame",
        "on",
        "scan",
        "samples",
        "start_sample",
        "start",
        "range_Hz_s",
        "rate",
        "width",
    )

    def key(r):
        return tuple(str(r.get(k, "")) for k in keys)

    selected = [
        q
        for q in trials
        if wide or (q["frame"] == "receiver" and float(q["assignment_MHz"]) == freq)
    ]
    before = {key(q): q for q in selected}
    calculated = fine_tests(wide)
    assert len(before) == len(selected) == len(calculated)
    for row in calculated:
        old = before.pop(key(row))
        for k, z in row.items():
            if k not in keys:
                atol = 1e-9 if k.endswith("_MHz") else 1e-6
                if not np.isclose(z, float(old[k]), atol=atol, rtol=1e-10):
                    raise ValueError((key(row), k, z, old[k]))
    assert not before
    fields = trials[0].keys()
    write(
        "gbt_wide_recovery" if wide else "gbt_lower_recovery",
        [{k: q.get(k, "") for k in fields} for q in calculated],
    )
    print("Checked", len(calculated), "fine search records")


def summarize(trials):
    table = []
    for label, lower in [("six", False), ("lower", True)]:
        for name in ("slow", "fast", "stacks", "injections"):
            for on in [1] if name == "injections" else [0, 1]:
                sub = [
                    q
                    for q in trials
                    if (float(q["assignment_MHz"]) == freq) == lower
                    and q["test"] == name
                    and int(q["on"]) == on
                ]
                vals = [float(q["peak_score"] or q["score"]) for q in sub]
                table.append(
                    dict(
                        group=label,
                        search=name,
                        on=on,
                        records=len(vals),
                        minimum=min(vals),
                        maximum=max(vals),
                        flags=(
                            sum(int(q["flags"] or 0) for q in sub)
                            if name != "injections"
                            else ""
                        ),
                        recovered=(
                            sum(v >= 10 for v in vals) if name == "injections" else ""
                        ),
                    )
                )
    return write("gbt_screening", table)


def paired(averages, peak):
    """Compare the same channels in each on and subsequent comparison scan."""
    nu = peak["center_MHz"]
    width = peak["width"]
    assert peak["band"] == "receiver" and width == 4
    pairs = []
    summary = []
    for half, degree in product([13, 17, 20, 24, 30], [1, 2, 3, 4]):
        target, ref = [], []
        for i, f, p in averages:
            ff, z, x, G = detrend(p, f, nu0, half, degree)
            sel = np.argsort(abs(ff - nu))[:width]
            assert abs(ff[sel].mean() - nu) < 1.0e-9
            (target if i % 2 == 0 else ref).append(z[0, sel].mean())
        target = np.asarray(target)
        ref = np.asarray(ref)
        diff = target - ref
        signs = np.array(list(product([-1, 1], repeat=len(diff))))
        value = diff.mean()
        permuted = (signs @ diff) / 6
        for k in range(6):
            pairs.append(
                dict(
                    MHz=nu,
                    width=width,
                    radius_bins=half,
                    degree=degree,
                    scan=16 + 2 * k,
                    on=target[k],
                    off=ref[k],
                    delta=diff[k],
                )
            )
        summary.append(
            dict(
                MHz=nu,
                width=width,
                radius_bins=half,
                degree=degree,
                on=target.mean(),
                off=ref.mean(),
                delta=value,
                se=diff.std(ddof=1) / np.sqrt(6.0),
                positive_pairs=int(np.sum(diff > 0)),
                n_at_least=int(np.sum(permuted >= value - 1.0e-14)),
            )
        )
    write("gbt_pairs", pairs)
    write("gbt_pair_summary", summary)


def medium_tests():
    rows = []
    spectrum = []
    tests = []
    stack = []
    averages = []
    for i, h, f, p in power("medium"):
        averages.append((i, f, p.mean(0, keepdims=True)))
        tr = tunes[i - 16]
        for nu, band in product([nu0, freq], ["bary", "receiver"]):
            mid = nu * float(tr["predicted_MHz"]) / nu0 if band == "bary" else nu
            tag = dict(
                assignment_MHz=nu, scan=i, on=int(i % 2 == 0), band=band, MHz=mid
            )
            res, items = narrow(p, f, mid, tag)
            rows.extend(res)
            spectrum.extend(items)
            if i == 16:
                q = p.copy()
                q[47:114] *= 1 + 0.025 * np.exp(
                    -4 * np.log(2) * ((f - mid) / 0.0086) ** 2
                )
                trial, _ = narrow(q, f, mid, tag)
                best = max(trial, key=lambda r: r["peak_score"])
                assert best["peak_score"] >= 7 and abs(best["center_MHz"] - mid) < 0.005
                tests.append(best)
    bins = defaultdict(list)
    for r in spectrum:
        bins[
            (r["assignment_MHz"], r["band"], r["on"], r["bins"], r["center_MHz"])
        ].append(r)
    for (nu, band, on, width, center), v in sorted(bins.items()):
        if len(v) != 6:
            continue
        weights = np.array([r["noise_mean"] ** -2 for r in v])
        val = np.average([r["excess_fraction"] for r in v], weights=weights)
        stack.append(
            dict(
                assignment_MHz=nu,
                band=band,
                on=on,
                width=width,
                center_MHz=center,
                scans=len(v),
                excess_fraction=val,
                assumed_noise_mean=1 / np.sqrt(weights.sum()),
                score=np.sqrt(weights.sum()) * val,
            )
        )
    for title, records in [
        ("medium", rows),
        ("channels", spectrum),
        ("trials", tests),
        ("medium_stack", stack),
    ]:
        write("gbt_" + title, records)
    peak = max(
        (r for r in stack if r["assignment_MHz"] == nu0 and r["on"]),
        key=lambda r: r["score"],
    )
    paired(averages, peak)


def main(full=False, wide=False):
    trials = read("green_bank_trials", DATA)
    summarize(trials)
    medium_tests()
    if full or wide:
        check_fine(trials, wide)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--wide", action="store_true", help="Use all 14 windows from green_bank_source"
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run without -O to keep the checks enabled")
    main(True, args.wide)
