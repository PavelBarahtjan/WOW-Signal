"""Look for a second transit on the other August pages."""

import numpy as np
from scipy.optimize import linprog
from .tables import read
from .coordinates import original, p, c, u, point, corr
from .calibration import runs, CENTER, SIDEREAL
from .tables import write
from .event import gap as sep, fit as beam_fit, t, ind, y

width = beam_fit(t[ind], y)["fit"][2]
tzero = 80170


def epoch(d):
    return CENTER + (d - 15) * 86400 / SIDEREAL


def data():
    for run in runs():
        if run.field == "near" and run.day in (13, 14, 15, 17):
            pages = np.array([q["page"] for q in run.records])
            yield run.day, run.records, run.time, run.lo, run.obs, pages


def clock(t):
    w = int(t) % 86400
    return f"{w//3600:02}:{w//60%60:02}:{w%60:02}"


def marks():
    req = {
        13: [("013-282", i) for i in [6, 7, 19, 20, 21]],
        14: [("013-369", 58)],
        15: [("wow-034", i) for i in range(57, 63)],
        17: [("014-021", 53)],
    }
    # U is the reference epoch. Infer offsets relative to the center of its channel.
    q = point(p["ra_deg"][1])
    measurements = []
    for d, records, t, lo, x, pg in data():
        for page, row in req[d]:
            ix = next(
                i
                for i, r in enumerate(records)
                if r["page"] == page and int(r["row"]) == row
            )
            dt = float(t[ix] - epoch(d))
            origin = (
                "earlier_pair_1"
                if d == 13 and dt < 100
                else "earlier_pair_2" if d == 13 else f"day_{d}"
            )
            for sign, slope, f0 in [
                (-1, 1, 1420.7256),
                (1, 1, 1420.4556),
                (1, -1, 1419.9856),
            ]:
                ratio = (1 + corr(q, original + (t[ix] - tzero) * u.s) / c) / (
                    1 + corr(q, original) / c
                )
                # Frequencies in kHz in the original receiver frame.
                f = f0 * 1000.0 + slope * (lo[ix] - 120185)
                gam = 1.0 / ratio
                offset = f * gam - f0 * 1000.0
                measurements.append(
                    dict(
                        day=d,
                        page=page,
                        row0=row,
                        channel=2,
                        code=x[ix, 1],
                        group=origin,
                        sign=sign,
                        LO_slope=slope,
                        EST=clock(t[ix]),
                        end_offset_s=dt,
                        LO_kHz=lo[ix],
                        rest_shift_kHz=f0 * 1e3 * (ratio - 1),
                        equiv_mid_kHz=offset,
                        left=offset - 5 * gam,
                        right=offset + 5 * gam,
                    )
                )
    write("weak_marks", measurements)
    subsets = [
        ["day_15"],
        ["earlier_pair_1"],
        ["earlier_pair_2"],
        ["earlier_pair_1", "earlier_pair_2"],
        ["day_15", "earlier_pair_1"],
        ["day_15", "earlier_pair_2"],
        ["day_15", "day_14"],
        ["day_15", "day_17"],
        ["earlier_pair_1", "earlier_pair_2", "day_14"],
        ["earlier_pair_1", "earlier_pair_2", "day_14", "day_15", "day_17"],
    ]
    gaps = []
    for sign, slope in [(-1, 1), (1, 1), (1, -1)]:
        for ss in subsets:
            a = [
                z
                for z in measurements
                if z["sign"] == sign and z["LO_slope"] == slope and z["group"] in ss
            ]
            left = max(z["left"] for z in a)
            right = min(z["right"] for z in a)
            gaps.append(
                dict(
                    sign=sign,
                    LO_slope=slope,
                    groups=",".join(ss),
                    min_offset_kHz=left,
                    max_offset_kHz=right,
                    intersection_kHz=max(0, right - left),
                    gap_kHz=max(0, left - right),
                    gap_with_extra_half_kHz_per_edge=max(0, left - right - 1.0),
                )
            )

    write("weak_overlap", gaps)


def integrated(t0, target, fw):
    nodes, w = np.polynomial.legendre.leggauss(12)
    x = t0[None, :, None] - target[:, None, None] + 5 * nodes[None, None, :]
    return np.exp((-4 * np.log(2) / fw**2) * x * x) @ (w / 2)


def fit(t, v, targets, fw, half, off):
    select = abs(t - off) <= half
    assert select.sum() > 8
    z = v[select].astype(float)
    z -= z.mean()
    h = integrated(t[select], targets + off, fw)
    h -= h.mean(1)[:, None]
    s = (h * h).sum(1)
    m = h @ z
    a = np.maximum(m / s, 0)
    return m * a, a, m, s


def summarize():
    rows = []
    trace = []
    lost = []
    targets = np.arange(-50, 50.01, 0.25)
    nominal = np.flatnonzero(targets == 0).item()
    for d, r, t, lo, x, pg in data():
        t = t - epoch(d)
        for half in (80, 65):
            for fw in (width, 30, 35, 40, 45, 50):
                for mask in [-1] + (
                    [0, 1, 2, 3, 4] if d == 13 and fw == width and half == 80 else []
                ):
                    use = np.ones(len(r), bool)
                    if mask != -1:
                        use = (pg != "013-282") | np.array(
                            [int(a["row"]) != [6, 7, 19, 20, 21][mask] for a in r]
                        )
                    v = x[use, 1]
                    a, aa, ma, sa = fit(t[use], v, targets, fw, half, 0)
                    b, ab, mb, sb = fit(t[use], v, targets, fw, half, sep)
                    k = np.argmin(abs(targets - 28))
                    models = dict(
                        first=a,
                        second=b,
                        independent=a + b,
                        same_gain=np.maximum(ma + mb, 0) ** 2 / (sa + sb),
                    )
                    for label, q in models.items():
                        im = np.argmax(q)
                        delta = (
                            targets[im]
                            * p["sidereal_per_solar"]
                            * np.cos(np.deg2rad(p["dec_deg"]))
                            / 4
                        )
                        info = dict(
                            day=d,
                            model=label,
                            half_s=half,
                            FWHM=fw,
                            dropped=mask,
                            fit_sec=targets[im],
                            east_arcmin=delta,
                            first_at_best=aa[im],
                            second_at_best=ab[im],
                            cost_gain=q[im],
                            gain_at0=q[nominal],
                            gain_at28=q[k],
                            gain_if_5s_error=max(q[abs(targets) <= 5]),
                            gain_if_12s_error=max(q[abs(targets) <= 12]),
                        )
                        if mask == -1:
                            rows.append(info)
                        else:
                            lost.append(info)
                        if fw == width and half == 80 and mask == -1:

                            for j, h in enumerate(targets):
                                trace.append(
                                    dict(
                                        day=d,
                                        model=label,
                                        offset=h,
                                        first=aa[j],
                                        second=ab[j],
                                        score=q[j],
                                    )
                                )

    write("return_timing", rows)
    write("return_timing_sensitivity", lost)
    write("return_timing_traces", trace)


def bounds(dt, lo, hi):
    # f0_kHz + rate_Hz_s * dt_s / 1000 lies inside the intervals.
    A = np.column_stack([np.ones(len(dt)), dt * 0.001])

    def solve(v):
        return linprog(
            v,
            A_ub=np.r_[A, -A],
            b_ub=np.r_[hi, -lo],
            bounds=(None, None),
            method="highs",
        )

    s = solve([0, 1])
    if not s.success:
        assert s.status == 2
        return None
    t = solve([0, -1])
    assert t.success
    return s.fun, -t.fun, solve


def drift():
    # Reference direction at the earlier nominal transit (N) for a source also seen in P.
    # Check sensitivity to moving the assumed source to the fitted position.
    rows = read("return_strip_rows")
    results = []
    checks = []

    def label(r):
        d = int(r["day"])
        i = int(r["row0"])
        if d == 13 and i in [6, 7, 19, 20, 21] and r["page"] == "013-282":
            return 13
        if d == 14 and r["page"] == "013-369":
            if i == 58:
                return 14
            if i in (72, 73):
                return 140
        if d == 15 and r["page"] == "wow-034" and 57 <= i <= 62:
            return 15
        if d == 17 and r["page"] == "014-021" and i == 53:
            return 17
        return 0

    groups = np.array([label(r) for r in rows])
    assert all(
        np.sum(groups == i) == n
        for i, n in [(13, 5), (14, 1), (140, 2), (15, 6), (17, 1)]
    )
    t = np.array([int(r["seconds"]) for r in rows]) - tzero
    l = np.array([int(r["LO_kHz"]) for r in rows]) - 120185
    for position, sc in [
        ("nominal", point(p["ra_deg"][1])),
        ("shifted", point(p["ra_deg"][1] + 30.5 / 240, p["dec_deg"] + 1 / 3)),
    ]:
        ratio = (1 + corr(sc, original + t * u.s) / c) / (1 + corr(sc, original) / c)
        for f0, rate in [(1420.7256, 1), (1420.4556, 1), (1419.9856, -1)]:
            for margin in [0.0, 0.5, 1.0]:
                lo = (f0 * 1.0e3 + l * rate - 5 - margin) / ratio - f0 * 1.0e3
                hi = (f0 * 1.0e3 + l * rate + 5 + margin) / ratio - f0 * 1.0e3
                for g in [
                    [13, 15],
                    [13, 14, 15],
                    [13, 14, 140, 15],
                    [13, 14, 15, 17],
                    [13, 14, 140, 15, 17],
                ]:
                    use = np.isin(groups, g)
                    info = dict(
                        position=position,
                        f0_MHz=f0,
                        LO_slope=rate,
                        pad_kHz=margin,
                        groups=",".join(map(str, g)),
                        n=int(use.sum()),
                        steady_gap_kHz=max(0.0, lo[use].max() - hi[use].min()),
                    )
                    z = bounds(t[use], lo[use], hi[use])
                    a = dict(
                        **info,
                        feasible=int(z is not None),
                        minimum_drift="",
                        maximum_drift="",
                        max_change_172_Hz="",
                        least_distance_to_edge_kHz="",
                    )
                    if z is not None:
                        left, right, solve = z
                        a.update(
                            minimum_drift=left,
                            maximum_drift=right,
                            max_change_172_Hz=max(abs(left), abs(right)) * sep,
                        )
                        # Both possible adjacent transits. Test distance to the near edge
                        # of the 50 filters for every permitted solution, over the nearest
                        # 3 print times at either peak. Edge is 15 kHz from the center of ch2.
                        m = []
                        for order in (-1, 1):
                            near = np.argsort(
                                abs(t - (epoch(15) - tzero + order * sep))
                            )[:3]
                            for i in near:
                                A = np.array([1, t[i] * 0.001])
                                # local RF offset of tone from ch2 = ratio * (f0+drift) - center
                                delta = f0 * 1.0e3 * (ratio[i] - 1) - l[i] * rate
                                edge = -1 if f0 < 1420.5 else 1
                                min_gap = (
                                    15 - edge * delta + solve(-edge * ratio[i] * A).fun
                                )
                                checks.append(
                                    dict(
                                        **info,
                                        order=order,
                                        EST=rows[i]["EST"],
                                        minimum_edge_margin_kHz=min_gap,
                                    )
                                )
                                m.append(min_gap)
                        a["least_distance_to_edge_kHz"] = min(m)
                    results.append(a)
                    if position == "nominal" and margin == 0 and f0 != 1420.4556:
                        print(
                            f0,
                            g,
                            *[
                                "-" if s == "" else round(s, 5)
                                for s in [
                                    a["steady_gap_kHz"],
                                    a["minimum_drift"],
                                    a["maximum_drift"],
                                    a["least_distance_to_edge_kHz"],
                                ]
                            ],
                        )
    write("multi_date_drift", results)
    write("multi_date_inband", checks)


def main():
    marks()
    summarize()
    strip = []
    for day, records, times, lo, values, pages in data():
        for q, delta in zip(records, times - epoch(day)):
            if abs(delta) <= 240:
                strip.append(
                    dict(
                        day=day,
                        page=q["page"],
                        row0=q["row"],
                        seconds=q["time"],
                        LO_kHz=q["lo_khz"],
                        EST=clock(q["time"]),
                        offset=delta,
                        reviewed=q["codes"][:5],
                    )
                )
    write("return_strip_rows", strip)
    drift()
