"""The 2022 Green Bank observations and comparison with Parkes GASS."""

import hashlib
import numpy as np
from scipy.special import ndtr
from scipy.signal import savgol_filter
from astropy.time import Time
from .tables import read, write, ORIGINAL, DATA
from .coordinates import point, star, vlsr, u

dc = 1420.8984375
nu0 = 1420.726
freq = 1419.9856
tunes = read("gbt_track", DATA)


def power(mode):
    """Frequency in MHz and power for each time sample, in source order."""
    meta = [q for q in read("green_bank", ORIGINAL) if q["product"] == mode]
    assert len(meta) == 12
    with np.load(ORIGINAL / f"gbt_{mode}.npz") as data:
        x = data["power"]
    for r, arr in zip(meta, x):
        assert hashlib.sha256(arr.tobytes()).hexdigest() == r["selected_f32_sha256"]
        assert arr.shape == (int(r["samples"]), int(r["channels"]))
        h = {
            k: float(r[k])
            for k in ("tstart", "tsamp", "fch1", "foff", "src_raj", "src_dej")
        }
        f = h["fch1"] + (int(r["channel0"]) + np.arange(arr.shape[1])) * h["foff"]
        yield int(r["scan"]), h, f, arr.astype(float)


def mad(x, axis=-1):
    m = np.nanmedian(x, axis=axis, keepdims=True)
    return 1.4826022185 * np.nanmedian(abs(x - m), axis=axis)


def local(ff, P):
    # Remove the varying smooth hydrogen spectrum before testing slow tracks.
    # Groups of 256 fine bins. Smooth over 11 groups, using a local cubic.
    keep = abs(ff - dc) > 60e-6
    X = P.copy()
    X[:, ~keep] = np.nan
    avg = np.nanmean(X.reshape(16, 96, 256), axis=2)
    smooth = savgol_filter(avg, 11, 3, axis=1)
    z = np.arange(len(ff))
    base = np.array([np.interp(z, np.arange(96) * 256 + 127.5, t) for t in smooth])
    norm = P / base - 1
    norm[:, ~keep] = 0
    sig = mad(norm[:, keep])
    assert np.min(sig) > 0.075 and np.max(sig) < 0.12
    return norm / sig[:, None], keep


def peaks():
    # Trigger frequency selected in these data. The comparison tests the same
    # 200 Hz interval on target and in every comparison direction.
    screening = read("green_bank_trials", DATA)
    winner = max(
        (q for q in screening if q["test"] == "slow" and q["on"] == "1"),
        key=lambda q: float(q["peak_score"]),
    )
    assert winner["frame"] == "receiver" and float(winner["assignment_MHz"]) == freq
    ref = float(winner["first_center_MHz"])
    records = []
    scan0 = Time(tunes[0]["start_utc"], format="isot", scale="utc")
    for tr, (i, h, ff, P) in zip(tunes, power("fine")):
        assert int(tr["scan"]) == i
        dt = h["tsamp"]
        dx = 1.0e6 * abs(ff[1] - ff[0])
        z, ok = local(ff, P)
        f0 = Time(h["tstart"], format="mjd", scale="utc")
        elapsed = (f0 - scan0).sec + (np.arange(len(P)) + 0.5) * dt
        foff = (ff - ref) * 1e6

        def peak(lo, hi):
            sel = np.flatnonzero(abs(foff) <= 100)
            s = z[lo:hi].sum(0) / np.sqrt(hi - lo)
            j = sel[s[sel].argmax()]
            z3 = (s[j - 1] + s[j] + s[j + 1]) / np.sqrt(3)
            freq3 = np.average(ff[j - 1 : j + 2], weights=s[j - 1 : j + 2].clip(min=0))
            return j, s[j], z3, freq3

        j, m, z3, ctr = peak(0, len(P))
        rate = float(tr["drift_Hzs"]) * freq / nu0
        sky = freq * float(tr["predicted_MHz"]) / nu0
        q = point(15 * h["src_raj"], h["src_dej"])
        broad = abs(foff - foff[j]) < 7.2
        w = z[:, broad].sum(1) / np.sqrt(broad.sum())
        info = dict(
            scan=i,
            on=1 - i % 2,
            deg_from_target=q.separation(star).deg,
            start_utc=f0.isot,
            minutes=np.mean(elapsed) / 60,
            peak_MHz=ff[j],
            relative_Hz=foff[j],
            centroid3_MHz=ctr,
            peak_score=m,
            three_bins=z3,
            max5=w.max(),
            min5=w.min(),
            time_median=np.median(w),
            positive_samples=sum(w > 0),
            sky_MHz=sky,
            pred_drift_Hz_s=rate,
            delta_sky_kHz=(ff[j] - sky) * 1.0e3,
        )

        info["bin_Hz"] = dx
        records.append(info)
    write("gbt_line_peaks", records)
    return records


def predict(entries):
    on = np.array([int(r["on"]) == 1 for r in entries])
    t = np.array([float(r["minutes"]) for r in entries])
    a = np.array([float(r["peak_MHz"]) for r in entries])
    y = (a - 1419.987) * 1e6
    rec = []
    for train in [0, 1]:
        take = on == train
        for degree in [1, 2]:
            fitted = np.polynomial.polynomial.polyfit(t[take] / 60, y[take], degree)
            pred = np.polynomial.polynomial.polyval(t / 60, fitted)
            print(
                "Predict",
                train,
                degree,
                "error in Hz RMS %.3f max %.3f"
                % (
                    np.mean((y[~take] - pred[~take]) ** 2) ** 0.5,
                    abs(y[~take] - pred[~take]).max(),
                ),
            )
            for i in range(len(y)):
                rec.append(
                    dict(
                        scan=entries[i]["scan"],
                        on=int(on[i]),
                        training_on=train,
                        degree=degree,
                        training=int(take[i]),
                        minute=t[i],
                        offset_Hz=y[i],
                        predicted_Hz=pred[i],
                        residual_Hz=y[i] - pred[i],
                    )
                )
    write("gbt_cross_prediction", rec)


def parkes():
    table = read("parkes", ORIGINAL)
    profiles = read("parkes_positions", ORIGINAL)
    names = [r["position"] for r in profiles]
    v = np.array([float(q["km_s"]) for q in table])
    x = np.array([[float(q[name]) for q in table] for name in names])
    return names, v, x, profiles


def match(v, p, fwhm):
    # Unit-area Gaussian templates, with a local affine background projected out.
    # Widths are observable, including spectral resolution. A fit gives K km/s.
    step = np.median(np.diff(v))
    off = np.arange(-int(10 / step), int(10 / step) + 1)
    z = off * step
    bg = np.column_stack([np.ones(len(z)), z])
    t = np.exp(-4 * np.log(2) * (z / fwhm) ** 2)
    t /= np.sum(t) * step
    w = t - bg @ np.linalg.lstsq(bg, t, rcond=None)[0]
    w /= w @ t
    assert abs(w.sum()) < 1.0e-10 and abs(w @ z) < 1.0e-10 and abs(w @ t - 1) < 1.0e-10
    return np.array([np.correlate(spec, w, "same") for spec in p])


def controls():
    names, v, y, _ = parkes()
    use = ((v >= -338) & (v <= -110)) | ((v >= 160) & (v <= 338))
    widths = [1.2, 2.1, 4.1]
    z = np.array([match(v, y, w) for w in widths])
    sn = z / z[:, :, use].std(-1, ddof=1)[:, :, None]
    results = []
    windows = []
    for center in [-74.3, 81.9]:
        for hw in [2, 6]:
            k = np.flatnonzero(abs(v - center) <= hw)
            test = sn[:, :, k]
            w, j, m = np.unravel_index(np.argmax(test), test.shape)
            peak = test[w, j, m]
            scores = []
            for side in [v < 0, v > 0]:
                ix = np.flatnonzero(use & side)
                controls = sn[:, :, ix].max((0, 1))
                for a in range(0, len(controls) - len(k) + 1, len(k)):
                    score = max(controls[a : a + len(k)])
                    scores.append(score)
                    windows.append(
                        dict(
                            target_km_s=center,
                            half_range=hw,
                            first=v[ix[a]],
                            last=v[ix[a + len(k) - 1]],
                            peak=score,
                            as_high=int(score >= peak),
                        )
                    )
            results.append(
                dict(
                    target_km_s=center,
                    half_range=hw,
                    best_km_s=v[k[m]],
                    beam=names[j],
                    width=widths[w],
                    peak=peak,
                    as_high=sum(q >= peak for q in scores),
                    controls=len(scores),
                )
            )
    write("gas_windows", windows)
    write("gas_summary", results)


W = 2.1
center = -74.20


def shape(v, mid, fwhm):
    # Unit area line at the assumed width, averaged over the actual channel edges.
    s = fwhm / np.sqrt(8 * np.log(2))
    d = abs(np.median(np.diff(v)))
    return (ndtr((v - mid + 0.5 * d) / s) - ndtr((v - mid - 0.5 * d) / s)) / d


def estimate(v, y, keep, v0, width, degree, half):
    ix = (abs(v - v0) <= half) & keep
    bg = np.vander((v[ix] - v0) / half, degree + 1)
    line = shape(v, v0, width)
    model = np.column_stack([bg, line[ix]])
    w = np.linalg.pinv(model)[-1]
    assert abs(w @ line[ix] - 1) < 1.0e-9 and np.max(abs(w @ bg)) < 1.0e-9
    amp = y[..., ix] @ w
    return amp, np.linalg.norm(w), np.sum(line[ix]) * abs(np.median(np.diff(v)))


def scans():
    names, vg, values, info = parkes()
    k = names.index("neg_p16")
    tg = values[k]
    where = point(float(info[k]["ra_deg_echo"]), float(info[k]["dec_deg_echo"]))
    medium = {i: (h, f, x) for i, h, f, x in power("medium")}
    records = []
    cal = []
    for n in range(0, len(tunes), 2):
        on, off = tunes[n : n + 2]
        i = int(on["scan"])
        h, f, q = medium[i]
        ho, f2, q2 = medium[i + 1]
        assert np.array_equal(f, f2)
        v = vlsr(f, float(on["pointing_LSR_corr"]))
        step = f[0] - f[1]
        good = abs(f - dc) > step / 2
        assert (~good).sum() == 1
        T = q.mean(0)
        B = q2.mean(0)
        outer = (v >= -105) & (v <= -85) & good
        T = T / np.median(T[outer])
        B = B / np.median(B[outer])
        # T = continuum + gain * GASS. Estimate gain in the bright, disjoint line core.
        core = abs(v) <= 20
        g = np.interp(v[core], vg, tg)
        M = np.column_stack([g, np.ones(len(g)), v[core] / 20.0])
        out = np.linalg.lstsq(M, T[core], rcond=None)[0]
        scl = 1 / out[0]
        other = np.dot(g, g) / np.dot(g, T[core] - 1.0)
        assert 10.0 < scl < 40.0 and np.max(abs(1 - scl / other)) < 0.12
        sep = where.separation(point(15 * h["src_raj"], h["src_dej"])).to_value(
            u.arcmin
        )
        cal.append(
            dict(
                scan=i,
                GASS_offset_arcmin=sep,
                K_per_fractional_change=scl,
                check_K_per_fraction=other,
                corr=np.corrcoef(g, T[core])[0, 1],
                dc_velocity=v[~good][0],
                step_km_s=np.median(np.diff(v)),
            )
        )
        records.append((v, f, good, np.stack([T - 1, B - 1, T - B, T / B - 1]) * scl))
    write("gbt_gas_gain", cal)
    print(
        "K per unit and separations",
        [
            (round(t["K_per_fractional_change"], 2), round(t["GASS_offset_arcmin"], 2))
            for t in cal
        ],
    )
    return records, vg, tg


def render_data(groups, vg, tg):
    # Fit all three nuisance terms and the line jointly. Remove only the nuisance terms.
    rows = []
    for i, (v, keep, y) in enumerate(
        [(vg, np.ones_like(vg, bool), tg)] + [(v, ok, r[0]) for v, f, ok, r in groups]
    ):
        ix = (abs(v - center) <= 10) & keep
        line = shape(v, center, W)
        bg = np.vander((v[ix] - center) / 10, 3)
        model = np.column_stack([bg, line[ix]])
        coeff = np.linalg.lstsq(model, y[ix], rcond=None)[0]
        assert abs(coeff[3] - estimate(v, y, keep, center, W, 2, 10)[0]) < 1.0e-10
        res = y[ix] - bg @ coeff[:3]
        for x, r, l in zip(v[ix], res, line[ix]):
            rows.append(
                dict(
                    source="Parkes" if i == 0 else "GBT",
                    scan=0 if i == 0 else 14 + 2 * i,
                    v_kms=x,
                    relative_K=r,
                    line_estimate_K=l * coeff[3],
                    fitted_area_K_kms=coeff[3],
                )
            )
    write("local_profiles", rows)
    print(
        "Local profile range for display",
        min(r["relative_K"] for r in rows),
        max(r["relative_K"] for r in rows),
    )


def gas_line(groups, vg, tg):
    """Vary the baseline and test 179 other centers, moving the mask with the line."""
    C = 1.823e18
    modes = ["on", "off_in_on_units", "difference", "ratio"]
    ref = np.ones_like(vg, bool)
    output = []
    checks = []
    for width in (1.2, W, 4.1):
        # Fit identical profile family to Parkes and Green Bank. Compare central velocity to
        # matched control centers, preserving the missing-channel offset at the control location.
        for half, degree in ((10, 1), (10, 2), (15, 2), (20, 3)):
            gval = estimate(vg, tg, ref, center, width, degree, half)[0]
            actual = np.array(
                [
                    estimate(v, w, ok, center, width, degree, half)[0]
                    for v, f, ok, w in groups
                ]
            )
            plus = np.array(
                [
                    estimate(
                        v,
                        w[0] + gval * shape(v, center, width),
                        ok,
                        center,
                        width,
                        degree,
                        half,
                    )[0]
                    for v, f, ok, w in groups
                ]
            )
            assert np.max(abs(plus - actual[:, 0] - gval)) < 1e-9
            # Preserve overlap across scans by stepping together at the channel spacing.
            v, f, ok, w = groups[0]
            dcbin = np.where(~ok)[0][0]
            offsets = np.where(((v >= -170) & (v <= -111)) | ((v >= 136) & (v <= 185)))[
                0
            ] - np.argmin(abs(v - center))
            cc = []
            for delta in offsets:
                # Keep receiver DC itself masked as well.
                i = dcbin + delta
                sel = ok.copy()
                sel[i] = False
                ans = np.stack(
                    [
                        estimate(
                            v,
                            w,
                            sel,
                            center + delta * np.median(np.diff(v)),
                            width,
                            degree,
                            half,
                        )[0]
                        for v, f, ok, w in groups
                    ]
                )
                cc.append(ans.mean(0))
            cc = np.array(cc)
            rms = cc.std(0, ddof=1)
            sem = actual.std(0, ddof=1) / np.sqrt(len(groups))
            m = actual.mean(0)
            for i, mode in enumerate(modes):
                output.append(
                    dict(
                        mode=mode,
                        width=width,
                        half=half,
                        degree=degree,
                        GASS_K_kms=gval,
                        GBT_est_K_kms=m[i],
                        GBT_est_NHI_approx_cm2=m[i] * C,
                        sd_control_centers=rms[i],
                        sd_6_scans=sem[i],
                        score=m[i] / rms[i],
                        controls_as_high=int((cc[:, i] >= m[i]).sum()),
                        n_control_centers=len(cc),
                        positive_plus3_NHI=C * (max(m[i], 0) + 3 * max(sem[i], rms[i])),
                        injected_mean_on=plus.mean() if i == 0 else "",
                    )
                )
            if degree == 2 and half == 10:
                print(
                    "width, GASS, Green Bank on/off/diff/ratio, control rms",
                    width,
                    round(gval, 4),
                    m.round(4),
                    rms.round(4),
                )
                for col, row in enumerate(cc):
                    checks.append(
                        dict(
                            width=width,
                            channel_shift=offsets[col],
                            **dict(zip(modes, row)),
                        )
                    )
    write("gbt_gas_line", output)
    write("gbt_gas_controls", checks)


def main():
    predict(peaks())
    controls()
    groups = scans()
    render_data(*groups)
    gas_line(*groups)
