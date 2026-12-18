"""Can a steady carrier sweep just one Big Ear beam well inside lunar distance?
The orbit is a constructed example with a freely chosen orientation and phase.
Geometry in an inertial system aligned with ITRS at the central crossing.
"""

from collections import defaultdict
import numpy as np
from scipy.optimize import least_squares
from scipy.integrate import solve_ivp
from astropy.constants import GM_earth, R_earth
from astropy.coordinates import ITRS
from .coordinates import point, oh, original, p, c, u
from .tables import read, DATA, write
from .event import t, y, x, lo, ind, dz, w

mu = GM_earth.to_value(u.km**3 / u.s**2)
R = R_earth.to_value(u.km)
omega = 2 * np.pi * p["sidereal_per_solar"] / 86400
obs = np.array([q.to_value(u.km) for q in oh.geocentric])
Z = np.array([0.0, 0.0, 1.0])
arcmin = 180 * 60 / np.pi


def norm(a):
    return np.linalg.norm(a, axis=-1)


def unit(a):
    return a / norm(a)[..., None]


def frame(los):
    z = unit(los)
    e = unit(np.cross(Z, z))
    n = np.cross(z, e)
    return z, e, n


def spin(r, angle):
    cs = np.cos(angle)
    sn = np.sin(angle)
    return np.stack(
        [
            cs * r[..., 0] - sn * r[..., 1],
            sn * r[..., 0] + cs * r[..., 1],
            r[..., 2] + np.zeros_like(cs),
        ],
        -1,
    )


axes = [
    frame(point(ra).transform_to(ITRS(obstime=original)).cartesian.xyz.value)
    for ra in p["ra_deg"]
]


def xy(rel, ax):
    # Gnomonic coordinates mapped back to separate great circle angles on the axes.
    z, e, n = ax
    a = np.sum(rel * z, -1)
    return arcmin * np.arctan2(np.sum(rel * e, -1), a), arcmin * np.arctan2(
        np.sum(rel * n, -1), a
    )


def response(x, y, bx=8.0, by=40.0):
    return np.exp(-4 * np.log(2) * ((x / bx) ** 2 + (y / by) ** 2))


def state(j, D, heading):
    pos = obs + axes[j][0] * D
    a, b, d = frame(pos)
    ang = np.radians(heading)
    vel = np.sqrt(mu / norm(pos)) * (np.cos(ang) * b + np.sin(ang) * d)
    assert abs(vel @ pos) < 1e-8 and abs(norm(vel) ** 2 * norm(pos) / mu - 1) < 1e-12
    return pos, vel


def orbit(pos, vel, D, dt):
    # Satellite position is at emission. Observer position is at reception.
    # The light travel time D/c at the centered epoch is absorbed into the initial state.
    n = np.sqrt(mu / norm(pos) ** 3)
    obs1 = spin(obs, omega * dt)
    delta = dt
    for k in range(4):
        a = n * delta[..., None]
        cs = np.cos(a)
        sn = np.sin(a)
        xyz = pos * cs + vel / n * sn
        uvw = vel * cs - pos * n * sn
        dr = xyz - obs1
        d = norm(dr)
        delta = dt + (D - d) / c
    dlos = unit(dr)
    radial = (dlos * (uvw - np.cross(omega * Z, obs1))).sum(-1) / (
        1 + (dlos * uvw).sum(-1) / c
    )
    rel = spin(dr, -omega * dt)
    return rel, d, radial


def calc(j, D, pars, times, bx, by):
    angle, center, amp = pars
    pos, vel = state(j, D, angle)
    tt = times[:, None] + dz - center
    rel, d, rad = orbit(pos, vel, D, tt)
    px, py = xy(rel, axes[j])
    sx, sy = xy(rel, axes[1 - j])
    scale = amp * (D / d) ** 2
    first = scale * response(px, py, bx, by)
    second = scale * response(sx, sy, bx, by)
    return (first - second) @ w, second @ w, (px, py, sx, sy, d, rad)


def rates(j, rel, vel):
    # Instantaneous crossing time for a locally linear path in a 2D Gaussian.
    de = vel - np.cross(omega * Z, rel + obs)
    z, e, n = axes[j]
    east = (de @ e) / norm(rel) * arcmin * 60
    north = (de @ n) / norm(rel) * arcmin * 60
    return east, north, 1.0 / np.hypot(east / 480, north / 2400)


def example(j, D, seed, bx=8.0, by=40.0):
    def fun(v):
        return abs(calc(j, D, v, t[ind], bx, by)[0]) - y

    ang = np.arange(0.0, 91.0)
    if seed < 0:
        ang = -ang

    def objective(h):
        r, v = state(j, D, h)
        a, b, _ = rates(j, r - obs, v)
        return abs(1 / np.hypot(a / (bx * 60), b / (by * 60)) - 38)

    h0 = min(ang, key=objective)
    # Hold fixed the northbound branch used for the worked example.
    if D == 20000 and bx == 8 and by == 40 and seed > 0:
        h0 = 80.0
    res = least_squares(
        fun,
        [h0, -4.8, 31.5],
        bounds=([-90, -9, 22], [90, 0, 42]),
        xtol=1e-13,
        ftol=1e-13,
        gtol=1e-12,
    )
    pars = res.x
    heading, center, amp = pars
    r, v = state(j, D, heading)
    a, b, w0 = rates(j, r - obs, v)
    incl = np.degrees(np.arccos(unit(np.cross(r, v))[2]))
    q, second, other = calc(j, D, pars, t, bx, by)
    px, py, sx, sy, d, rv = other
    # An unresolved, steady line. Position it at channel center in the U sample.
    # Use Doppler shift from motion alone, and the per-row oscillator setting.
    f0 = p["f_ref_MHz"] + 120 + lo[60] / 1000 - p["f_2LOcenter_MHz"] + 0.235
    vr0 = orbit(r, v, D, np.array([-center]))[2][0]
    carrier = f0 / (1 - vr0 / c)
    detuning = carrier * (1 - rv / c) * 1e3 - f0 * 1e3 - (lo[:, None] - lo[60])
    # Full live intervals on a dense grid to check the line never leaves this channel.
    ts = t[ind, None] + np.linspace(-5, 5, 201) - center
    live = orbit(r, v, D, ts)[2]
    nu = carrier * (1 - live / c) * 1e3
    off = nu - f0 * 1e3 - (lo[ind, None] - lo[60])
    # Check the entire page in both beams, including between printed samples.
    grid = np.arange(-725.0, 261.0, 0.05)
    g_rel, gd, _ = orbit(r, v, D, grid - center)
    xx, yy = xy(g_rel, axes[1 - j])
    sg = amp * response(xx, yy, bx, by) * (D / gd) ** 2

    def at(v):
        return v @ w

    series = [
        dict(
            horn="PN"[j],
            row0=i,
            seconds_from_U=tx,
            time_from_crossing=tx - center,
            ew_arcmin=at(px)[i],
            ns_arcmin=at(py)[i],
            other_ew_arcmin=at(sx)[i],
            other_ns_arcmin=at(sy)[i],
            range_km=at(d)[i],
            rv_km_s=at(rv)[i],
            ch2_offset_kHz=at(detuning)[i],
            mag_if_in_band=abs(q[i]),
            other_if_in_band=second[i],
            mag_rectangular_filter=abs(q[i]) if np.all(abs(detuning[i]) < 5) else "",
        )
        for i, tx in enumerate(t)
    ]
    row = dict(
        horn="PN"[j],
        bx_arcmin=bx,
        by_arcmin=by,
        D_km=D,
        alt_km=norm(r) - R,
        heading_deg=heading,
        inclination_deg=incl,
        period_h=2 * np.pi * np.sqrt(norm(r) ** 3 / mu) / 3600,
        center_s=center,
        amplitude=amp,
        E_arcsec_s=a,
        N_arcsec_s=b,
        linear_FWHM_s=1 / np.hypot(a / (bx * 60), b / (by * 60)),
        SSE=res.fun @ res.fun,
        max_other_sample=np.max(second),
        max_other_dense=np.max(sg),
        max_outside=np.max(abs(np.delete(q, ind))),
        span_Hz=np.ptp(nu) * 1000,
        max_ch2_offset_kHz=np.max(abs(off)),
        hypothetical_carrier_MHz=carrier,
        range_rate_U_km_s=vr0,
        **dict(zip(["x", "y", "z", "vx", "vy", "vz"], [*r, *v])),
    )
    return row, series


def check(row):
    # Independent numerical integration, checking the analytic circular solution.
    sv = np.array([row[k] for k in ("x", "y", "z", "vx", "vy", "vz")])

    def deriv(t, a):
        return np.r_[a[3:], -a[:3] * mu / norm(a[:3]) ** 3]

    r, v = sv[:3], sv[3:]
    n = np.sqrt(mu / norm(r) ** 3)
    mx = 0
    for end in (-735, 270):
        a = solve_ivp(
            deriv,
            [0, end],
            sv,
            method="DOP853",
            rtol=1e-12,
            atol=1e-13,
            dense_output=True,
        )
        ts = np.linspace(0, end, 101)
        xyz = np.cos(ts * n)[:, None] * r + np.sin(ts * n)[:, None] * v / n
        mx = max(mx, np.max(norm(xyz - a.sol(ts)[:3].T)))
    assert mx < 0.000001
    return mx


def examples():
    cases = []
    tracks = []
    primary = []
    print(
        "Angular separation of beams, arcmin",
        np.degrees(np.arccos(axes[0][0] @ axes[1][0])) * 60,
    )
    for j in (0, 1):
        for D in (18000, 20000, 22000, 24000):
            for seed in (1, -1):
                row, track = example(j, D, seed)
                cases.append(row)
                if D == 20000 and seed == 1:
                    tracks.extend(track)
                    primary.append(row)

                    print("Independent propagation difference (km)", check(row))

                    assert (
                        row["max_ch2_offset_kHz"] < 1.3
                        and row["max_other_dense"] < 1
                        and row["SSE"] < 8
                    )
                    assert row["max_outside"] < 3 and row["alt_km"] > 12000
        for bx, by in [(7.5, 38), (8.5, 42), (8.5, 40), (8.0, 36)]:
            cases.append(example(j, 20000, 1, bx, by)[0])
    write("orbit_constructions", cases)
    write("orbit_sweeps", tracks)


def orbits():
    rows = read("distances", DATA)
    byid = defaultdict(list)
    for q in rows:
        byid[q["num"]].append(q)
    summary = []
    for k, z in sorted(byid.items()):
        close = min(z, key=lambda q: abs(float(q["days"])))
        best = min(z, key=lambda q: float(q["event_deg"]))
        summary.append(
            dict(
                num=k,
                name=close["name"],
                type=close["type"],
                count=len(z),
                nearest_days=close["days"],
                near_angle=close["event_deg"],
                closest_days=best["days"],
                closest_angle=best["event_deg"],
                strict_near=close["strict"],
                kinematic=close["free_phase"],
            )
        )
    write("sky_objects", summary)

    inventory = read("satellites", DATA)
    assert len({r["num"] for r in inventory}) == len(inventory)
    rejected = read("mismatches", DATA)
    for row in inventory:
        n = sum(q["num"] == row["num"] for q in rejected)
        assert len(byid[row["num"]]) == int(row["computed"])
        assert len(byid[row["num"]]) + n == int(row["within30"])
    coverage = []
    for span in (1, 3, 7, 14, 30):
        valid = [q for q in summary if abs(float(q["nearest_days"])) <= span]
        best = min(valid, key=lambda q: float(q["near_angle"]))
        coverage.append(
            dict(
                limit_days=span,
                requested=len(inventory),
                objects=len(valid),
                number=best["num"],
                name=best["name"],
                distance_deg=best["near_angle"],
            )
        )
    write("coverage", coverage)


def pattern(dx, dy, mode):
    x, y = dx / 8.0, dy / 40.0
    if mode == "gaussian":
        return np.exp(-4 * np.log(2) * (x * x + y * y))
    if mode == "product":
        return (np.sinc(0.885892941 * x) * np.sinc(0.885892941 * y)) ** 2
    if mode == "radial":
        return np.sinc(0.885892941 * np.hypot(x, y)) ** 2
    if mode == "taper":
        return (np.sinc(0.637833397 * x) * np.sinc(0.637833397 * y)) ** 4
    raise ValueError


def model(par, j, mode, D):
    heading, offset, amp = par
    r, v = state(j, D, heading)
    rel, d, _ = orbit(r, v, D, t[:, None] + dz - offset)
    a, b = [
        amp * (D / d) ** 2 * pattern(*xy(rel, axes[k]), mode) @ w for k in (j, 1 - j)
    ]
    return abs(a - b), b


def fixed_sky():
    # A distant source exactly on the positive beam axis at the center of the second pass.
    # Use identical 8 x 40 arcmin antenna patterns for the sky and orbit paths in Fig. 1.
    def predict(par):
        amp, center = par
        rel = spin(axes[0][0], -omega * (t[:, None] + dz - center))
        a, b = [amp * response(*xy(rel, axes[k])) @ w for k in (0, 1)]
        return abs(a - b)

    fit = least_squares(lambda q: predict(q)[ind] - y, [32.0, -4.2])
    q = predict(fit.x)
    sse = fit.fun @ fit.fun
    print(
        "Matched 8 by 40 sky, fit center, amplitude, SSE and earlier peak",
        fit.x[1],
        fit.x[0],
        sse,
        max(q[:52]),
    )
    assert 9 < sse < 12 and max(q[:52]) > 27
    return q


def comparison():
    ref = read("orbit_constructions")
    rows = []
    for j in [0, 1]:
        sample = next(
            z
            for z in ref
            if z["horn"] == "PN"[j]
            and float(z["D_km"]) == 20000
            and float(z["heading_deg"]) > 79
        )
        init = [float(sample[k]) for k in ("heading_deg", "center_s", "amplitude")]
        for mode in ["gaussian", "taper", "product", "radial"]:
            assert abs(pattern(4, 0, mode) - 0.5) < 0.0001
            for fit in [0, 1]:
                par = init
                if fit:
                    res = least_squares(
                        lambda s: model(s, j, mode, 20000)[0][ind] - y,
                        init,
                        bounds=([65.0, -9, 21.0], [90.0, 0, 42.0]),
                    )
                    par = res.x
                q, b = model(par, j, mode, 20000)
                diff = q[ind] - y
                rows.append(
                    dict(
                        horn="PN"[j],
                        mode=mode,
                        refit=fit,
                        heading=par[0],
                        crossing=par[1],
                        amplitude=par[2],
                        SSE=diff @ diff,
                        max_other=max(b),
                        max_outside=max(np.delete(q, ind)),
                        **{f"m{i}": s for i, s in enumerate(q[ind])},
                    )
                )
                if j == 0:
                    print(
                        mode,
                        fit,
                        "SSE, other and outside",
                        np.round([diff @ diff, max(b), max(np.delete(q, ind))], 4),
                    )
    write("orbit_patterns", rows)
    field = fixed_sky()
    seq = read("orbit_sweeps")
    for r in seq:
        r["steady_P_8_by_40"] = field[int(r["row0"])] if r["horn"] == "P" else ""
    write("orbit_sweeps", seq)


def main():
    examples()
    comparison()
    orbits()
