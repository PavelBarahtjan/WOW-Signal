"""Star counts, the Green Bank footprint and the thermal line test."""

import numpy as np
from scipy.integrate import quad
from scipy.constants import c, m_p, k
from math import pi, log
from .coordinates import p, star, point, u
from .tables import read, write, ORIGINAL, DATA

cen = np.array(p["ra_deg"])
dc = p["dec_deg"]
half = p["ra_error_s"] / 240.0
h = p["dec_error_arcmin"] / 60.0


def catalogue(cone):
    rows = [
        q
        for q in read("gaia", ORIGINAL)
        if (q["sample"] == "dr4" if cone else q["sample"].startswith("control"))
    ]
    ids = [q["source_id"] for q in rows]
    assert len(ids) == len(set(ids))
    return dict(
        source_id=np.asarray(ids),
        **{
            name: np.asarray([float(q[name]) for q in rows])
            for name in ["ra", "dec", "radial_velocity", "radial_velocity_error"]
        },
    )


def box(ra, dec, delta_ra=0.0, delta_dec=0.0):
    return (
        np.minimum(abs(ra - cen[0] - delta_ra), abs(ra - cen[1] - delta_ra)) <= half
    ) & (abs(dec - dc - delta_dec) <= h)


def fields():
    q = catalogue(True)
    tbl = catalogue(False)
    ra, dec, rv = tbl["ra"], tbl["dec"], tbl["radial_velocity"]
    zones = np.zeros(len(ra), int)
    rec = []
    for m in range(-2, 3):
        for g in range(-1, 2):
            for j in range(-8, 9):
                dr = (344 * g + 10 * j) / 240.0
                dd = m * 2 / 3
                mask = box(ra, dec, dr, dd)
                zones += mask
                target = m == g == j == 0
                if target:
                    assert set(tbl["source_id"][mask]) == set(
                        q["source_id"][box(q["ra"], q["dec"])]
                    )
                rec.append(
                    dict(
                        is_target=int(target),
                        offset_RA_s=round(dr * 240),
                        offset_Dec_arcmin=round(dd * 60),
                        n=int(mask.sum()),
                        hits=int((mask & (abs(rv + 84) <= 6)).sum()),
                        positive=int((mask & (abs(rv - 72) <= 6)).sum()),
                    )
                )
    assert zones.max() == 1 and len(rec) == 255
    write("gaia_placements", rec)
    target = next(q for q in rec if q["is_target"])
    write(
        "star_counts",
        [
            dict(
                km_s=velocity,
                n=target["n"],
                matches=target[key],
                as_many=sum(r[key] >= target[key] for r in rec if not r["is_target"]),
                controls=len(rec) - 1,
            )
            for key, velocity in [("hits", -84), ("positive", 72)]
        ],
    )


def intersection(lon, lat, diameter, j):
    # At a fixed declination solve for the range of RA meeting each beam.
    rho = np.deg2rad(diameter / 120)
    al, de = np.deg2rad([lon, lat])
    left, right = np.deg2rad(cen[j] + np.array([-half, half]))
    low, high = np.deg2rad(dc + np.array([-h, h]))

    def strip(y):
        rhs = (np.sin(0.5 * rho) ** 2 - np.sin(0.5 * (y - de)) ** 2) / (
            np.cos(de) * np.cos(y)
        )
        dl = 2 * np.arcsin(np.sqrt(np.clip(rhs, 0.0, 1.0)))
        return max(0.0, min(right, al + dl) - max(left, al - dl)) * np.cos(y)

    total = (right - left) * (np.sin(high) - np.sin(low))
    pts = np.clip([de - rho, de, de + rho], low, high)
    val, err = quad(strip, low, high, points=pts, epsabs=1.0e-15, limit=200)
    assert err < total * 1e-7
    return val / total


def areas():
    widths = {r["scan"]: float(r["beam_arcmin"]) for r in read("gbt_track", DATA)}
    coordinates = [("Nominal", star.ra.deg, star.dec.deg)]
    for q in read("green_bank", ORIGINAL):
        if q["product"] == "medium" and int(q["scan"]) % 2 == 0:
            coordinates.append(
                (q["scan"], float(q["src_raj"]) * 15, float(q["src_dej"]))
            )
    areas = []
    for label, lon, lat in coordinates:
        F = widths["16" if label == "Nominal" else label]
        fracs = [intersection(lon, lat, F, j) for j in range(2)]
        areas.append(
            dict(
                pointing=label,
                ra_deg=lon,
                dec_deg=lat,
                diameter_arcmin=F,
                positive_fraction=fracs[0],
                negative_fraction=fracs[1],
                total_fraction=np.mean(fracs),
            )
        )
    write("area", areas)
    F = widths["16"]
    # Independently solve the nominal point on a dense grid of uniform solid angle.
    dec = np.arcsin(
        np.linspace(*np.sin(np.deg2rad(dc + np.array([-h, h]))), 4001)[1::2]
    )[:, None]

    def grid(a):
        ra = np.deg2rad(np.linspace(a - half, a + half, 801)[1::2])[None, :]
        return (
            np.cos(ra - star.ra.rad) * np.cos(dec) * np.cos(star.dec.rad)
            + np.sin(dec) * np.sin(star.dec.rad)
            >= np.cos(np.deg2rad(F / 120))
        ).mean()

    approx = np.mean([grid(a) for a in cen])
    assert abs(approx - areas[0]["total_fraction"]) < 1.0e-4
    print("Solid angle grid cross check", approx)
    # Divide each box into five adjoining subrectangles. Use upper/lower corners
    # on each RA edge to bound the controlling distance throughout the cell.
    tab = []
    for j, ra in enumerate(cen):
        for d in [-16, -8, 0, 8, 16]:
            coord = point(ra, dc + d / 60.0)
            edge = point(
                ra + np.array([-1, 1, 1, -1]) * half,
                dc + (d + np.array([-4, -4, 4, 4])) / 60.0,
            )
            radius = max(coord.separation(edge).to_value(u.arcmin))
            gain = np.exp(-4 * np.log(2) * (radius / F) ** 2)
            a, b = coord.to_string("hmsdms", precision=1, sep=":", pad=True).split()
            tab.append(
                dict(
                    box=["positive", "negative"][j],
                    RA_J2000=a,
                    Dec_J2000=b,
                    RA_deg=ra,
                    Dec_deg=coord.dec.deg,
                    cell_center_arcmin=d,
                    cell_height_arcmin=8,
                    worst_corner_arcmin=radius,
                    min_gain=gain,
                    beam_arcmin=F,
                )
            )
    write("pointings", tab)
    print(
        "Nominal 10 fields. Max corner distance and minimum response",
        max(t["worst_corner_arcmin"] for t in tab),
        min(t["min_gain"] for t in tab),
    )
    assert min(t["min_gain"] for t in tab) > 0.5


def Kjy(S, freq, maj_sec, min_sec):
    # Rayleigh-Jeans equivalent brightness averaged over a Gaussian beam.
    omega = pi / (4 * log(2)) * maj_sec * min_sec * (pi / 648000) ** 2
    return S * 1.0e-26 * (c / freq) ** 2 / (2 * k * omega)


def main():
    fields()
    field_checks()
    areas()
    width = c * 10000 / 1420405751.768
    write(
        "thermal",
        [
            dict(
                flux_Jy=flux,
                major_arcmin=major,
                minor_arcmin=minor,
                brightness_K=Kjy(flux, 1420.726e6, 60 * major, 60 * minor),
                line_km_s=width / 1000,
                thermal_K=m_p * width**2 / (k * 8 * log(2)),
            )
            for flux in (338, 54, 212, 256)
            for major, minor in [(1.1, 1.1), (8, 8), (8, 40)]
        ],
    )


def archive_check():
    """Request the original Gaia queries and verify each selected measurement."""
    from .tables import OUT
    import csv, io, hashlib
    from urllib.parse import urlencode
    from urllib.request import urlopen

    store = OUT / "gaia"
    store.mkdir(exist_ok=True, parents=True)
    rows = read("gaia", ORIGINAL)
    url = "https://gea.esac.esa.int/tap-server/tap/sync"
    for rec in read("gaia_queries", ORIGINAL):
        sample = rec["sample"]
        if sample not in (
            "dr3",
            "dr4",
            "control0",
            "control1",
            "control2",
            "control3",
            "control4",
        ):
            raise ValueError(sample)
        query = rec["query"]
        assert query.startswith("SELECT TOP 20000 ") and "gaia_source WHERE" in query
        args = urlencode(
            dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query)
        )
        path = store / (sample + ".csv")
        if path.is_file():
            raw = path.read_bytes()
        else:
            from urllib.error import HTTPError, URLError
            import time

            for attempt in range(3):
                try:
                    with urlopen(url + "?" + args, timeout=180) as reply:
                        raw = reply.read()
                        break
                except (HTTPError, URLError, TimeoutError) as exc:
                    if attempt == 2 or getattr(exc, "code", None) in (403, 429):
                        raise
                    # A 2.32 degree circle encloses every corner of this control
                    # strip. The same RA and Dec limits still select the rows.
                    if sample.startswith("control") and "CIRCLE" not in query:
                        mid = -26.95 + (int(sample[-1]) - 2) * 2 / 3
                        cone = f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',291.72,{mid:.10f},2.32)) AND "
                        query = query.replace("WHERE ", "WHERE " + cone)
                        args = urlencode(
                            dict(
                                REQUEST="doQuery",
                                LANG="ADQL",
                                FORMAT="csv",
                                QUERY=query,
                            )
                        )
                    time.sleep(2**attempt)
        table = list(csv.DictReader(io.StringIO(raw.decode("utf-8"))))
        exact = hashlib.sha256(raw).hexdigest() == rec["original_sha256"]
        normalized = b"\n".join(sorted(raw.splitlines())) + b"\n"
        sorted_match = (
            hashlib.sha256(normalized).hexdigest() == rec["sorted_lines_sha256"]
        )
        expected = {q["source_id"]: q for q in rows if q["sample"] == sample}
        assert len(table) == int(rec["n"]) == len(expected)
        for item in table:
            q = expected.pop(item["source_id"])
            for key, val in q.items():
                if key not in ("source_id", "sample"):
                    new = item.get(key, "")
                    assert val == new or val and new and float(val) == float(new), (
                        sample,
                        item["source_id"],
                        key,
                    )
        assert not expected
        path.write_bytes(raw)
        print(
            sample,
            len(table),
            "source measurements verified, exact response hash",
            exact,
            "sorted hash",
            sorted_match,
            flush=True,
        )


def field_checks():
    from scipy.special import ndtr

    rows = read("gaia", ORIGINAL)
    summary = []
    for sample in ("dr3", "dr4"):
        group = [q for q in rows if q["sample"] == sample]

        def array(k):
            return np.asarray([float(r[k] or "nan") for r in group])

        ra, dec, v, e = [
            array(k) for k in ("ra", "dec", "radial_velocity", "radial_velocity_error")
        ]
        dt = 1977.62 - array("ref_epoch")
        proper = box(
            ra + dt * array("pmra") / (3.6e6 * np.cos(np.deg2rad(dec))),
            dec + dt * array("pmdec") / 3.6e6,
        )
        window = abs(v + 84) <= 6
        weight = ndtr((-78 - v) / e) - ndtr((-90 - v) / e)
        for precision in (None, 3):
            keep = np.isfinite(v) if precision is None else e <= precision
            inside = box(ra, dec) & keep
            hit = window & inside
            summary.append(
                dict(
                    release=sample,
                    max_error=precision or "all",
                    cone=keep.sum(),
                    in_cone=(window & keep).sum(),
                    inside=inside.sum(),
                    matches=hit.sum(),
                    expected=inside.sum() * window[keep].mean(),
                    weight=weight[inside].sum(),
                    expected_weight=inside.sum() * weight[keep].mean(),
                    retained_in_1977=(hit & proper).sum(),
                )
            )
    write("gaia_comparison", summary)
    ctrl = catalogue(False)
    good = (ctrl["radial_velocity_error"] <= 3) & (
        abs(ctrl["radial_velocity"] + 84) <= 6
    )
    places = read("gaia_placements")
    for record in places:
        mask = box(
            ctrl["ra"],
            ctrl["dec"],
            float(record["offset_RA_s"]) / 240,
            float(record["offset_Dec_arcmin"]) / 60,
        )
        record["accurate_hits"] = int((mask & good).sum())
    write("gaia_placements", places)
    print(
        "Comparison fields with at least two precise matches",
        sum(q["accurate_hits"] >= 2 for q in places if q["is_target"] == "0"),
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--archive",
        action="store_true",
        help="Check the selected measurements against the ESA archive",
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run without -O to keep data checks enabled")
    if args.archive:
        archive_check()
    else:
        main()
