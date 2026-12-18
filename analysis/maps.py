"""Optional reconstruction of spectra from CDS HI4PI tiles and NASA LAMBDA LAB.

These functions implement just the equatorial portions of the HEALPix
projections that are used by the two fields.
"""

import argparse
from collections import defaultdict
from functools import lru_cache
import io
import re
import tarfile
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import map_coordinates

from .calibration import CHOICES, LOW, PUBLISHED, runs, template, unit, Run
from .coordinates import track, point
from .sources import CACHE, files, source, verify
from .tables import DATA, OUT, read, write


def velocity_grid(first, last):
    # CDS C_HI4PI_HI properties. Frames start at zero, the reference pixel at one.
    return (np.arange(first, last + 1) + 1 - 471.921630003202) * 1288.21496912415 / 1000


velocity = velocity_grid(370, 572)


def eq(ra, dec, order=1):
    ra, dec = np.broadcast_arrays(np.asarray(ra), np.asarray(dec))
    z = np.sin(np.deg2rad(dec))
    assert np.max(abs(z)) < 2 / 3 and np.min(ra) >= 0 and np.max(ra) < 360
    n = 512 << order
    yp = n * (0.5 + ra / 90 - 0.75 * z)
    xm = n * (0.5 + ra / 90 + 0.75 * z)
    ifp = np.floor(yp / n).astype(int)
    ifm = np.floor(xm / n).astype(int)
    face = np.where(ifp == ifm, ifp | 4, np.where(ifp < ifm, ifp, ifm + 8))
    x = xm % n
    y = n - (yp % n)
    a = (x / 512).astype(int)
    b = (y / 512).astype(int)
    tile = face * 4**order + sum(
        ((a >> j & 1) + 2 * (b >> j & 1)) * 4**j for j in range(order)
    )
    return tile, x % 512 - 0.5, y % 512 - 0.5


def tile_cube(tile, first, last, region):
    cube = []
    for j in range(first, last + 1):
        file = CACHE / f"Npix{tile}_{j}.fits"
        # These CDS files end after the last pixel, without FITS block padding.
        # Check both the header and the full data length before reading pixels.
        raw = file.read_bytes()
        assert len(raw) == 2880 + 4 * 512 * 512
        header = fits.Header.fromstring(raw[:2880])
        assert header["BITPIX"] == -32 and header["NAXIS"] == 2
        assert (header["NAXIS1"], header["NAXIS2"]) == (512, 512)
        assert header.get("BSCALE", 1) == 1 and header.get("BZERO", 0) == 0
        assert header["ORDER"] == 2 and header["NPIX"] == tile
        if j == first:
            w = WCS(header)
        else:
            assert w.wcs.compare(WCS(header).wcs)
        arr = np.frombuffer(raw, offset=2880, dtype=">f4").reshape(512, 512)
        cube.append(arr[region].astype("f4"))
    return np.stack(cube), w


@lru_cache(maxsize=1)
def wide_maps():
    # Compute on a regular grid near the beam tracks. The tiles only meet
    # along their edges and are interpolated independently there.
    maps = {}
    for tile in (112, 113, 114):
        cube, w = tile_cube(tile, 370, 572, np.s_[:, :])
        maps[tile] = (cube.transpose(1, 2, 0), w)
    return Strip(maps)


def sample_strip(maps, ra, dec):
    # Positions near a tile edge use the closest pixel in that tile.
    a, b = np.broadcast_arrays(ra, dec)
    tile, x, y = eq(a, b, 2)
    r = 511 - x
    col = y
    result = np.zeros((*a.shape, len(velocity)), dtype="f4")
    for t in np.unique(tile):
        assert t in maps, (
            int(t),
            a[tile == t].min(),
            a[tile == t].max(),
            b[tile == t].min(),
            b[tile == t].max(),
        )
        m, w = maps[t]
        mask = tile == t
        i, j = np.nonzero(mask)
        xx, yy = w.all_world2pix(a[mask], b[mask], 0)
        assert (
            np.max(abs(xx - col[mask])) < 1.0e-7 and np.max(abs(yy - r[mask])) < 1.0e-7
        )
        r0 = np.floor(yy).astype(int)
        c0 = np.floor(xx).astype(int)
        fy = yy - r0
        fx = xx - c0
        for dx, dy in [(0, 0), (1, 0), (0, 1), (1, 1)]:
            cur = m[(r0 + dy).clip(0, 511), (c0 + dx).clip(0, 511)]
            weight = (fx if dx else 1 - fx) * (fy if dy else 1 - fy)
            result[i, j] += cur * weight[:, None].astype("f4")
    return result


class Strip:
    def __init__(self, mp, ra_bounds=(257.05, 282.961), central=-26.95):
        self.central = central
        self.ra = np.arange(*ra_bounds, 0.02)
        self.dz = np.arange(-1.35, 1.451, 0.05)
        self.sky = np.empty((len(self.ra), len(self.dz), len(velocity)), dtype="f4")
        for a in range(0, len(self.ra), 125):
            val = sample_strip(
                mp, self.ra[a : a + 125, None], self.central + self.dz[None, :]
            )
            self.sky[a : a + 125] = val

    def at(self, ra, dec, beam=40):
        idx = (ra - self.ra[0]) / 0.02
        assert idx.min() >= 0 and idx.max() < len(self.ra) - 1, (ra.min(), ra.max())
        k = idx.astype(int)
        f = idx - k
        sd = np.sqrt(beam**2 - 16.2**2) / (2.35482005 * 60)
        weights = np.exp(
            -0.5 * ((dec[:, :, None] - self.central - self.dz[None, None, :]) / sd) ** 2
        )
        weights /= weights.sum(-1, keepdims=True)
        result = np.empty((2, len(ra[0]), len(velocity)))
        for h in [0, 1]:
            r = weights[h].astype("f4")
            lo = np.einsum("ij,ijk->ik", r, self.sky[k[h]])
            hi = np.einsum("ij,ijk->ik", r, self.sky[k[h] + 1])
            result[h] = lo * (1 - f[h, :, None]) + hi * f[h, :, None]
        return result


@lru_cache(maxsize=1)
def near_maps():
    cube, w = tile_cube(187, 372, 575, np.s_[115:345, 245:485])
    v = velocity_grid(372, 575)
    a = np.arange(-3.2, 3.21, 0.1)
    weights = np.exp(-0.5 * a * a)
    weights /= weights.sum()

    def sample(ra, dec):
        x, y = np.broadcast_arrays(
            ra[:, :, None],
            dec[:, :, None] + np.sqrt(40**2 - 16.2**2) * a / (60 * 2.35482),
        )
        col, row = w.all_world2pix(x, y, 0)
        assert np.all((col >= 245) & (col < 484) & (row >= 115) & (row < 344))
        coords = [row.ravel() - 115, col.ravel() - 245]
        profiles = np.array(
            [
                map_coordinates(plane, coords, order=1).reshape(row.shape)
                for plane in cube
            ],
            float,
        )
        return (profiles @ weights).transpose(1, 2, 0)

    return v, sample


def ring(l, b, n=512):
    # Two diagonal coordinates on the ring grid. Equatorial band only.
    z = np.sin(np.deg2rad(b))
    tt = np.mod(l, 360) / 90
    assert (np.abs(z) <= 2 / 3 + 1.0e-14).all()
    a = np.floor(n * (0.5 + tt - 0.75 * z)).astype(int)
    d = np.floor(n * (0.5 + tt + 0.75 * z)).astype(int)
    i = n + 1 + a - d
    j = ((a + d - n + 1 - (i % 2) + 1) // 2) % (4 * n)
    return 2 * n * (n - 1) + (i - 1) * 4 * n + j


@lru_cache(maxsize=1)
def lab_maps():
    lon = np.arange(-22.0, 25.1, 0.5)
    lat = np.arange(-26.0, 22.1, 0.5)
    pixels = ring(*np.meshgrid(lon, lat))
    tables = {}
    with tarfile.open(CACHE / "lab_healpix.tar.bz2", mode="r|bz2") as tf:
        for member in tf:
            hit = re.fullmatch(r"LAB_Healpix/LAB_cut([+-]\d+)\.fits", member.name)
            if not hit or not -220 <= int(hit[1]) < 220:
                continue
            assert member.size == 25174080
            with fits.open(io.BytesIO(tf.extractfile(member).read())) as hdul:
                obs = hdul[1]
                assert obs.header["ORDERING"] == "RING" and obs.header["NSIDE"] == 512
                tables[int(hit[1])] = (
                    obs.data["TEMPERATURE"].ravel()[pixels].astype("f4")
                )
    edges = np.array(sorted(tables))
    assert np.array_equal(edges, np.arange(-220, 220, 10))
    data = np.stack([tables[k] for k in edges], axis=-1)
    interp = RegularGridInterpolator((lat, lon), data, bounds_error=True)
    a = np.linspace(-3.5, 3.5, 15)
    weights = np.exp(-0.5 * a * a)
    weights /= weights.sum()

    def sample(ra, dec):
        x = ra[:, :, None] + np.zeros_like(a)
        y = dec[:, :, None] + a * np.sqrt(40**2 - 36**2) / 2.354820045 / 60
        gal = point(x, y).galactic
        coord = np.stack([gal.b.deg, gal.l.wrap_at("180d").deg], -1)
        return np.einsum("ijkm,k->ijm", interp(coord), weights)

    return edges + 5.0, sample


def reconstruct(lag=0, lab_only=False):
    for group in ["lab"] if lab_only else ["lab", "hi4pi"]:
        for entry in files(group):
            verify(source(entry), entry["sha256"])
    vb, lab = lab_maps()
    if not lab_only:
        plane = wide_maps()
        vn, near = near_maps()
    parts = defaultdict(list)
    per_day = defaultdict(list)
    for run in runs():
        ra, dec, vel = track(run.time + lag, int(run.records[0]["dec_step"]))
        if lag == 0:
            np.testing.assert_allclose(vel, run.cr, rtol=0, atol=1e-8)
        y = lab(ra, dec)
        parts["lab"].append(y)
        if lab_only:
            continue
        if run.field == "plane":
            v = velocity
            x = plane.at(ra, dec)
        else:
            v = vn
            x = near(ra, dec)
        parts[run.field].append(x)
        obs = Run(run.records, (v, x, vb, y))
        obs.cr = vel
        cols = obs.channels - 1
        ink = unit(obs.obs[12:, cols].clip(max=3))
        for survey in ["HI4PI", "LAB"]:
            for choice in CHOICES:
                model = template(obs.predict(survey, *choice), 0.02)
                r = np.sum(unit(model[12:, cols]) * ink)
                per_day[(survey, run.field, run.day, choice)].append((len(ink), r))
    directory = OUT / "maps"
    directory.mkdir(parents=True, exist_ok=True)
    for name, items in parts.items():
        values = np.concatenate(items, axis=1)
        v = vb if name == "lab" else velocity if name == "plane" else vn
        if lag == 0:
            with np.load(DATA / f"{name}.npz") as ref:
                np.testing.assert_allclose(v, ref["velocity"], atol=1e-10, rtol=0)
                np.testing.assert_allclose(values, ref["kelvin"], atol=2e-5, rtol=2e-6)
                print(
                    name,
                    values.shape,
                    "maximum difference in K",
                    np.max(abs(values - ref["kelvin"])),
                )
            np.savez_compressed(directory / f"{name}.npz", velocity=v, kelvin=values)
    if not lab_only:
        groups = defaultdict(dict)
        for (survey, field, day, choice), pairs in per_day.items():
            n, r = np.asarray(pairs).T
            groups[survey, field, day][choice] = np.average(r, weights=n)
        rows = []
        for (survey, field, day), scores in sorted(groups.items()):
            order = sorted(scores, key=scores.get, reverse=True)
            rows.append(
                dict(
                    lag_s=lag,
                    survey=survey,
                    field=field,
                    day=day,
                    rank_low=order.index(LOW) + 1,
                    low=scores[LOW],
                    published=scores[PUBLISHED],
                )
            )
        write(f"timing_{lag}", rows)
        expected = {
            (r["survey"], r["field"], int(r["day"])): r
            for r in read("pointing_tests", DATA)
            if int(r["lag_s"]) == lag
        }
        for q in rows:
            ref = expected.pop((q["survey"], q["field"], q["day"]))
            assert int(ref["rank_low"]) == q["rank_low"]
            for key in ("low", "published"):
                assert np.isclose(float(ref[key]), q[key], atol=1.0e-7, rtol=0)
        assert not expected
        print("Verified", len(rows), "survey and date combinations", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    times = parser.add_mutually_exclusive_group()
    times.add_argument("--lag", type=int, default=0, choices=(-24, 0, 24))
    times.add_argument(
        "--all-lags",
        action="store_true",
        help="Recompute the three time settings in sequence",
    )
    parser.add_argument("--lab-only", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run without -O to keep the data checks enabled")
    if args.lab_only and (args.lag or args.all_lags):
        parser.error("Run both surveys to compare timing.")
    for lag in [0, -24, 24] if args.all_lags else [args.lag]:
        print("Recomputing sky tracks with time offset", lag, "seconds", flush=True)
        reconstruct(lag, args.lab_only)
