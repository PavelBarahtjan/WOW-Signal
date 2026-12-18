"""Recompute the orbit screen from separately obtained historical element files.

Place the files listed in original_data/orbit_sources.tsv in one directory.
The two lines of each record are checked before propagation, even if a source
file has gained entries. The observation time is 1977-08-16 03:16:01 UTC.
"""

import argparse
import hashlib
import math
import datetime as dt
from pathlib import Path
from types import SimpleNamespace
from collections import defaultdict
import erfa
import numpy as np
from sgp4 import propagation as sg
from astropy.coordinates.builtin_frames.utils import get_polar_motion

from .tables import read, write, DATA
from .coordinates import original, u, c
from .geometry import axes, norm, obs
from .event import dt as exposure_time, ind

D = math.pi / 180
grav = sg.getgravconst("wgs72")


def implied(s):
    if not s.strip():
        return 0.0
    return (
        (-1 if s[0] == "-" else 1)
        * float("." + s[1:6].replace(" ", "0"))
        * 10 ** int(s[-2:])
    )


def origin(day):
    yy = int(day[:2])
    yr = 1900 + yy if yy >= 57 else 2000 + yy
    return (
        (dt.datetime(yr, 1, 1) - dt.datetime(1949, 12, 31)).days + float(day[2:]) - 1.0
    )


def checksum(s):
    if len(s) < 69 or not s[68].isdigit():
        return -1
    return int(
        sum(int(c) if c.isdigit() else int(c == "-") for c in s[:68]) % 10 == int(s[68])
    )


def reader(a, b, mode="i"):
    assert a[:2] == "1 " and b[:2] == "2 " and a[2:7] == b[2:7]
    epoch = origin(a[18:32])
    scale = 2.0 * np.pi / 1440.0
    ndot = float(a[33:43].replace(" ", "") or 0) * scale / 1440.0
    nddot = implied(a[44:52]) * scale / (1440.0**2)
    bstar = implied(a[53:61])
    inc = D * float(b[8:16])
    node = D * float(b[17:25])
    ecc = float("." + b[26:33].replace(" ", "0"))
    arg = D * float(b[34:42])
    ma = D * float(b[43:51])
    n = float(b[52:63]) * scale
    rec = SimpleNamespace(epoch=epoch)
    sg.sgp4init(
        grav, mode, a[2:7], epoch, bstar, ndot, nddot, ecc, arg, inc, ma, n, node, rec
    )
    return rec


target = origin("77228.00000000") + (3 * 3600 + 16 * 60 + 1) / 86400.0
assert abs(target - (original.utc.jd - 2433281.5)) < 1.0e-8


def convert(stamps):
    epoch = original + np.asanyarray(stamps) * u.s
    g = erfa.gmst82(epoch.ut1.jd1, epoch.ut1.jd2)
    xp, yp = get_polar_motion(epoch)
    rp = erfa.pom00(xp, yp, np.zeros_like(xp))
    return erfa.c2tcio(np.eye(3), g, rp)


def rotate(r, m):
    return np.einsum("...ij,...j->...i", m, r)


def angle(rel):
    return np.stack(
        [
            np.arctan2(norm(np.cross(rel, z)), np.sum(rel * z, axis=-1)) * 180 / np.pi
            for z, _, _ in axes
        ],
        axis=-1,
    )


def samples(rec, times, rot):
    mint = (target - rec.epoch) * 1440.0
    p = np.empty((len(times), 3))
    v = np.empty_like(p)
    for i, minute in enumerate(mint + times / 60.0):
        p[i], v[i] = sg.sgp4(rec, float(minute))
        if rec.error:
            raise ValueError(rec.error_message)
    before = rotate(p, rot) - obs
    # Approximate motion over a fraction of 1 s. Telescope position and
    # frame rotation stay at reception. Check the result at closest approach.
    delay = norm(before) / c
    motion = rotate(v, rot)
    for _ in range(2):
        rel = before - motion * delay[:, None]
        delay = norm(rel) / c
    return rel, before


def stamps(rr, idx, T, prefix):
    a = rr[idx]
    i, j = np.unravel_index(a.argmin(), a.shape)
    return {
        prefix + "_deg": a[i, j],
        prefix + "_beam": "PN"[j],
        prefix + "_sec": T[idx[i]],
    }


def pairs(file):
    lines = file.read_bytes().splitlines()
    for a, b in zip(lines, lines[1:]):
        if not a.startswith(b"1 ") or not b.startswith(b"2 "):
            continue
        digest = hashlib.sha256(a + b"\n" + b + b"\n").hexdigest()
        yield digest, (a.decode("latin-1"), b.decode("latin-1"))


def calculate(directory, object_number=None, whole_page=False):
    end = exposure_time + 9
    live = np.unique((end[ind, None] + np.arange(-10, 1)).ravel()).astype(float)
    times = np.arange(end[0] - 10, end[-1] + 1, dtype=float) if whole_page else live
    ix = np.flatnonzero(np.isin(times, live))
    rot = convert(times)
    groups = defaultdict(list)
    for q in read("distances", DATA):
        if object_number is None or q["num"] == object_number:
            groups[q["num"]].append(q)
    if not groups:
        raise ValueError("No matching element set")
    result = []
    for num, rows in sorted(groups.items()):
        path = directory / ("S" + num)
        if not path.exists():
            path = path.with_suffix(".txt")
        lookup = dict(pairs(path))
        for row in sorted(rows, key=lambda q: float(q["days"])):
            a, b = lookup[row["pair_sha256"]]
            assert a[2:7] == b[2:7] == num
            rec = reader(a, b)
            assert abs(rec.epoch - target - float(row["days"])) < 1e-8
            assert int(checksum(a) == checksum(b) == 1) == int(row["strict"])
            rel, _ = samples(rec, times, rot)
            z = angle(rel)
            values = stamps(z, ix, times, "event")
            assert abs(values["event_deg"] - float(row["event_deg"])) < 1e-6
            if whole_page:
                values["page_deg"] = z.min()
                assert abs(values["page_deg"] - float(row["page_deg"])) < 1e-6
            result.append(dict(num=num, days=row["days"], **values))
    write("orbit_check" + ("_" + object_number if object_number else ""), result)
    print(len(result), "element sets checked for", len(groups), "objects.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--object", dest="number", help="Five digit catalogue number")
    parser.add_argument("--whole-page", action="store_true")
    args = parser.parse_args()
    calculate(args.directory, args.number, args.whole_page)
