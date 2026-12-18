"""Reconstruct the printout from the Ohio Memory image and compare three PHL formats."""

import csv
import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter
from scipy.spatial.distance import cdist
from scipy.io import readsav
from .sources import CACHE, verify, source, files
from .tables import ORIGINAL, read, write


def cells():
    # Use black ink. Red ink recedes against the paper under the red channel.
    im = np.asarray(Image.open(CACHE / "ohio_scan.jpg").getchannel("R"))
    grid = np.zeros((82, 50, 64, 50), np.float32)
    # Fit local line spacing from the low-ink interline gaps.
    off = []
    for r in range(82):
        sl = np.zeros(143)
        for c in range(50):
            x = round(1319 + 59.90 * c - 0.50 * r)
            y = round(479 + 74.36 * r + 0.65 * c)
            sl += (im[y - 71 : y + 72, x - 22 : x + 22] < 112).sum(1)
        ds = np.arange(-29, 13)
        gap = np.convolve(sl, np.ones(9) / 9, mode="same")
        val = gap[71 + ds - 37] + gap[71 + ds + 37] + 0.03 * (ds + 10) ** 2
        off.append(ds[np.argmin(val)])
    for r, c in np.ndindex(grid.shape[:2]):
        x = round(1319 + 59.90 * c - 0.50 * r)
        y = round(479 + 74.36 * r + 0.65 * c) + off[r]
        grid[r, c] = np.clip((156.0 - im[y - 32 : y + 32, x - 25 : x + 25]) / 111, 0, 1)
    return grid


def norm(grid):
    g = grid.reshape((-1, 64, 50))
    # Center and resize each mark independently, rejecting very small marks.
    m = np.zeros((len(g), 32, 26), np.float32)
    for i, el in enumerate(g):
        if el.sum() < 118:
            continue
        xx, yy = el.sum(axis=0), el.sum(axis=1)
        x = np.flatnonzero(xx > 5)
        y = np.flatnonzero(yy > 3)
        if len(x) < 3 or len(y) < 4:
            continue
        sub = el[y[0] : y[-1] + 1, x[0] : x[-1] + 1]
        m[i] = np.array(
            Image.fromarray(sub).resize((26, 32), Image.Resampling.BILINEAR)
        )
    return gaussian_filter(m, (0, 1.0, 1.0))


def recognize(grid):
    m = norm(grid).reshape((4100, -1))
    codes = np.array(list("1234567"))
    ex = [(40, 2), (53, 33), (43, 6), (66, 3), (62, 1), (57, 1), (60, 15)]
    basis = m[[r * 50 + c for r, c in ex]]
    sim = 1 - cdist(m, basis, metric="cosine")
    sim = np.nan_to_num(sim)
    pred = codes[sim.argmax(axis=1)].reshape(82, 50)
    score = sim.max(axis=1).reshape(82, 50)
    pred[score == 0] = "."
    return pred, score


def reconstruct():
    pred, _ = recognize(cells())
    for a in read("marked_cells", ORIGINAL):
        pred[int(a["row0"]), int(a["channel1"]) - 1] = a["code"]
    times = np.zeros(82, int)
    lo = np.zeros(82, int)
    for i, t, v in np.loadtxt(ORIGINAL / "clock.tsv", skiprows=1, dtype=int):
        times[i:] = t + np.arange(len(times) - i) * 12
        lo[i:] = v
    assert np.all(np.diff(times[1:]) >= 11) and times[60] == 970 and times[-1] == 1221
    assert "".join(pred[57:63, 1]) == "6EQUJ5"
    assert (times[0], times[13], lo[13], lo[45], lo[60], lo[74]) == (
        250,
        409,
        167,
        179,
        185,
        190,
    )
    assert np.all(lo[57:63] == [184, 184, 184, 185, 185, 185])
    assert np.all(np.isin(np.diff(lo), [0, 1]))
    assert np.all(
        pred[57:63, :4]
        == np.array([list(s) for s in (".6.2", "1E24", ".Q.1", ".U31", "2J1.", ".51.")])
    )

    rows = read("event", ORIGINAL)
    for i, (t, l, row) in enumerate(zip(times, lo, pred)):
        measured = rows[i]
        assert measured["end_EST"] == f"22:{t//60:02d}:{t%60:02d}"
        assert measured["LO2_MHz"] == f"120.{l}"
        assert measured["channels_1_to_50"] == "".join(row)
    print("Image, clock and marked cells reproduce all 82 rows.")
    return rows


def main():
    for entry in files("event"):
        verify(source(entry), entry["sha256"])
    arr = reconstruct()
    q = list(csv.reader((CACHE / "oseti_19770815_220410.csv").open()))[1:]
    txt = (CACHE / "oseti_19770815_220410.txt").read_text().splitlines()
    sav = readsav(CACHE / "oseti_19770815_220410.sav").oseti[0]
    assert len(arr) == len(q) == len(txt) == 82
    rows = []
    for j, (a, r) in enumerate(zip(arr, q)):
        got = a["channels_1_to_50"].replace(".", " ")
        ref0 = "".join(r[:50])
        ss = b"".join(sav["SNR_PRINT"][j].tolist()).decode("ascii")
        assert len(got) == 50 and ref0 == got == ss == txt[j][:50], (
            j,
            got,
            ref0,
            ss,
            txt[j][:50],
        )
        assert a["end_EST"] == r[-1].replace(" ", ":")
        assert abs(float(r[-4]) - sav["FREQ_PRINT"][j]) < 1e-5
        rows.append(
            dict(
                row0=j,
                cells_equal=50,
                clock=a["end_EST"],
                printed_reading=a["LO2_MHz"],
                PHL_LO2=r[-4],
                delta_kHz=round(1000 * (float(a["LO2_MHz"]) - float(r[-4]))),
                PHL_SAV_channel2_MHz=sav["FREQ_CHAN"][j, 1],
                PHL_SAV_channel2_Jy=sav["FLUX"][j, 1],
            )
        )
    write("print_comparison", rows)
    dis = [r for r in rows if r["delta_kHz"]]
    print(
        "Grid matches after inspection",
        len(rows) * 50,
        "Clock matches",
        len(rows),
        "LO setting differences",
        dis,
    )
    print("Original PHL saved calibration in U row", rows[60])

    assert len(dis) == 1 and dis[0]["row0"] == 13 and dis[0]["delta_kHz"] == 5


if __name__ == "__main__":
    main()
