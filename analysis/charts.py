"""Vector plots with live labels. No fonts are distributed with the code."""

import os
from pathlib import Path
import tempfile
import numpy as np
import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt, font_manager as fm
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, Ellipse
from matplotlib.text import Text
from matplotlib.legend_handler import HandlerPatch
from matplotlib.colors import LinearSegmentedColormap
from .event import t as ti, x, lo, ind
from .tables import read, DATA, OUT
from .stars import catalogue, box, cen, dc, h, half
from .calibration import runs, template, LOW, PUBLISHED

out = OUT
destination = OUT / "figures"
mm = 1 / 25.4
W = 170
blue = "#0072B2"
orange = "#D55E00"
char = "#161616"
grey = "#6B7176"


def setup(tmp):
    location = os.environ.get("WOW_FONT_DIR")
    if location:
        from .fonts import truetype_faces

        files = truetype_faces(Path(location), tmp)
        for f in files.values():
            fm.fontManager.addfont(str(f))
    else:
        files = None
    plt.rcParams.update(
        {
            "font.size": 8,
            "font.family": "Myriad Pro" if files else "DejaVu Sans",
            "axes.labelsize": 8,
            "axes.titlesize": 8,
            "legend.fontsize": 8,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.linewidth": 0.55,
            "text.color": char,
            "axes.edgecolor": char,
            "axes.labelcolor": char,
            "xtick.color": char,
            "ytick.color": char,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "xtick.major.size": 2.7,
            "ytick.major.size": 2.7,
            "xtick.major.width": 0.55,
            "ytick.major.width": 0.55,
            "xtick.major.pad": 2.5,
            "ytick.major.pad": 2.5,
            "lines.solid_capstyle": "round",
            "pdf.compression": 8,
            "savefig.facecolor": "white",
            "path.simplify": False,
        }
    )
    return files


def circle_legend(legend, orig_handle, xdescent, ydescent, width, height, fontsize):
    return Ellipse(
        (width / 2 - xdescent, height / 2 - ydescent), height * 1.15, height * 1.15
    )


def get(name):
    return read(name, DATA if name == "gbt_track" else OUT)


def label(fig, x, y, val, **kw):
    return fig.text(x / W, y / fig.mm, val, ha=kw.pop("ha", "left"), va="center", **kw)


def panel(fig, left, bottom, width, height, letter, title, dx=0):
    ax = fig.add_axes([left / W, bottom / fig.mm, width / W, height / fig.mm])
    label(fig, left + dx, bottom + height + 4, letter, weight="bold")
    label(fig, left + dx + 4.25, bottom + height + 4, title, weight="bold")
    return ax


def new(ht):
    fig = plt.figure(figsize=(W * mm, ht * mm), dpi=170)
    fig.mm = ht
    return fig


def save(fig, name, files):
    if files is None:
        # DejaVu Sans has wider glyphs. Keep the type size at 8 pt.
        fig.set_size_inches(fig.get_size_inches() * 1.22)
    fig.canvas.draw()
    for obj in fig.findobj(Text):
        weight = obj.get_fontweight()
        bold = weight in ("bold", "semibold", 700)
        italic = obj.get_fontstyle() == "italic"
        face = (
            "MyriadPro-"
            + (
                ("BoldIt" if italic else "Bold")
                if bold
                else ("It" if italic else "Regular")
            )
            + ".otf"
        )
        path = files[face] if files else fm.findfont(obj.get_fontproperties())
        obj.set_fontproperties(fm.FontProperties(fname=path, size=8))
    fig.canvas.draw()
    active = []
    fig.canvas.draw()
    for obj in fig.findobj(Text):
        if (
            not obj.get_visible()
            or not obj.get_text().strip()
            or obj.axes is not None
            and not obj.axes.get_visible()
        ):
            continue
        box0 = obj.get_window_extent(fig.canvas.get_renderer())
        if not box0.width:
            continue
        assert abs(obj.get_fontsize() - 8) < 0.001 and str(
            obj.get_fontproperties().get_file()
        ).endswith(".ttf")
        assert (
            box0.x0 >= 0
            and box0.y0 >= 0
            and box0.x1 <= fig.bbox.width
            and box0.y1 <= fig.bbox.height
        ), (name, obj.get_text(), box0)
        for x0, y0, x1, y1, tx in active:
            if (
                min(x1, box0.x1) - max(x0, box0.x0) > 0.3
                and min(y1, box0.y1) - max(y0, box0.y0) > 0.3
            ):
                raise AssertionError((name, tx, obj.get_text(), (x0, y0, x1, y1), box0))
        active.append((*box0.extents, obj.get_text()))
    print(name, "checked labels", len(active))
    fig.savefig(
        destination / (name + ".pdf"),
        format="pdf",
        metadata={
            "CreationDate": None,
            "ModDate": None,
            "Creator": None,
            "Producer": None,
        },
    )
    fig.savefig(destination / (name + ".png"), dpi=600, metadata={"Software": None})
    plt.close(fig)


def timeplot(files):
    fig = new(123)
    header = (out / "pass_predictions.tsv").open().readline().strip().split("\t")
    data = np.loadtxt(out / "pass_predictions.tsv", delimiter="\t", skiprows=1)

    def curve(key):
        return data[:, header.index(key)]

    # Raw codes are intervals in units of the telescope noise. Observations are not joined.
    top = [
        (14, "A", "Detection", (-56, 51), [-48, -24, 0, 24], 1),
        (67, "B", "Other pass if earlier", (-227, -124), [-216, -192, -168, -144], -1),
        (120, "C", "Other pass if later", (115, 221), [120, 144, 168, 192, 216], 1),
    ]
    for left, letter, title, xlim, ticks, o in top:
        ax = panel(fig, left, 72, 46.3, 35.8, letter, title, -2)
        ax.set(xlim=xlim, ylim=(-1.6, 35.8), xticks=ticks, yticks=[0, 10, 20, 30])
        if letter == "A":
            ax.set_ylabel("Signal / noise")
        mask = (ti > xlim[0]) & (ti < xlim[1])
        ax.axhspan(0, 1, fc="#EBEFF0", zorder=0)
        for model, color, ls in [("traced", orange, "-"), ("60.0", blue, (0, (3, 2)))]:
            arr = curve(f"{model}_{o}")
            ax.plot(
                ti, arr, c=color, lw=1.45 if model == "traced" else 1.1, ls=ls, zorder=2
            )
        # Midpoints of displayed bins. A blank is coded as [0,1).
        vals = x[mask, 1]
        tx = ti[mask]
        ax.errorbar(
            tx,
            vals + 0.5,
            yerr=0.5,
            fmt="o",
            mfc=char,
            mec="white",
            mew=0.35,
            ms=3.1,
            ecolor=char,
            lw=0.7,
            zorder=5,
        )
        if letter == "A":
            for j, txt in zip(ind, "6EQUJ5"):
                ax.text(
                    ti[j] + (-4.3 if j < 60 else 4.0),
                    x[j, 1] + 2.9,
                    txt,
                    ha="center",
                    va="center",
                )
        else:
            peak = np.max(curve(f"traced_{o}")[mask])
            ax.text(
                tx[np.argmax(curve(f"traced_{o}")[mask])],
                peak + 2.2,
                f"{peak:.1f}",
                ha="center",
                color=char,
            )
    label(fig, 89, 62.8, "Time relative to sample U (s)", ha="center")
    key = [
        Line2D(
            [], [], marker="o", ms=3.1, mec=char, mfc=char, ls="none", label="Big Ear"
        ),
        Line2D([], [], lw=1.45, c=orange, label="Published flare at transit"),
        Line2D([], [], lw=1.1, c=blue, ls=(0, (3, 2)), label="Short Gaussian flare"),
    ]
    fig.legend(
        handles=key,
        frameon=False,
        ncols=3,
        loc="center",
        bbox_to_anchor=(0.52, 118 / 123),
        handlelength=2.5,
        borderaxespad=0,
        handletextpad=0.55,
        columnspacing=2.2,
    )
    for j, r in enumerate(get("drift")):
        o = int(r["order"])
        rate = float(r["example_Hz_s"])
        z = float(r["U_offset_kHz"])
        title = "Detected second, −90 Hz/s" if j == 0 else "Detected first, +143 Hz/s"
        ax = panel(fig, [14, 96][j], 12, 70.3, 38.6, "DE"[j], title, -2)
        if j == 0:
            ax.set(xlim=(-215, 44), xticks=[-200, -150, -100, -50, 0])
            ax.set_ylabel("Offset from channel 2 (kHz)")
        else:
            ax.set(xlim=(-49, 210), xticks=[0, 50, 100, 150, 200])
        ax.set(ylim=(-7, 28), yticks=[-5, 0, 5, 10, 15, 20, 25])
        ax.axhspan(-5, 5, color="#DDEDF5", ec="none", zorder=0)
        ax.axhspan(5, 15, color="#EFEFEF", ec="none", zorder=0)
        ax.axhline(15, color="#68757F", lw=0.65, ls=(0, (3, 2)))
        for k in range(len(ti)):
            ts = ti[k] + np.array([-5, 5])
            vals = z + rate * ts / 1000 - (lo[k] - lo[60])
            ax.plot(ts, vals, c=char, lw=1.15, solid_capstyle="butt")
        yy = z + rate * ti[ind] / 1000 - (lo[ind] - lo[60])
        ax.plot(ti[ind], yy, "o", ms=3.4, mfc=char, mec="white", mew=0.45)
        xxx = [-154, 133][j]
        ax.text(xxx, 0, "Channel 2", ha="center", va="center")
        ax.text([-26, 14][j], 10, "Channel 1", ha="center", va="center")
        ax.text([-46, 43][j], 22, "Outside the band", ha="center", va="center")
    label(fig, 89, 2.8, "Time relative to sample U (s)", ha="center")
    save(fig, "wow_two_passes", files)


def starplot(files):
    fig = new(79)
    p = catalogue(True)
    ra = p["ra"]
    dec = p["dec"]

    def proj(x):
        return (x - cen.mean()) * 60 * np.cos(np.deg2rad(dc))

    sel = box(ra, dec)
    good = abs(p["radial_velocity"] + 84) <= 6
    a = panel(fig, 14, 14, 77, 47, "A", "Two possible sky positions", -2)
    a.set(
        xlim=(36, -36),
        ylim=(-22, 22),
        xticks=[30, 15, 0, -15, -30],
        yticks=[-20, -10, 0, 10, 20],
    )
    a.set_xlabel("Eastward offset (arcmin)")
    a.set_ylabel("Northward offset (arcmin)")
    for j, rr in enumerate(cen):
        w = proj(cen.mean() + half)
        a.add_patch(
            Rectangle(
                (proj(rr) - w, -h * 60), w * 2, h * 120, fc="#E0EFF7", ec=blue, lw=0.8
            )
        )
    inside = (abs(proj(ra)) < 35.4) & (abs((dec - dc) * 60) < 21.4)
    a.scatter(
        proj(ra[good & ~sel & inside]),
        (dec[good & ~sel & inside] - dc) * 60,
        s=8,
        fc=grey,
        ec="none",
        alpha=0.63,
    )
    a.scatter(
        proj(ra[good & sel]),
        (dec[good & sel] - dc) * 60,
        s=12,
        fc=orange,
        ec=char,
        lw=0.4,
        zorder=4,
        marker="D",
    )
    pair = sel & good & ((dec - dc) * 60 > 8) & ((dec - dc) * 60 < 11)
    assert pair.sum() == 2
    xx, yy = proj(ra[pair]).mean(), ((dec[pair] - dc) * 60).mean()
    a.plot([xx - 1.1, 13.2, 9.4], [yy - 0.1, 5.35, 5.35], lw=0.55, c=char)
    a.text(8.65, 5.35, "2 stars", ha="left", va="center")
    # Half-power footprint of the nominal Green Bank target. Use the GBT source pointing.
    sc = get("gbt_track")[0]
    r = proj(292.082583333)
    d = (-26.67008333 - dc) * 60
    a.add_patch(
        Ellipse(
            (r, d),
            float(sc["beam_arcmin"]),
            float(sc["beam_arcmin"]),
            fc="none",
            ec=char,
            ls=(0, (2, 1.5)),
            lw=0.8,
        )
    )
    a.plot(r, d, "+", c=char, ms=4.25, mew=0.85)
    b = panel(fig, 106, 14, 60.5, 47, "B", "Matches in nearby fields", -2)
    ctr = np.bincount(
        [int(z["hits"]) for z in get("gaia_placements") if int(z["is_target"]) == 0]
    )
    for i, n in enumerate(ctr):
        b.bar(i, n, width=0.83, color=grey if i < 6 else orange, linewidth=0)
    b.set(
        xlim=(-0.75, len(ctr) - 0.25),
        ylim=(0, 65),
        xticks=np.arange(0, len(ctr), 2),
        yticks=[0, 20, 40, 60],
    )
    b.set_xlabel("Matches per pair of boxes")
    b.set_ylabel("Number of pairs")
    b.axvline(5.5, ls=(0, (2, 2)), lw=0.75, c=char)
    b.text(8.05, 55, "6 or more", ha="center", weight="bold")
    b.text(8.05, 48, "29 of 254 pairs", ha="center")
    key = [
        Line2D(
            [],
            [],
            marker="D",
            ms=3.8,
            mec=char,
            mew=0.45,
            mfc=orange,
            ls="none",
            label="Inside either box",
        ),
        Line2D(
            [],
            [],
            marker="o",
            ms=3.5,
            mec="none",
            mfc=grey,
            ls="none",
            label="Outside both boxes",
        ),
        Ellipse(
            (0, 0),
            1,
            1,
            ec=char,
            fc="none",
            lw=0.8,
            ls=(0, (2, 1.5)),
            label="Green Bank half power",
        ),
    ]
    fig.legend(
        handles=key,
        frameon=False,
        ncols=3,
        loc="center",
        bbox_to_anchor=(0.52, 73.5 / 79),
        handlelength=1.5,
        handler_map={Ellipse: HandlerPatch(patch_func=circle_legend)},
        borderaxespad=0,
        handletextpad=0.35,
        columnspacing=2,
    )
    save(fig, "wow_gaia_fields", files)


def orbitplot(files):
    from .geometry import axes, xy, spin, omega

    fig = new(86)
    tr = [c for c in get("orbit_sweeps") if c["horn"] == "P"]

    def vec(k):
        return np.array([float(r[k]) for r in tr])

    t = vec("seconds_from_U")
    assert np.max(abs(t - ti)) < 1.0e-6
    e = vec("ew_arcmin")
    n = vec("ns_arcmin")
    xx, yy = xy(axes[1][0], axes[0])
    a = panel(fig, 14, 14, 64, 54, "A", "Paths across the two beams", -2)
    a.set(
        xlim=(50, -14),
        ylim=(-27, 27),
        xticks=[50, 40, 30, 20, 10, 0, -10],
        yticks=[-20, -10, 0, 10, 20],
    )
    a.set_aspect("equal", adjustable="box")
    a.set_xlabel("Eastward offset (arcmin)")
    a.set_ylabel("Northward offset (arcmin)")
    for x0, y0 in [(0, 0), (xx, yy)]:
        a.add_patch(Ellipse((x0, y0), 8, 40, fc="#EEF1F3", ec=grey, lw=0.8, zorder=0))
    a.text(xx, 23, "First beam", va="center", ha="center")
    a.text(4.5, 23, "Second beam", va="center", ha="center")
    xu, yu = xy(spin(axes[0][0], -omega * np.arange(-213, 50, 0.1)), axes[0])
    a.plot(xu, yu, c=orange, lw=1.6)
    a.annotate(
        "",
        xy=(17, 0),
        xytext=(25, 0),
        arrowprops=dict(
            arrowstyle="-|>",
            color=orange,
            lw=1.6,
            shrinkA=0,
            shrinkB=0,
            mutation_scale=8,
        ),
    )
    a.plot(e, n, c=blue, ls=(0, (3.0, 1.6)), lw=1.15)
    a.scatter(e[ind], n[ind], c=blue, ec="white", lw=0.45, s=13, zorder=4)
    a.annotate(
        "",
        xy=(-5.6, 23.5),
        xytext=(-4.8, 20.3),
        arrowprops=dict(
            arrowstyle="-|>", color=blue, lw=1.3, shrinkA=0, shrinkB=0, mutation_scale=8
        ),
    )
    b = panel(fig, 94, 14, 72, 54, "B", "Predicted and printed readings", -2)
    b.set(
        xlim=(-235, 55),
        ylim=(-1.6, 36),
        xticks=[-200, -150, -100, -50, 0, 50],
        yticks=[0, 10, 20, 30],
    )
    b.set_xlabel("Time relative to sample U (s)")
    b.set_ylabel("Signal / noise")
    b.axhspan(0, 1, fc="#EBEFF0", zorder=0)
    sky = vec("steady_P_8_by_40")
    b.plot(t, sky, color=orange, lw=1.65)
    b.plot(t, vec("mag_if_in_band"), c=blue, lw=1.2, ls=(0, (3, 1.6)))
    m = (t > -230) & (t < 51)
    b.errorbar(
        t[m],
        x[m, 1] + 0.5,
        yerr=0.5,
        fmt="o",
        mfc=char,
        mec="white",
        mew=0.35,
        ms=3.1,
        ecolor=char,
        lw=0.65,
        zorder=5,
    )
    b.text(-175, 32.5, "First pass", ha="center", va="center")
    b.text(-6, 33.6, "Detection", ha="center", va="center")
    key = [
        Line2D(
            [], [], marker="o", ms=3.1, mec=char, mfc=char, ls="none", label="Big Ear"
        ),
        Line2D([], [], lw=1.6, c=orange, label="Steady source fixed on the sky"),
        Line2D(
            [],
            [],
            lw=1.15,
            c=blue,
            ls=(0, (3, 1.6)),
            label="Example orbit at 20,000 km",
        ),
    ]
    fig.legend(
        handles=key,
        frameon=False,
        ncols=3,
        loc="center",
        bbox_to_anchor=(0.523, 81 / 86),
        handlelength=2.5,
        borderaxespad=0,
        handletextpad=0.55,
        columnspacing=1.85,
    )
    save(fig, "wow_crossing", files)


def gasplot(files):
    fig = new(79)
    data = get("local_profiles")
    for j, (source, heading) in enumerate(
        [("Parkes", "Parkes, northern position"), ("GBT", "Green Bank, target star")]
    ):
        ax = panel(fig, [17, 95][j], 14, 70.7, 47, "AB"[j], heading, -1)
        ss = [r for r in data if r["source"] == source]
        scans = sorted(set(int(r["scan"]) for r in ss))

        def arr(k):
            return np.array(
                [[float(r[k]) for r in ss if int(r["scan"]) == i] for i in scans]
            )

        v = arr("v_kms")
        y = arr("relative_K")
        line = arr("line_estimate_K")
        u = v.mean(0)
        z = y.mean(0)
        m = line.mean(0)
        assert np.max(np.ptp(v, axis=0)) < 0.5
        ax.set(
            xlim=(-84.7, -63.7),
            ylim=(-0.117, 0.187),
            xticks=[-84, -80, -76, -72, -68, -64],
            yticks=[-0.1, -0.05, 0, 0.05, 0.1, 0.15],
        )
        if j == 0:
            ax.set_ylabel("Temperature above local baseline (K)")
        else:
            ax.set_yticklabels([])
        ax.axhline(0, lw=0.5, color=grey)
        ax.axvspan(-76.2, -72.2, fc="#DFEEF7", zorder=0)
        if j:
            assert len(scans) == 6
            loc = np.array([float(r["dc_velocity"]) for r in get("gbt_gas_gain")])
            lo = min(loc) - 0.3
            hi = max(loc) + 0.3
            ax.axvspan(lo, hi, fc="#E9E9E9", ec="none", zorder=1)
            ax.text((lo + hi) / 2, 0.158, "Masked bin", ha="center", va="center")
            ax.plot([np.mean(loc)] * 2, [0.143, 0.115], color=grey, lw=0.6)
        parts = np.split(np.arange(len(u)), np.flatnonzero(np.diff(u) > 1.05) + 1)
        assert len(parts) == 1 + j
        for part in parts:
            if j:
                for va, ya in zip(v, y):
                    ax.plot(va[part], ya[part], lw=0.55, color=grey, alpha=0.52)
            ax.plot(
                u[part],
                z[part],
                c=char,
                lw=0.92,
                marker="o",
                mfc=char,
                mec="white",
                mew=0.25,
                ms=2.6,
            )
            ax.plot(u[part], m[part], c=blue, lw=1.25, ls=(0, (3, 1.6)))
    key = [
        Line2D(
            [],
            [],
            c=char,
            lw=0.92,
            marker="o",
            ms=2.6,
            label="Parkes or Green Bank mean",
        ),
        Line2D([], [], lw=0.65, color=grey, label="Individual Green Bank scans"),
        Line2D(
            [], [], lw=1.25, c=blue, ls=(0, (3, 1.6)), label="Fitted line at −74.2 km/s"
        ),
    ]
    fig.legend(
        handles=key,
        frameon=False,
        ncols=3,
        loc="center",
        bbox_to_anchor=(0.524, 73 / 79),
        handlelength=2.4,
        borderaxespad=0,
        handletextpad=0.5,
        columnspacing=1.55,
    )
    label(
        fig,
        90,
        3.5,
        "Velocity relative to the local standard of rest (km/s)",
        ha="center",
    )
    save(fig, "wow_hydrogen", files)


def archive_key(fig, items, y, x=0.53):
    fig.legend(
        handles=items,
        frameon=False,
        ncols=len(items),
        loc="center",
        bbox_to_anchor=(x, y / fig.mm),
        handlelength=2.0,
        borderaxespad=0,
        handletextpad=0.55,
        columnspacing=1.55,
    )


def calibration(files):
    fig = new(78)
    run = next(q for q in runs() if q.field == "plane" and q.day == 15)
    low, pub = [
        template(run.predict("HI4PI", *cfg), 0.02)[12:408] for cfg in [LOW, PUBLISHED]
    ]
    codes = run.obs[12:408].clip(max=3)
    ra = np.array([float(r["P_ra"]) for r in run.records[12:408]])

    def grouped(x):
        return x.reshape(-1, 4, 50).mean(1).T

    edge = np.r_[
        ra[0] - 0.5 * np.diff(ra)[0],
        0.5 * (ra[1:] + ra[:-1]),
        ra[-1] + 0.5 * np.diff(ra)[-1],
    ][::4]
    cmap = LinearSegmentedColormap.from_list("density", ["#FFFFFF", "#12191D"], 64)
    for j, (img, letter, name, limit) in enumerate(
        [
            (codes, "A", "Big Ear, 15 August", 3),
            (low, "B", "Sky model at 1419.986 MHz", 25),
            (pub, "C", "Sky model at 1420.726 MHz", 25),
        ]
    ):
        left = 13.5 + 52.3 * j
        ax = panel(fig, left, 25, 47, 44, letter, name, -1.7)
        ax.pcolormesh(
            edge,
            np.arange(51) + 0.5,
            grouped(img),
            shading="flat",
            vmin=0,
            vmax=limit,
            cmap=cmap,
            rasterized=False,
            edgecolors="face",
            linewidth=0.09,
        )
        ax.set(
            xticks=[264, 268, 272, 276, 280],
            yticks=[1, 10, 20, 30, 40, 50],
            ylim=(0.5, 50.5),
            xlim=(edge.min(), edge.max()),
        )
        if j == 0:
            ax.set_ylabel("Receiver channel")
        else:
            ax.tick_params(axis="y", labelleft=False)
    label(
        fig,
        90,
        15.5,
        "Right ascension of the positive beam (degrees, J2000)",
        ha="center",
    )
    # Color scales in native data units. Vector bins, saturated only at the indicated limits.
    for xpos, desc, high in [
        (12, "Mean printed code", "3"),
        (86, "Modeled difference", "25 K or more"),
    ]:
        label(fig, xpos, 9.6, desc)
        label(fig, xpos + 30.5, 9.6, "0", ha="right")
        for i in range(36):
            fig.patches.append(
                Rectangle(
                    ((xpos + 32 + i * 0.75) / 170, 8.3 / 78),
                    0.756 / 170,
                    2.6 / 78,
                    transform=fig.transFigure,
                    fc=cmap(i / 35),
                    ec="none",
                )
            )
        label(fig, xpos + 60, 9.6, high)
    save(fig, "wow_calibration", files)


def candidates(files):
    fig = new(143)
    rows = get("return_strip_rows")
    bands = get("weak_overlap")
    for i, (d, letter) in enumerate(zip([13, 14, 15, 17], "ABCD")):
        a = panel(
            fig,
            14 + 82.5 * (i % 2),
            100 - 44 * (i // 2),
            69,
            31,
            letter,
            str(d) + " August" + ("   (different scale)" if d == 15 else ""),
            -2.0,
        )
        r = [g for g in rows if int(g["day"]) == d]
        t = np.array([float(g["offset"]) for g in r])
        x = np.array(
            [int(g["reviewed"][1], 36) if g["reviewed"][1] != "." else 0 for g in r]
        )
        a.set(
            xlim=(-245, 245),
            xticks=[-172, -90, 0, 90, 172],
            ylim=(-1.5, 33.5) if d == 15 else (-0.2, 4.8),
            yticks=[0, 10, 20, 30] if d == 15 else [0, 1, 2, 3, 4],
        )
        if not i % 2:
            a.set_ylabel("Channel 2 code")
        for dt in [-171.9, 0, 171.9]:
            a.axvline(dt, color=grey, lw=0.85, ls=(0, (3, 2)), zorder=1)
        if d == 13:
            for dt in [30.5, 202.4]:
                a.axvline(dt, color=blue, lw=1, ls="-", zorder=1)
        a.vlines(t, 0, x, colors=char, lw=0.75, zorder=2)
        a.scatter(
            t, x, facecolors=char, edgecolors="white", s=10, linewidths=0.35, zorder=3
        )
    archive_key(
        fig,
        [
            Line2D([], [], marker="o", ms=3.1, color=char, lw=0, label="Printout"),
            Line2D(
                [], [], c=grey, lw=0.85, ls=(0, (3, 2)), label="Expected crossing times"
            ),
            Line2D([], [], c=blue, lw=1.0, label="Fitted pair on 13 August"),
        ],
        140,
        0.53,
    )
    label(fig, 90, 46.6, "Time relative to the expected transit (s)", ha="center")
    for j, (letter, slope, model) in enumerate(
        [("E", 1, "1420.726 MHz"), ("F", -1, "1419.986 MHz")]
    ):
        ax = panel(
            fig,
            22 + j * 82,
            14.8,
            60.5,
            22.8,
            letter,
            "Allowed offsets at " + model,
            -3,
        )
        for y, group in enumerate(["day_15", "earlier_pair_2", "earlier_pair_1"]):
            a = next(
                r
                for r in bands
                if int(r["LO_slope"]) == slope
                and int(r["sign"]) == -slope
                and r["groups"] == group
            )
            lo, hi = float(a["min_offset_kHz"]), float(a["max_offset_kHz"])
            assert -28 < lo < hi < 22
            ax.barh(
                y,
                hi - lo,
                left=lo,
                height=0.43,
                color=char if y == 0 else blue,
                edgecolor="none",
            )
        ax.axvline(0, ls=(0, (2, 1.5)), c=grey, lw=0.55, zorder=0)
        ax.set(
            ylim=(-0.5, 2.5),
            xlim=(-28, 22),
            xticks=[-20, -10, 0, 10, 20],
            yticks=[0, 1, 2],
            yticklabels=["15 Aug", "13 Aug II", "13 Aug I"],
        )
        ax.tick_params(axis="y", length=0)
    label(
        fig,
        92,
        4,
        "Frequency offset from the center of channel 2 at U (kHz)",
        ha="center",
    )
    save(fig, "wow_archive", files)


def greenbank(files):
    fig = new(86)
    a = panel(fig, 14, 14.4, 68, 53.8, "A", "Frequency of the line", -2)
    b = panel(fig, 98, 14.4, 68, 53.8, "B", "Strength in each scan", -2)
    p = get("gbt_line_peaks")
    q = get("gbt_cross_prediction")
    sel = [r for r in q if r["training_on"] == "0" and r["degree"] == "2"]
    t = np.array([float(r["minutes"]) for r in p])
    y = np.array([float(r["offset_Hz"]) for r in sel])
    z = np.array([float(r["peak_score"]) for r in p])
    on = np.array([r["on"] == "1" for r in p])
    assert len(t) == 12 and len(sel) == 12
    co = np.polynomial.polynomial.polyfit(t[~on] / 60.0, y[~on], 2)
    at = lambda s: np.polynomial.polynomial.polyval(s / 60.0, co)
    assert max(abs(at(t) - [float(r["predicted_Hz"]) for r in sel])) < 1.0e-7
    fit = np.linspace(t[0], t[-1], 200)
    a.plot(fit, at(fit), c=grey, lw=0.95, ls=(0, (3, 1.6)), zorder=0)
    for active, color, marker in [(on, blue, "o"), (~on, orange, "s")]:
        for ax, yy in [(a, y), (b, z)]:
            ax.scatter(
                t[active],
                yy[active],
                s=23,
                marker=marker,
                c=color,
                lw=0.48,
                edgecolors="white",
                zorder=4,
            )
        b.vlines(t[active], 0, z[active], color=color, lw=0.87, zorder=2)
    a.set(
        ylabel="Offset from 1419.987 MHz (Hz)",
        ylim=(-31, 12),
        yticks=[-30, -20, -10, 0, 10],
    )
    b.axhline(10, color=grey, lw=0.65, ls=(0, (1.5, 2.0)))
    b.set(ylabel="Peak score", ylim=(0, 19.5), yticks=[0, 5, 10, 15])
    for ax in (a, b):
        ax.set(xlim=(-0.6, 68), xticks=[0, 15, 30, 45, 60])
    archive_key(
        fig,
        [
            Line2D([], [], marker="o", lw=0, ms=4.2, c=blue, label="Target"),
            Line2D(
                [], [], marker="s", ms=4.2, lw=0, c=orange, label="Comparison fields"
            ),
            Line2D(
                [],
                [],
                lw=0.95,
                ls=(0, (3, 1.6)),
                color=grey,
                label="Fit to comparison fields",
            ),
            Line2D(
                [],
                [],
                color=grey,
                lw=0.65,
                ls=(0, (1.5, 2.0)),
                label="Search threshold",
            ),
        ],
        81.5,
    )
    label(
        fig, 91, 4, "Minutes from the start of the Green Bank observations", ha="center"
    )
    save(fig, "wow_gbt_line", files)


dash = (0, (3, 1.8))


def line(c, ls, name):
    return Line2D([], [], color=c, lw=1.2, ls=ls, label=name)


def mark(c, m, name, ms=4.4):
    return Line2D(
        [],
        [],
        color=c,
        lw=0,
        marker=m,
        markersize=ms,
        mew=1.25 if m == "_" else 0,
        label=name,
    )


def key(fig, items, y, x=85, space=2.3):
    fig.legend(
        handles=items,
        frameon=False,
        ncols=len(items),
        loc="center",
        bbox_to_anchor=(x / 170, y / fig.mm),
        handlelength=1.8,
        borderaxespad=0,
        handletextpad=0.44,
        columnspacing=space,
    )


def check(ax, x, y):
    lo, hi = ax.get_xlim()
    lower, upper = ax.get_ylim()
    assert np.isfinite(x).all() and np.isfinite(y).all()
    assert min(x) >= lo and max(x) <= hi and min(y) >= lower and max(y) <= upper, (
        min(x),
        max(x),
        lo,
        hi,
        min(y),
        max(y),
        lower,
        upper,
    )


def arr(rows, key):
    return np.array([float(a[key]) for a in rows])


def zero(ax):
    ax.axhline(0.0, color="#9CA4A8", lw=0.6, zorder=0)


def calib(files):
    z = new(132)
    table = [r for r in read("frequency_ranks") if r["survey"] == "HI4PI"]
    curves = read("offset_average")
    key(
        z,
        [
            mark(blue, "o", "1419.986 MHz"),
            mark(orange, "s", "1420.726 MHz"),
            mark(char, "_", "Best of ten other settings", 6),
        ],
        127.5,
    )
    for i, (left, field) in enumerate([(16, "plane"), (99, "near")]):
        ax = panel(
            z,
            left,
            82,
            66,
            34,
            "AB"[i],
            ["Galactic center field", "Field around Wow!"][i],
            -2.0,
        )
        sel = [
            q
            for q in table
            if q["field"] == field and q["metric"] == "r" and q["mode"] == "slow"
        ]
        days = arr(sel, "day")
        ax.set(
            xlim=(10.3, 23.7),
            xticks=range(11, 24),
            xlabel="Day in August 1977",
            ylabel="Correlation",
        )
        ax.set(
            ylim=((-0.13, 0.64) if i == 0 else (-0.11, 0.27)),
            yticks=([-0.1, 0, 0.2, 0.4, 0.6] if i == 0 else [-0.1, 0, 0.1, 0.2]),
        )
        zero(ax)
        for name, shift, color, m in [
            ("low", -0.34, blue, "o"),
            ("published", 0.34, orange, "s"),
            ("other", 0, char, "_"),
        ]:
            x = days + shift
            y = arr(sel, name)
            check(ax, x, y)
            ax.plot(
                x,
                y,
                ls="none",
                marker=m,
                c=color,
                ms=4.75 if m == "_" else 3.7,
                mew=1.05 if m == "_" else 0,
            )
        ax = panel(
            z,
            left,
            14,
            66,
            36,
            "CD"[i],
            ["Galactic center, 12 dates", "Near Wow!, 11 dates"][i],
            -2.0,
        )
        ax.set(
            ylim=((-0.14, 0.49) if i == 0 else (-0.05, 0.167)),
            yticks=([-0.1, 0, 0.2, 0.4] if i == 0 else [0, 0.05, 0.1, 0.15]),
        )
        ax.set(
            xlim=((-290, 140) if i == 0 else (-375, 258)),
            xticks=([-250, -150, -50, 50] if not i else [-300, -150, 0, 150]),
            xlabel="Band center offset (kHz)",
            ylabel="Mean correlation",
        )
        zero(ax)
        for a, b, c, ls in [
            (-1, -1, "#979EA2", (0, (1.2, 1.4))),
            (1, 1, "#979EA2", "-"),
            (1, -1, orange, dash),
            (-1, 1, blue, "-"),
        ]:
            g = [
                q
                for q in curves
                if q["field"] == field and int(q["a"]) == a and int(q["b"]) == b
            ]
            x = arr(g, "at_pivot")
            y = arr(g, "r")
            check(ax, x, y)
            assert np.all(np.diff(x) > 0)
            ax.plot(x, y, c=c, lw=1.16 if a != b else 0.64, ls=ls)
            if a != b:
                f0 = [0, -180][i] if a < 0 else [-100, 80][i]
                (j,) = np.flatnonzero(x == f0)
                ax.plot(
                    x[j],
                    y[j],
                    c=c,
                    marker="o" if a < 0 else "s",
                    ms=4.55,
                    mec="white",
                    mew=0.55,
                )
    key(
        z,
        [
            line(blue, "-", "Lower frequency model"),
            line(orange, dash, "Published model"),
            line("#979EA2", "-", "Other directions"),
        ],
        63.0,
    )
    save(z, "wow_august_frequencies", files)


def motion(files):
    rows = read("motion_pairs")
    f0 = [
        q
        for q in rows
        if q["field"] == "plane"
        and q["measure"] == "cap3"
        and q["taper"] == "1"
        and q["lag"] == "0"
        and q["channels"] == "all"
    ]
    assert len(f0) == 11
    z = new(80)
    a = panel(z, 16, 15, 66, 48, "A", "18 and 21 August", -2)
    b = panel(z, 99, 15, 66, 48, "B", "Pairs at the same declination", -2)
    sel = [
        q
        for q in read("motion_curves")
        if q["first"] == "18"
        and q["second"] == "21"
        and q["field"] == "plane"
        and q["measure"] == "cap3"
    ]
    r = next(q for q in f0 if q["first"] == "18" and q["second"] == "21")
    a.set(
        xlim=(-3.1, 3.1),
        xticks=range(-3, 4),
        ylim=(0.14, 0.52),
        yticks=[0.2, 0.3, 0.4, 0.5],
        xlabel="Shift of the later pattern (channels)",
        ylabel="Correlation between dates",
    )
    x = arr(sel, "delta")
    y = arr(sel, "r")
    check(a, x, y)
    j = y.argmax()
    for name, c, ls in [("median_low", blue, "-"), ("median_pub", orange, dash)]:
        a.axvline(float(r[name]), color=c, lw=1.1, ls=ls, zorder=0)
    a.plot(x, y, lw=1.12, c=char)
    a.plot(x[j], y[j], "o", mfc=char, mec="white", mew=0.45, ms=4.3)
    a.text(-1.02, 0.485, format(x[j], ".2f").replace("-", "−"), ha="right")
    b.set(
        xlim=(-0.86, 0.22),
        xticks=[-0.8, -0.6, -0.4, -0.2, 0, 0.2],
        ylim=(-0.85, 0.21),
        yticks=[-0.8, -0.6, -0.4, -0.2, 0, 0.2],
        xlabel="Predicted shift (channels)",
        ylabel="Shift with highest correlation (channels)",
    )
    b.plot([-0.85, 0.21], [-0.85, 0.21], lw=0.72, c=grey, ls=(0, (2, 2)))
    for name, c, m in [("median_pub", orange, "s"), ("median_low", blue, "o")]:
        x = arr(f0, name)
        y = arr(f0, "peak_shift")
        check(b, x, y)
        b.scatter(
            x,
            y,
            s=22,
            edgecolors=c,
            facecolors="none" if c == orange else c,
            linewidths=0.83,
            alpha=0.8,
            marker=m,
        )
    key(
        z,
        [
            Line2D([], [], marker=m, lw=1.1, ms=4.2, ls=ls, color=c, mfc=mc, label=u)
            for m, c, ls, mc, u in [
                ("o", blue, "-", blue, "Lower frequency model"),
                ("s", orange, dash, "white", "Published model"),
            ]
        ],
        75,
    )
    save(z, "wow_print_motion", files)


def inputs(files):
    z = new(123)
    data = read("response_traces")
    stat = read("passband")
    key(
        z,
        [
            mark(char, "o", "Printed interval"),
            line(blue, "-", "Baseline over 50 samples"),
            line(orange, dash, "Baseline over 6 samples"),
        ],
        118,
    )
    for j, left in enumerate((15, 98)):
        ax = panel(
            z,
            left,
            73,
            66,
            33,
            "AB"[j],
            ["Blank followed by 6EQUJ5", "The next six readings"][j],
            -2,
        )
        ax.set(ylabel="Signal / noise", xlabel="Time from sample U (s)")
        if j == 0:
            ax.set(
                xlim=(-54, 32),
                ylim=(-1.6, 35),
                xticks=[-48, -36, -24, -12, 0, 12, 24],
                yticks=[0, 10, 20, 30],
            )
        else:
            ax.set(
                xlim=(30, 101),
                ylim=(-0.55, 8.28),
                xticks=[36, 48, 60, 72, 84, 96],
                yticks=[0, 2, 4, 6, 8],
            )
        for name, c, ls in [("partial50", blue, "-"), ("listing6", orange, dash)]:
            sel = [
                v
                for v in data
                if v["kind"] == "finite" and v["rule"] == name and v["order"] == "1"
            ]
            x = arr(sel, "seconds")
            y = abs(arr(sel, "output_signed"))
            m = arr(sel, "observed")
            ok = (x > ax.get_xlim()[0]) & (x < ax.get_xlim()[1])
            check(ax, x[ok], y[ok])
            ax.plot(x[ok], y[ok], c=c, ls=ls, lw=1.35)
        ax.errorbar(
            x[ok],
            m[ok] + 0.5,
            yerr=0.5,
            fmt="o",
            ms=3.4,
            mew=0.4,
            mfc=char,
            mec="white",
            ecolor=char,
            lw=0.8,
            zorder=4,
        )
    for i, left in enumerate([15, 98]):
        ax = panel(
            z,
            left,
            13,
            66,
            34,
            "CD"[i],
            ["Other pass earlier", "Other pass later"][i],
            -2,
        )
        sel = [
            q
            for q in stat
            if q["criterion"] == "accept" and int(q["order"]) == 2 * i - 1
        ]
        assert [s["kind"] for s in sel] == ["steady", "traced", "60.0", "finite"]
        ax.set(
            xlim=(-0.52, 3.55),
            ylim=(-0.6, 17.0),
            yticks=[0, 4, 8, 12, 16],
            xticks=[0, 1, 2, 3],
            xticklabels=["Steady", "Flare", "Gaussian", "130 s"],
            ylabel="Lowest peak / noise",
        )
        bound = 2 + i
        ax.axhspan(0, bound, color="#E7ECF0", lw=0)
        y = arr(sel, "minimum")
        check(ax, np.arange(4), y)
        for j, v in enumerate(y):
            ax.plot(j, v, "o", ms=4.25, mfc=char, mec="white", mew=0.4)
            ax.text(
                j,
                v + 0.81,
                format(v, ".1f") if v >= 1 else format(v, ".2f"),
                ha="center",
                va="bottom",
            )
    key(
        z,
        [
            mark(char, "o", "Weakest predicted peak"),
            Rectangle(
                (0, 0),
                1,
                1,
                fc="#E7ECF0",
                ec="none",
                label="Below the observed upper limit",
            ),
        ],
        58,
    )
    save(z, "wow_receiver_memory", files)


def satellites(files):
    z = new(76)
    cats = read("sky_objects")
    detail = [q for q in read("distances", DATA) if q["num"] == "05919"]
    assert len(cats) == 275 and len(detail) == 20
    key(
        z,
        [
            mark(grey, "o", "Orbital prediction"),
            mark(char, "D", "Closest to either beam"),
        ],
        71.5,
    )
    for j, left in enumerate((16, 99)):
        ax = panel(
            z,
            left,
            14,
            66,
            46,
            "AB"[j],
            ["Nearest record for each object", "All records for Kosmos 482"][j],
            -2.0,
        )
        x, y = (
            (arr(cats, "nearest_days"), arr(cats, "near_angle"))
            if not j
            else (arr(detail, "days"), arr(detail, "event_deg"))
        )
        ax.set(
            xlim=(-31, 31),
            xticks=range(-30, 31, 10),
            ylim=(-3, 183),
            yticks=[0, 45, 90, 135, 180],
            xlabel="Orbit date relative to Wow! (days)",
            ylabel="Least separation from a beam (°)",
        )
        check(ax, x, y)
        ax.axvline(0, color="#CBD1D4", lw=0.75, ls=(0, (2, 2)), zorder=0)
        k = y.argmin()
        use = np.arange(len(x)) != k
        ax.scatter(
            x[use],
            y[use],
            s=10 if not j else 17,
            c=grey,
            alpha=0.58 if not j else 0.92,
            linewidths=0,
        )
        ax.plot(x[k], y[k], "D", ms=4.6, mfc=char, mec="white", mew=0.5)
        ax.text(
            x[k] + 2.3,
            y[k] + (0.5 if not j else 5.5),
            f"{y[k]:.2f}°",
            ha="left",
            va="center",
        )
    save(z, "wow_orbit_distances", files)


def main():
    destination.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory() as tmp:
        files = setup(Path(tmp))
        for plot in [
            timeplot,
            calibration,
            calib,
            motion,
            inputs,
            candidates,
            orbitplot,
            satellites,
            gasplot,
            starplot,
            greenbank,
        ]:
            plot(files)


if __name__ == "__main__":
    main()
