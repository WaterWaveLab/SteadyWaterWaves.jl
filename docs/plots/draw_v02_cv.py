# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Draw Tutorials 5 and 6 from the four CSV files made by measure_v02_cv.jl."""

import sys
import xml.etree.ElementTree as ET
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import contourpy
import numpy as np
import style as hs
from draw_tut_v1 import canvas, check_edges, col, data, keyline, legend, save_gif
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator
from PIL import Image
from style import plt

CAP = "capillary-wilton-branches"
SHEAR = "vorticity-catseye-overhang"
RIPPLES = "anim-capillary-wilton"
ORBIT = "anim-vorticity-catseye"
PI = np.pi
FRAMES = 36
hs.mpl.rcParams.update({
    "font.size": 8.5, "axes.labelsize": 8.5, "axes.titlesize": 9,
    "legend.fontsize": 7.5, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
})

DESCRIPTIONS = {
    CAP: ("Crapper troughs at three amplitudes reach self-contact after first folding. "
          "The two Wilton speeds split at each depth. The maximum surface error of "
          "the second-order approximation decreases cubically with the amplitude."),
    SHEAR: ("A deep shear wave folds without closing its neck. In a different wave "
            "at unit depth, streamlines enclose a centre beneath the crest. A saddle "
            "beneath the trough leaves a gap of 0.01060 above the bed."),
    RIPPLES: ("Three pairs of steady waves show a folding Crapper trough and the "
              "two deep-water Wilton branches. The elevation branch gains speed "
              "relative to the depression branch as the first harmonic grows."),
    ORBIT: ("Three deep-water waves develop an overhang. At the same frame numbers "
            "particles in a single finite-depth wave circle the centre, cross near "
            "the surface and pass through the gap between the saddle and the bed."),
}


def svg(fig, key):
    check_edges(fig, key)
    hs.save(fig, key, DESCRIPTIONS[key])
    # Restore physical print dimensions after the tight crop in the SVG writer.
    path = hs.DOCS / "figures" / (key + ".svg")
    source = path.read_text(encoding="utf-8")
    root = ET.fromstring(source)
    _, _, w, h = map(float, root.get("viewBox").split())
    size = f'width="{hs.WIDTH}in" height="{hs.WIDTH * h / w:.7f}in"'
    source = source.replace("<svg ", f"<svg {size} ", 1)
    hs.validate(ET.fromstring(source), key)
    path.write_text(source, encoding="utf-8")
    print(path.name, flush=True)


def movie(key, draw, pauses):
    images, delays = [], []
    for frame in range(1, FRAMES + 1):
        fig = plt.figure(figsize=(6.4, 3.2), dpi=160, facecolor=hs.PAPER)
        draw(fig, frame)
        name = f"{key} frame {frame}"
        hs.check_layout(fig, name)
        check_edges(fig, name, fixed=True)
        images.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())).convert("RGB"))
        delays.append(900 if frame in pauses else 140)
        plt.close(fig)
    save_gif(key, images, delays)


def pick(rows, **filters):
    subset = [r for r in rows if all(r[k] == str(v) for k, v in filters.items())]
    assert subset, filters
    return subset


def panel(fig, box, title, ylabel, xlabel=None):
    ax = fig.add_axes(box, facecolor="none")
    ax.set_title(title, loc="left", color=hs.NAVY)
    ax.set_ylabel(ylabel, labelpad=2)
    if xlabel:
        ax.set_xlabel(xlabel, labelpad=1)
    return ax


def period(ax, *, trough=False):
    ticks = (0, PI, 2*PI) if trough else (-PI, 0, PI)
    labels = ("0", "π", "2π") if trough else ("−π", "0", "π")
    ax.set_xticks(ticks, labels)
    ax.set_xlim(ticks[0] - 0.06, ticks[-1] + 0.06)


def baseline(ax):
    ax.axhline(0, color=hs.MIST, lw=0.55, zorder=0)


def water(ax, x, z, bottom):
    # The order of boundary nodes matters wherever the tangent turns backwards.
    ax.fill(np.r_[x, x[-1], x[0]], np.r_[z, bottom, bottom],
            color=hs.NAVY, alpha=0.09, ec="none")
    ax.plot(x, z, color=hs.NAVY, lw=1.35)


def capillary_static():
    rows = data("capillary_wilton")
    fig = canvas(4.84)
    trough = panel(fig, [0.084, 0.555, 0.377, 0.364], "(a) Crapper troughs",
                   "Elevation  kz", "Position  kx")
    period(trough)
    trough.set(ylim=(-4.12, 1), yticks=[-4, -3, -2, -1, 0, 1])
    baseline(trough)
    curves = pick(rows, kind="crapper")
    labels = (r"$a = 0.20$", r"$\sqrt{2}-1$", "Contact")
    for i, a in enumerate(dict.fromkeys(r["a"] for r in curves)):
        curve = pick(curves, a=a)
        trough.plot(col(curve, "x"), col(curve, "z"),
                    color=hs.SERIES[i], ls=hs.DASHES[i], lw=1.15)
    legend(fig, [keyline(i, s) for i, s in enumerate(labels)], x=0.27, y=0.474,
           columnspacing=0.9, handlelength=1.65)

    speed = panel(fig, [0.596, 0.555, 0.38, 0.364], "(b) Resonant Wilton waves",
                  r"Speed  $c_e$", "First harmonic  e")
    speed.set(xlim=(-0.002, 0.083), xticks=np.arange(5)*0.02, ylim=(0.88, 1.268),
              yticks=[0.9, 1.0, 1.1, 1.2])
    error = panel(fig, [0.104, 0.133, 0.869, 0.232], "(c) Error in the second-order profile",
                  r"Maximum  $k\,|\Delta\eta|$", "First harmonic  e")
    error.set(xscale="log", yscale="log", xlim=(0.0011, 0.09), ylim=(1e-9, 0.05))
    error.set_xticks([0.00125, 0.0025, 0.005, 0.01, 0.02, 0.04, 0.08],
                     ["0.00125", "0.0025", "0.005", "0.01", "0.02", "0.04", "0.08"])
    error.set_yticks([1e-9, 1e-7, 1e-5, 1e-3, 1e-1])
    error.xaxis.set_minor_locator(NullLocator())
    error.yaxis.set_minor_locator(NullLocator())
    hs.grid(error)
    handles = []
    for i, (d, b) in enumerate((("deep", "elevation"), ("deep", "depression"),
                                 ("unit", "elevation"), ("unit", "depression"))):
        subset = pick(rows, kind="wilton", depth=d, branch=b)
        e, c, c2, err = (col(subset, k) for k in ("e", "c", "c2", "error"))
        line = dict(color=hs.SERIES[i], ls=hs.DASHES[i], lw=1.2)
        mark = dict(marker=hs.MARKERS[i], mfc=hs.PAPER, ms=3.4, mew=0.85)
        speed.plot(e, c, **line)
        speed.plot(e[2 + i % 2::4], c2[2 + i % 2::4], color=line["color"], ls="none", **mark)
        # At small e the two branch errors nearly coincide. Stagger the markers.
        error.plot(e, err, **line, **mark, markevery=[i % 2, 2 + i % 2, 4 + i % 2,
                   8 + i % 2, 14 + i % 2, 22 + i % 2, 30 + i % 2])
        depth = "Deep" if d == "deep" else "Unit depth"
        handles.append(keyline(i, f"{depth}, {b}", marker=True))
    error.plot(e, e**3, ls="--", color=hs.SLATE, lw=0.8)
    handles.append(Line2D([], [], color=hs.SLATE, ls="--", label=r"$e^3$"))
    legend(fig, handles, y=0.054, handlelength=1.6, columnspacing=0.9)
    legend(fig, [Line2D([], [], color=hs.INK, label="Conformal"),
                 Line2D([], [], color=hs.INK, marker="o", ms=3.5, mfc=hs.PAPER,
                        ls="none", label="Second order")], x=0.782, y=0.474)
    svg(fig, CAP)


@lru_cache(None)
def ripples(frame):
    return pick(data("anim_capillary_wilton"), frame=frame)


def crapper_panel(ax, rows):
    period(ax)
    ax.set(ylim=(-4.12, 1.02), yticks=[-4, -3, -2, -1, 0, 1])
    baseline(ax)
    water(ax, col(rows, "xc"), col(rows, "zc"), -4.12)


def wilton_panel(ax, rows, relative=False):
    period(ax)
    baseline(ax)
    ax.set(ylim=(-2.25, 1.75) if relative else (-0.34, 0.21),
           yticks=[-2, -1, 0, 1] if relative else [-0.3, -0.15, 0, 0.15])
    scale = float(rows[0]["e"]) if relative else 1
    for i, key in enumerate(("ze", "zd")):
        ax.plot(col(rows, "x"), col(rows, key) / scale,
                color=hs.SERIES[i], ls=hs.DASHES[i])


def branch_key(fig, x, y):
    legend(fig, [keyline(0, "Elevation"), keyline(1, "Depression")], x=x, y=y)


def capillary_montage():
    fig = canvas(5.5)
    for i, (frame, name) in enumerate(((1, "Smooth"), (24, "Vertical"), (36, "Folded"))):
        y = 0.684 - 0.298*i
        rows = ripples(frame)
        a, e, ce, cd = (float(rows[0][k]) for k in ("a", "e", "ce", "cd"))
        symbol = r"\sqrt{2}-1" if frame == 24 else f"{a:.4f}"
        left = rf"({'ace'[i]}) {name} trough     $a = {symbol}$"
        right = rf"({'bdf'[i]}) Wilton     $e = {e:.3f}$     $\Delta c = {ce-cd:.4f}$"
        xlabel = "Position  kx" if i == 2 else None
        ax = panel(fig, [0.084, y, 0.383, 0.208], left, "Elevation  kz", xlabel)
        crapper_panel(ax, rows)
        ax.set_yticks([-4, -2, 0])
        ax = panel(fig, [0.586, y, 0.390, 0.208], right, r"Scaled profile  $k\eta/e$", xlabel)
        wilton_panel(ax, rows, relative=True)
    fig.text(0.272, 0.965, "Crapper waves", ha="center", va="center", color=hs.NAVY, fontsize=10)
    branch_key(fig, 0.78, 0.988)
    svg(fig, RIPPLES)


def capillary_frame(fig, frame):
    rows = ripples(frame)
    a, e, amin = (float(rows[0][k]) for k in ("a", "e", "amin"))
    a_string = r"\sqrt{2}-1" if frame == 24 else f"{a:.4f}"
    ax = panel(fig, [0.087, 0.205, 0.345, 0.67], rf"Crapper trough      $a = {a_string}$",
               "Elevation  kz", "Position  kx")
    crapper_panel(ax, rows)
    stage = "First vertical tangent" if frame == 24 else "Folded" if amin < 0 else "Single valued"
    fig.text(0.25, 0.043, rf"{stage}      $\min A = {amin:.4f}$",
             ha="center", va="center", color=hs.WINE if amin < 0 else hs.NAVY)

    ax = panel(fig, [0.575, 0.58, 0.395, 0.235], rf"Wilton profiles      $e = {e:.3f}$",
               r"Elevation  $k\eta$", "Position  kx")
    wilton_panel(ax, rows)
    branch_key(fig, 0.774, 0.982)
    history = [ripples(j)[0] for j in range(1, frame + 1)]
    gap = float(rows[0]["ce"]) - float(rows[0]["cd"])
    ax = panel(fig, [0.575, 0.145, 0.395, 0.235], rf"Speed gap      $\Delta c = {gap:.4f}$",
               r"Speed  $c_e$", "First harmonic  e")
    ax.set(xlim=(0, 0.156), ylim=(1.13, 1.26), xticks=[0, 0.05, 0.1, 0.15],
           yticks=[1.15, 1.20, 1.25])
    # Near resonance the measured gap is smaller than a full pair of markers.
    gap_pt = gap * ax.bbox.height * 72 / (fig.dpi * np.ptp(ax.get_ylim()))
    size = min(4, 0.6 * gap_pt)
    for i, k in enumerate(("ce", "cd")):
        ax.plot(col(history, "e"), col(history, k), color=hs.SERIES[i], ls=hs.DASHES[i],
                marker=hs.MARKERS[i], ms=size, mew=min(1, size/3),
                markevery=[-1], mfc=hs.PAPER)


@lru_cache(None)
def deep(frame):
    return pick(data("anim_vorticity_catseye"), kind="deep", frame=frame)


def deep_panel(ax, rows):
    period(ax, trough=True)
    ax.set(ylim=(-4.77, 1.36), yticks=[-4, -3, -2, -1, 0, 1])
    baseline(ax)
    water(ax, col(rows, "x"), col(rows, "z"), -4.77)


@lru_cache(None)
def point(kind):
    row, = pick(data("vorticity_catseye"), kind=kind)
    return tuple(float(row[k]) for k in ("x", "z", "chi") if row[k])


@lru_cache(None)
def flow(zoom):
    """Contour the measured streamfunction on the curved physical mesh once."""
    rows = pick(data("vorticity_catseye"), kind="zoom" if zoom else "eye")
    levels = int(rows[-1]["level"])
    x, z, chi = (col(rows, k).reshape(levels, -1) for k in ("x", "z", "chi"))
    if zoom:
        x -= PI
    contours = contourpy.contour_generator(x=x, y=z, z=chi)
    _, _, sep = point("saddle")
    if zoom:
        # Use the small difference from the bed value to distinguish passing paths.
        diff = sep - chi[0, 0]
        opened = sep - diff * np.array([3, 1.5, 0.75, 0.35, 0.10])
        closed = sep + diff * np.array([0.12, 0.4, 0.8, 1.5])
    else:
        opened = [0.35, 0.75, 1.15, 1.55, 1.95, 2.22]
        closed = [2.45, 2.59, 2.74, 2.88, 3.00, 3.05]
    lines = []
    for values, colour, width, pattern in (
            (opened, hs.SLATE, 0.53, "-"), (closed, hs.TEAL, 0.72, "-"),
            ([sep], hs.WINE, 1.05, hs.DASHES[1])):
        paths = [seg for value in values for seg in contours.lines(value)]
        assert paths
        lines.append((paths, colour, width, pattern))
    return x[-1], z[-1], lines


def flow_panel(ax, zoom=False):
    edge_x, edge_z, lines = flow(zoom)
    for segments, colour, width, pattern in lines:
        ax.add_collection(LineCollection(segments, colors=colour, linewidths=width,
                                          linestyles=pattern))
    sx, sz, _ = point("saddle")
    if zoom:
        ax.set(xlim=(-0.18, 0.18), ylim=(-1.002, -0.968),
               xticks=[-0.15, 0, 0.15], yticks=[-1, -0.99, -0.98, -0.97])
        saddles = [sx - PI]
    else:
        ax.set(xlim=(-PI - 0.24, PI + 0.24), ylim=(-1.085, 0.34),
               yticks=[-1, -0.5, 0])
        ax.set_xticks([-PI, 0, PI], ["−π", "0", "π"])
        ax.plot(edge_x, edge_z, color=hs.NAVY, lw=1.3)
        cx, cz, _ = point("center")
        ax.plot(cx, cz, "D", mfc=hs.PAPER, mec=hs.INK, ms=4, zorder=4)
        saddles = [sx - 2*PI, sx]
    ax.axhspan(ax.get_ylim()[0], -1, color=hs.SAND, lw=0, zorder=0)
    ax.axhline(-1, color=hs.INK, lw=1)
    ax.plot(saddles, [sz]*len(saddles), ls="none", marker="x", ms=5,
            color=hs.INK, mew=1.2, zorder=4)


def symbol(marker, label, colour):
    return Line2D([], [], ls="none", color=colour, marker=marker,
                  mfc=hs.PAPER, ms=4.5, label=label)


def vorticity_static():
    fig = canvas(3.82)
    rows = pick(data("vorticity_catseye"), kind="deep")
    ax = panel(fig, [0.078, 0.29, 0.347, 0.616],
               r"(a) Deep water     $\Omega = +2.5$", "Elevation  kz", "Position  kx")
    deep_panel(ax, rows)
    x, z = point("neck")
    ax.plot([x, 2*PI - x], [z, z], color=hs.WINE, marker="|", ms=4, lw=1.3)
    w = deep(FRAMES)[0]
    fig.text(0.25, 0.141, rf"$H_w/\lambda = {float(w['ratio']):.2f}$     "
             rf"$c_e = {float(w['c']):.4f}$", ha="center")
    fig.text(0.25, 0.088, rf"$\min A = {float(w['amin']):.4f}$", ha="center")
    fig.text(0.25, 0.035, f"Neck width  {2*(PI-x):.5f}", ha="center", color=hs.WINE)

    ax = panel(fig, [0.582, 0.634, 0.398, 0.272],
               r"(b) Kelvin cat’s eye     $\Omega = -9$", "Height  kz", "Position  kx")
    flow_panel(ax)
    gap = 1 + point("saddle")[1]
    ax = panel(fig, [0.582, 0.193, 0.398, 0.266],
               f"(c) Saddle clearance  {gap:.5f}", "Height  kz", "Offset  kx − π")
    flow_panel(ax, zoom=True)
    legend(fig, [symbol("D", "Centre", hs.INK), symbol("x", "Saddle", hs.INK),
                 keyline(1, "Separatrix")], x=0.78, y=0.075, handlelength=1.5,
           columnspacing=0.85)
    svg(fig, SHEAR)


TRACERS = {
    "surface": ("^", hs.NAVY),
    "orbit": ("o", hs.WINE),
    "outer": ("o", hs.WINE),
    "gap": ("s", hs.OCHRE),
}


@lru_cache(None)
def trajectory(kind):
    rows = pick(data("anim_vorticity_catseye"), kind=kind)
    return tuple(col(rows, key) for key in ("t", "x", "z"))


def sample(frame):
    t, _, _ = trajectory("gap")
    stride, remainder = divmod(len(t)-1, FRAMES-1)
    assert remainder == 0
    end = stride*(frame-1)
    return end, t[end]


def tracers(ax, frame, zoom=False, compact=False):
    end, _ = sample(frame)
    for kind in (("gap",) if zoom else ("orbit", "outer", "surface")):
        marker, colour = TRACERS[kind]
        _, x, z = trajectory(kind)
        # Subtract a single period offset for the whole trail, so a particle
        # passing an edge never draws a spurious chord through the wave.
        tail = slice(max(0, end - (14 if kind == "surface" else 36)), end + 1)
        shift = PI if zoom else 2 * PI * np.floor((x[end] + PI)/(2 * PI))
        trail = x[tail] - shift
        for offset in ((-2*PI, 0, 2*PI) if kind == "surface" else (0,)):
            ax.plot(trail + offset, z[tail], color=colour, lw=1.1, zorder=5)
        ax.plot(trail[-1], z[end], ls="none", marker=marker, ms=4 if compact else 5,
                mew=1.3, color=colour, mfc=hs.PAPER, zorder=6)


def particle_key(fig, y):
    handles = [symbol(TRACERS[k][0], label, TRACERS[k][1]) for k, label in
               (("surface", "Near surface"), ("orbit", "Trapped"), ("gap", "Below saddle"))]
    handles.extend([symbol("D", "Centre", hs.INK), symbol("x", "Saddle", hs.INK),
                    keyline(1, "Separatrix")])
    legend(fig, handles, y=y, columnspacing=0.9, handlelength=1.35)


def vorticity_montage():
    fig = canvas(5.10)
    particle_key(fig, 0.999)
    for i, frame in enumerate((1, 19, FRAMES)):
        y = 0.688 - i * 0.291
        wave = deep(frame)
        _, t = sample(frame)
        left = rf"({'adg'[i]}) Shear     $H_w/\lambda = {float(wave[0]['ratio']):.3f}$"
        ax = panel(fig, [0.079, y, 0.203, 0.195], left, "Elevation  kz",
                   "Position  kx" if i == 2 else None)
        deep_panel(ax, wave)
        ax.set_yticks([-4, -2, 0])
        title = rf"({'beh'[i]}) Cat’s eye     $t = {t:.1f}$"
        ax = panel(fig, [0.386, y, 0.253, 0.195], title, "Height  kz",
                   "Position  kx" if i == 2 else None)
        flow_panel(ax)
        tracers(ax, frame, compact=True)
        ax = panel(fig, [0.758, y, 0.220, 0.195], f"({'cfi'[i]}) Bed passage",
                   "Height  kz", "Offset  kx − π" if i == 2 else None)
        flow_panel(ax, zoom=True)
        tracers(ax, frame, zoom=True, compact=True)
    svg(fig, ORBIT)


def vorticity_frame(fig, frame):
    particle_key(fig, 0.992)
    wave = deep(frame)
    ratio, amin = (float(wave[0][k]) for k in ("ratio", "amin"))
    ax = panel(fig, [0.078, 0.198, 0.332, 0.609],
               rf"Deep water      $H_w/\lambda = {ratio:.3f}$", "Elevation  kz", "Position  kx")
    deep_panel(ax, wave)
    state = "Overhanging" if amin < 0 else "Single valued"
    fig.text(0.247, 0.040, rf"{state}      $\min A = {amin:.4f}$", ha="center",
             va="center", color=hs.WINE if amin < 0 else hs.NAVY)
    _, t = sample(frame)
    ax = panel(fig, [0.552, 0.567, 0.419, 0.24],
               rf"Kelvin cat’s eye      $t = {t:.1f}$", "Height  kz", "Position  kx")
    flow_panel(ax)
    tracers(ax, frame)
    gap = point("saddle")[1] + 1
    ax = panel(fig, [0.552, 0.14, 0.419, 0.234],
               f"Passage below the saddle      {gap:.5f}", "Height  kz", "Offset  kx − π")
    flow_panel(ax, zoom=True)
    tracers(ax, frame, zoom=True)


def main():
    capillary_static()
    vorticity_static()
    capillary_montage()
    vorticity_montage()
    movie(RIPPLES, capillary_frame, (1, 24, FRAMES))
    movie(ORBIT, vorticity_frame, (1, 19, 26, FRAMES))


if __name__ == "__main__":
    main()
