# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Draw the Tutorial 4 looping GIF animation and key-frame SVG montage from measured CSVs."""
import csv
import shutil
import subprocess
import sys
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import style as hs
from matplotlib import font_manager
from matplotlib.lines import Line2D
from PIL import Image
from style import DOCS, plt

DESCRIPTIONS = {
    "anim-tut-continuation-drift": (
        "Particle trajectories over two wave periods compare an open channel with zero Eulerian "
        "current against a closed tank with zero mass transport. In the open channel surface, "
        "mid-depth, and bed particles all advance forward, whereas in the closed tank the bed "
        "particle migrates backward under the compensating return current. The fourth panel "
        "contrasts material and local vertical accelerations beneath the steep M55 crest."
    ),
}

# TeX often provides Libertinus in a tree outside the system font cache.
if shutil.which("kpsewhich"):
    _font_path = subprocess.run(
        ["kpsewhich", "LibertinusSerif-Regular.otf"],
        capture_output=True, text=True, check=False,
    ).stdout.strip()
    if Path(_font_path).is_file():
        font_manager.fontManager.addfont(_font_path)
hs.mpl.rcParams["font.serif"] = ["Libertinus Serif", *hs.mpl.rcParams["font.serif"]]
hs.mpl.rcParams["axes.formatter.useoffset"] = False

GIF_COMMENT = b"Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)"

# Consistent depth encoding across both GIF and static montage:
# surface = navy circle, mid-depth = teal triangle, bed = wine square.
PARTICLES = (
    ("surface", "Surface", hs.NAVY, "o"),
    ("mid", "Mid-depth", hs.TEAL, "^"),
    ("bed", "Bed", hs.WINE, "s"),
)
CASE_STYLE = {
    "P1": hs.DASHES[0],  # solid: open channel (u1 = 0)
    "P2": hs.DASHES[1],  # dashed: closed tank (u2 = 0)
}


@lru_cache(None)
def data(name):
    with (DOCS / "data" / (name + ".csv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def col(rows, name):
    return np.array([float(r[name]) if r[name] != "" else np.nan for r in rows])


def canvas(height, **kwargs):
    return plt.figure(figsize=(hs.WIDTH, height), **kwargs)


def check_edges(fig, key, *, fixed=False):
    """Also check each visible spine and the fixed-size animation canvas."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    edges = [
        spine.get_path().get_extents(spine.get_transform()).padded(0.4)
        for ax in fig.axes if ax.axison
        for spine in ax.spines.values() if spine.get_visible()
    ]
    for t in fig.findobj(hs.Text):
        if not t.get_visible() or not t.get_text().strip():
            continue
        box = t.get_window_extent(renderer)
        if any(box.overlaps(edge) for edge in edges):
            raise ValueError(f"{key} has a spine crossing {t.get_text()!r}")
        if fixed and not all(fig.bbox.contains(*pt) for pt in box.get_points()):
            raise ValueError(f"{key} clips {t.get_text()!r}")


def out(fig, key):
    check_edges(fig, key)
    hs.save(fig, key, DESCRIPTIONS[key])
    print(key + ".svg", flush=True)


def save_gif(key, images, delays):
    path = DOCS / "figures" / (key + ".gif")
    images[0].save(
        path,
        save_all=True,
        append_images=images[1:],
        duration=delays,
        loop=0,
        optimize=True,
        comment=GIF_COMMENT,
    )
    with Image.open(path) as gif:
        assert gif.n_frames == len(images) == 36
        assert gif.info["loop"] == 0
        for i, delay in enumerate(delays):
            gif.seek(i)
            assert gif.info["duration"] == delay
            assert gif.size == (1024, 512)
    print(path.name, flush=True)


def legend(fig, handles, y=1.0, x=0.5, **kwargs):
    fig.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(x, y),
        ncol=kwargs.pop("ncol", len(handles)),
        borderaxespad=0.0,
        **kwargs,
    )


def load_continuation():
    trajs = {}
    meta = {}
    frame_step = {}
    for r in data("tut_continuation_drift"):
        cid = r["case"]
        pname = r["particle"]
        step = int(r["step"])
        frame = int(r["frame"])
        trajs.setdefault((cid, pname), []).append(r)
        if frame > 0 and frame not in frame_step:
            frame_step[frame] = step
        if (cid, pname) not in meta:
            meta[(cid, pname)] = {
                "z0": float(r["z0"]),
                "stokes_drift": float(r["stokes_drift"]),
                "lab_drift": float(r["lab_drift"]),
                "passage_period": float(r["passage_period"]),
                "lambda": float(r["lambda"]),
                "c": float(r["c"]),
                "U1": float(r["U1"]),
                "U2": float(r["U2"]),
            }

    surfs = {}
    for r in data("tut_continuation_surf"):
        surfs.setdefault((r["case"], int(r["frame"])), []).append(r)

    m55 = data("tut_continuation_m55")

    assert len(trajs) == 6
    assert len(frame_step) == 36
    assert len(surfs) == 72
    assert len(m55) > 50
    return trajs, meta, frame_step, surfs, m55


def plot_orbit_panel(ax, case, surf_rows, trajs, *, end_step, xlim=(-0.55, 0.75)):
    xs = col(surf_rows, "x")
    eta = col(surf_rows, "eta")
    mask = (xs >= xlim[0] - 0.05) & (xs <= xlim[1] + 0.05)

    ax.fill_between(xs[mask], -1.0, eta[mask], color=hs.TEAL, alpha=0.085, zorder=0)
    ax.axhline(0.0, color=hs.SLATE, ls=hs.DASHES[3], lw=0.6, zorder=1)
    ax.axvline(0.0, color=hs.MIST, ls=hs.DASHES[1], lw=0.75, zorder=1)
    ax.axhline(-1.0, color=hs.INK, lw=0.95, zorder=2)
    ax.plot(xs[mask], eta[mask], color=hs.SLATE, ls="-", lw=1.05, zorder=3)

    ls = CASE_STYLE[case]
    for pname, _, color, marker in PARTICLES:
        rows = trajs[(case, pname)][:end_step]
        px = col(rows, "x")
        pz = col(rows, "z")
        lw = 1.65 if pname == "bed" else 1.25
        ax.plot(px, pz, color=color, ls=ls, lw=lw, zorder=4)
        # Open circle at t = 0 (drawn once the particle moves), filled symbol at current/final time.
        if len(px) > 1:
            ax.plot(
                px[0], pz[0], marker="o", ms=3.1,
                mfc=hs.PAPER, mec=hs.INK, mew=0.75, zorder=5,
            )
        ax.plot(
            px[-1], pz[-1], marker=marker, ms=3.9,
            mfc=color, mec=hs.PAPER, mew=0.5, zorder=6,
        )

    ax.set(
        xlim=xlim, ylim=(-1.09, 0.29),
        xticks=[-0.4, -0.2, 0.0, 0.2, 0.4, 0.6],
        yticks=[-1.0, -0.5, 0.0],
    )


def plot_displacement_panel(ax, trajs, *, end_step, live_t=None, show_markers=True):
    ax.axhspan(-30.0, 0.0, color=hs.SAND, zorder=-2)
    ax.axhline(0.0, color=hs.SLATE, lw=0.65, zorder=0)
    ax.axvline(1.0, color=hs.MIST, ls=hs.DASHES[1], lw=0.7, zorder=0)

    if live_t is not None:
        ax.axvline(live_t / 10.0, color=hs.SLATE, ls=":", lw=0.75, alpha=0.8, zorder=1)

    # Second-cycle marker indices chosen at well-separated extrema for the static montage.
    static_pick = {
        ("P1", "surface"): 176,
        ("P1", "mid"): 175,
        ("P1", "bed"): 175,
        ("P2", "surface"): 246,
        ("P2", "mid"): 173,
        ("P2", "bed"): 247,
    }

    for case in ("P2", "P1"):
        ls = CASE_STYLE[case]
        lw = 1.30 if case == "P1" else 1.18
        for pname, _, color, marker in PARTICLES:
            rows = trajs[(case, pname)][:end_step]
            t_norm = col(rows, "t") / 10.0
            dx_scaled = 100.0 * col(rows, "x")
            ax.plot(t_norm, dx_scaled, color=color, ls=ls, lw=lw, zorder=3)
            if show_markers:
                if live_t is None:
                    pi = static_pick[(case, pname)]
                    ax.plot(
                        t_norm[pi], dx_scaled[pi], marker=marker, ms=3.3,
                        mfc=hs.PAPER, mec=color, mew=0.85, zorder=5,
                    )
                    # At t = 2*tau draw hollow larger P2 symbols beneath smaller filled P1 symbols
                    # so near-coincident points (P2 surface +13.3, P1 bed +13.2) both stay visible.
                    if case == "P2":
                        ax.plot(
                            t_norm[-1], dx_scaled[-1], marker=marker, ms=4.5,
                            mfc=hs.PAPER, mec=color, mew=0.95, zorder=5,
                        )
                    else:
                        ax.plot(
                            t_norm[-1], dx_scaled[-1], marker=marker, ms=3.3,
                            mfc=color, mec=hs.PAPER, mew=0.45, zorder=6,
                        )
                else:
                    if case == "P2":
                        ax.plot(
                            t_norm[-1], dx_scaled[-1], marker=marker, ms=4.5,
                            mfc=hs.PAPER, mec=color, mew=0.95, zorder=5,
                        )
                    else:
                        ax.plot(
                            t_norm[-1], dx_scaled[-1], marker=marker, ms=3.3,
                            mfc=color, mec=hs.PAPER, mew=0.45, zorder=6,
                        )

    ax.text(
        0.24, -17.5, "Backward\n" + r"($\Delta x < 0$)",
        color=hs.WINE, fontsize=7.3, ha="center", va="center",
    )
    ax.set(
        xlim=(-0.04, 2.08), ylim=(-29.5, 56.0),
        xticks=[0.0, 0.5, 1.0, 1.5, 2.0],
        yticks=[-20, 0, 20, 40],
    )
    hs.grid(ax)


def plot_m55_panel(ax, m55_rows):
    z = col(m55_rows, "z")
    az_mat = col(m55_rows, "az_material")
    az_loc = col(m55_rows, "az_local")
    mid_row = [r for r in m55_rows if int(r["is_mid"]) == 1][0]
    z_mid = float(mid_row["z"])
    am_mid = float(mid_row["az_material"])
    al_mid = float(mid_row["az_local"])
    cv_mid = float(mid_row["convective_z"])

    ax.axvline(0.0, color=hs.SLATE, lw=0.65, zorder=0)
    ax.axhline(z_mid, color=hs.SLATE, ls=hs.DASHES[3], lw=0.7, zorder=0)

    ax.fill_betweenx(z, az_loc, az_mat, color=hs.TEAL, alpha=0.12, zorder=1)
    ax.plot(az_mat, z, color=hs.NAVY, ls=hs.DASHES[0], lw=1.35, zorder=3)
    ax.plot(az_loc, z, color=hs.WINE, ls=hs.DASHES[1], lw=1.30, zorder=3)

    # Mark the Tutorial 4 benchmark probe at z/d = -0.5 with hollow symbols.
    ax.plot(am_mid, z_mid, marker="o", ms=4.8, mfc=hs.PAPER, mec=hs.NAVY, mew=1.05, zorder=5)
    ax.plot(al_mid, z_mid, marker="s", ms=4.6, mfc=hs.PAPER, mec=hs.WINE, mew=1.05, zorder=5)

    # Place numeric probe values in the wide-open bottom-left quadrant.
    ax.text(
        -0.87, -0.74,
        "Probe at $z/d = -0.5$:\n"
        + rf"Material $a_z/g = {am_mid:.4f}$" + "\n"
        + rf"Local $(\partial w/\partial t)/g = {al_mid:.4f}$" + "\n"
        + rf"Gap $(u\,\partial w/\partial x)/g = +{cv_mid:.4f}$",
        color=hs.INK, fontsize=6.9, ha="left", va="center",
    )
    ax.set(
        xlim=(-0.90, 0.08), ylim=(-1.06, 0.44),
        xticks=[-0.8, -0.6, -0.4, -0.2, 0.0],
        yticks=[-1.0, -0.5, 0.0, 0.4],
    )
    hs.grid(ax)


def make_drift_legend_handles():
    handles = [
        Line2D([], [], color=color, ls="-", lw=1.35, marker=marker, ms=3.8,
               mfc=color, mec=hs.PAPER, mew=0.45, label=label)
        for _, label, color, marker in PARTICLES
    ]
    handles.append(Line2D([], [], color=hs.INK, ls=CASE_STYLE["P1"], lw=1.25, label="P1 (solid)"))
    handles.append(Line2D([], [], color=hs.INK, ls=CASE_STYLE["P2"], lw=1.20, label="P2 (dashed)"))
    return handles


def draw_continuation_montage():
    trajs, meta, frame_step, surfs, m55 = load_continuation()
    final_step = frame_step[36]
    fig = canvas(5.55)

    legend(
        fig, make_drift_legend_handles(),
        y=0.990, x=0.52, ncol=5, columnspacing=0.95, handlelength=1.65,
    )

    # Row 1: P1 and P2 particle orbits over 0 <= t <= 2*tau.
    ax_p1 = fig.add_axes([0.098, 0.600, 0.382, 0.285])
    plot_orbit_panel(ax_p1, "P1", surfs[("P1", 36)], trajs, end_step=final_step)
    ax_p1.set(
        xlabel="$x/d$", ylabel="$z/d$",
        title=r"(a)   P1 orbits: open channel ($\bar{u}_1 = 0$)",
    )
    ax_p1.title.set_fontsize(8.5)

    ax_p2 = fig.add_axes([0.592, 0.600, 0.382, 0.285])
    plot_orbit_panel(ax_p2, "P2", surfs[("P2", 36)], trajs, end_step=final_step)
    ax_p2.tick_params(labelleft=False)
    ax_p2.set(
        xlabel="$x/d$",
        title=r"(b)   P2 orbits: closed tank ($\bar{u}_2 = 0$)",
    )
    ax_p2.title.set_fontsize(8.5)

    # Dedicated compact legend above panel (d) for the M55 vertical acceleration curves.
    m55_handles = [
        Line2D([], [], color=hs.NAVY, ls=hs.DASHES[0], lw=1.35, marker="o", ms=3.8,
               mfc=hs.PAPER, mec=hs.NAVY, mew=0.95, label=r"Material $a_z/g$"),
        Line2D([], [], color=hs.WINE, ls=hs.DASHES[1], lw=1.30, marker="s", ms=3.6,
               mfc=hs.PAPER, mec=hs.WINE, mew=0.95, label=r"Local $(\partial w/\partial t)/g$"),
    ]
    legend(fig, m55_handles, y=0.492, x=0.783, ncol=2, columnspacing=0.9, handlelength=1.6)

    # Row 2 left: accumulated horizontal displacement for all six particles.
    ax_dx = fig.add_axes([0.098, 0.115, 0.382, 0.285])
    plot_displacement_panel(ax_dx, trajs, end_step=final_step, live_t=None, show_markers=True)
    ax_dx.set(
        xlabel=r"Time $t/\tau$",
        ylabel=r"Displacement $10^2\Delta x(t)/d$",
        title=r"(c)   Horizontal drift over $0 \leqslant t \leqslant 2\tau$",
    )
    ax_dx.title.set_fontsize(8.5)

    # Row 2 right: M55 vertical acceleration under the crest.
    ax_m55 = fig.add_axes([0.592, 0.115, 0.382, 0.285])
    plot_m55_panel(ax_m55, m55)
    ax_m55.set(
        xlabel=r"Vertical acceleration / $g$",
        ylabel="$z/d$",
        title="(d)   M55 crest vertical acceleration",
    )
    ax_m55.title.set_fontsize(8.5)

    p2_bed = meta[("P2", "bed")]
    p1_bed = meta[("P1", "bed")]
    fig.text(
        0.52, 0.015,
        r"In (a) and (b), open circles mark $t = 0$ and filled symbols mark $t = 2\tau$. "
        rf"Mean bed drift is $10^3 u_L/\sqrt{{gd}} = +{1000.0 * p1_bed['lab_drift']:.2f}$ in P1 "
        rf"and ${1000.0 * p2_bed['lab_drift']:.2f}$ in P2 ($T_L = {p2_bed['passage_period']:.3f}$).",
        ha="center", fontsize=7.55, color=hs.SLATE,
    )
    out(fig, "anim-tut-continuation-drift")


def draw_continuation_gif():
    trajs, meta, frame_step, surfs, _ = load_continuation()
    handles = make_drift_legend_handles()
    images, delays = [], []

    for f in range(1, 37):
        end_step = frame_step[f]
        t = float(trajs[("P1", "surface")][end_step - 1]["t"])
        p1_bed_x = float(trajs[("P1", "bed")][end_step - 1]["x"])
        p2_bed_x = float(trajs[("P2", "bed")][end_step - 1]["x"])

        fig = plt.figure(figsize=(6.4, 3.2), dpi=160, facecolor=hs.PAPER)

        # Left top: P1 open channel moving surface + 3 particle trails.
        ax_p1 = fig.add_axes([0.088, 0.538, 0.422, 0.228], facecolor=hs.PAPER)
        plot_orbit_panel(ax_p1, "P1", surfs[("P1", f)], trajs, end_step=end_step)
        ax_p1.tick_params(labelbottom=False)
        ax_p1.set_ylabel("$z/d$")
        ax_p1.set_title(r"P1: open channel ($\bar{u}_1 = 0$, $\bar{u}_2 > 0$)", fontsize=8.3)

        # Left bottom: P2 closed tank moving surface + 3 particle trails.
        ax_p2 = fig.add_axes([0.088, 0.208, 0.422, 0.228], facecolor=hs.PAPER)
        plot_orbit_panel(ax_p2, "P2", surfs[("P2", f)], trajs, end_step=end_step)
        ax_p2.set(xlabel="$x/d$", ylabel="$z/d$")
        ax_p2.set_title(r"P2: closed tank ($\bar{u}_1 < 0$, $\bar{u}_2 = 0$)", fontsize=8.3)

        # Right: accumulated horizontal displacement 10^2 Delta x(t) / d vs t / tau.
        ax_dx = fig.add_axes([0.625, 0.208, 0.348, 0.558], facecolor=hs.PAPER)
        plot_displacement_panel(ax_dx, trajs, end_step=end_step, live_t=t, show_markers=True)
        ax_dx.set(
            xlabel=r"Time $t/\tau$",
            ylabel=r"$10^2\Delta x(t)/d$",
            title="Horizontal displacement",
        )
        ax_dx.title.set_fontsize(8.5)

        fig.text(
            0.50, 0.946,
            r"Particle drift over two periods ($\tau = 10$): open channel vs closed tank",
            color=hs.NAVY, fontsize=10.2, ha="center", va="center",
        )
        legend(fig, handles, y=0.892, x=0.50, ncol=5, columnspacing=0.85, handlelength=1.55)

        fig.text(0.105, 0.024, rf"$t/\tau = {t / 10.0:.2f}$", ha="center", va="bottom", fontsize=7.9)
        fig.text(
            0.375, 0.024,
            rf"P1 bed: $10^2\Delta x/d = {100.0 * p1_bed_x:+.1f}$",
            ha="center", va="bottom", fontsize=7.9, color=hs.NAVY,
        )
        fig.text(
            0.660, 0.024,
            rf"P2 bed: $10^2\Delta x/d = {100.0 * p2_bed_x:+.1f}$",
            ha="center", va="bottom", fontsize=7.9, color=hs.WINE,
        )
        fig.text(
            0.900, 0.024,
            r"$H_w/d = 0.30$",
            ha="center", va="bottom", fontsize=7.9, color=hs.SLATE,
        )

        key_frame = f"anim-tut-continuation-drift frame {f}"
        hs.check_layout(fig, key_frame)
        check_edges(fig, key_frame, fixed=True)
        rgba = np.asarray(fig.canvas.buffer_rgba())
        images.append(Image.fromarray(rgba).convert("RGB"))
        delays.append(700 if f == 1 else 1400 if f == 36 else 120)
        plt.close(fig)

    save_gif("anim-tut-continuation-drift", images, delays)


def main():
    draw_continuation_montage()
    draw_continuation_gif()


if __name__ == "__main__":
    main()
