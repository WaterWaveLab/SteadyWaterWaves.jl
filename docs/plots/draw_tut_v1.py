# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Draw the Tutorial 1-3 animations and key-frame SVG montages from measured CSVs."""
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
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, NullLocator
from PIL import Image
from style import DOCS, plt

DESCRIPTIONS = {
    "anim-tut-ssgw-crest": (
        "Deep-water waves steepen from small to nearly limiting height. "
        "A uniform sixty-four-node grid develops crest oscillations and spectral aliasing, "
        "whereas Möbius clustering with five hundred twelve nodes preserves rapid cosine decay."
    ),
    "anim-tut-fourier-currents": (
        "Two waves of the same period propagate in an open channel with zero Eulerian current "
        "and in a closed tank with zero volume transport. Subsurface arrows and drift profiles "
        "contrast positive forward drift everywhere in the open channel against negative bed "
        "return flow in the closed tank."
    ),
    "anim-tut-stokes-cnoidal": (
        "A wave of fixed height sweeps logarithmically across the Stokes and cnoidal regimes. "
        "Fifth-order Stokes theory matches the Euler surface up to the Stokes-Ursell boundary "
        "before breaking down, while fifth-order cnoidal theory fails for short waves and "
        "matches long waves closely."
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


def keyline(i, label, *, marker=False, **options):
    args = dict(color=hs.SERIES[i], ls=hs.DASHES[i], label=label)
    if marker:
        args.update(marker=hs.MARKERS[i], ms=3.5, mfc=hs.PAPER)
    return Line2D([], [], **(args | options))


def legend(fig, handles, y=1.0, x=0.5, **kwargs):
    fig.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(x, y),
        ncol=kwargs.pop("ncol", len(handles)),
        borderaxespad=0.0,
        **kwargs,
    )


def logaxis(ax, axis, ticks, labels=None):
    getattr(ax, "set_" + axis + "scale")("log")
    which = getattr(ax, axis + "axis")
    which.set_minor_locator(NullLocator())
    which.set_major_locator(FixedLocator(ticks))
    if labels is not None:
        getattr(ax, "set_" + axis + "ticklabels")(labels)


def fmt_sci_tex(x):
    if not np.isfinite(x):
        return r"\text{n/a}"
    if x == 0.0:
        return "0"
    exp = int(np.floor(np.log10(abs(x))))
    mant = x / (10.0 ** exp)
    if abs(mant) >= 9.95:
        mant /= 10.0
        exp += 1
    if exp == 0:
        return f"{mant:.2f}"
    return rf"{mant:.1f}\times 10^{{{exp}}}"


# =============================================================================
# 1. Tutorial 1: Deep-water SSGW steepening (uniform N = 64 vs Möbius N = 512)
# =============================================================================

def load_ssgw():
    profs, specs = {}, {}
    for r in data("tut_ssgw_anim"):
        profs.setdefault(int(r["frame"]), []).append(r)
    for r in data("tut_ssgw_anim_spec"):
        specs.setdefault(int(r["frame"]), []).append(r)
    assert len(profs) == 36 and len(specs) == 36
    return profs, specs


def plot_ssgw_spectrum(ax, spec_rows, *, show_cutoff_label=False):
    j = col(spec_rows, "j")
    a512 = col(spec_rows, "amp_512")
    a64 = col(spec_rows, "amp_64")

    # Trim below the plotting floor so exact zeros do not trigger vertical drops.
    m512 = np.isfinite(a512) & (a512 > 5e-17) & (j <= 160)
    if np.any(m512):
        last512 = np.flatnonzero(m512)[-1] + 1
        j5 = j[:last512]
        v5 = np.maximum(a512[:last512], 5e-17)
        step5 = max(1, len(j5) // 5)
        ax.plot(
            j5, v5, color=hs.NAVY, ls=hs.DASHES[0], lw=1.25,
            marker=hs.MARKERS[0], markevery=step5, ms=2.8, mfc=hs.PAPER, mew=0.8,
        )

    m64 = np.isfinite(a64) & (a64 > 5e-17) & (j <= 32)
    if np.any(m64):
        last64 = np.flatnonzero(m64)[-1] + 1
        j6 = j[:last64]
        v6 = np.maximum(a64[:last64], 5e-17)
        step6 = max(1, len(j6) // 4)
        ax.plot(
            j6, v6, color=hs.WINE, ls=hs.DASHES[1], lw=1.25,
            marker=hs.MARKERS[1], markevery=step6, ms=2.8, mfc=hs.PAPER, mew=0.8,
        )
        # Emphasize the Nyquist tail mode j = 32 when visible above the floor.
        if np.isfinite(a64[31]) and a64[31] > 1e-16:
            ax.plot(32.0, a64[31], marker="s", ms=4.2, color=hs.WINE, mfc=hs.WINE, zorder=5)

    ax.axvline(32.0, color=hs.SLATE, ls=hs.DASHES[3], lw=0.75)
    logaxis(ax, "y", [1e-15, 1e-10, 1e-5, 1.0])
    ax.set(xlim=(-4.0, 165.0), ylim=(1e-16, 1.5), xticks=[0, 32, 80, 160])
    if show_cutoff_label:
        ax.text(36.0, 0.55, "$j = 32$", color=hs.SLATE, fontsize=7.2, va="top", ha="left")
    hs.grid(ax)


def draw_ssgw_montage():
    profs, specs = load_ssgw()
    key_frames = [12, 24, 36]  # s = 0.20, 0.35, 0.42
    fig = canvas(4.12)

    handles = [
        keyline(0, "Converged Möbius ($N = 512$)", marker=True),
        keyline(1, "Uniform grid ($N = 64$)", marker=True),
    ]
    legend(fig, handles, y=0.986, ncol=2)

    col_xs = [0.105, 0.410, 0.715]
    col_w = 0.258
    labels_top = ["(a)", "(b)", "(c)"]
    labels_bot = ["(d)", "(e)", "(f)"]

    for idx, f in enumerate(key_frames):
        pr = profs[f]
        sr = specs[f]
        s = float(pr[0]["s"])
        q = float(pr[0]["q_512"])
        x = col(pr, "x")
        e64 = col(pr, "eta_64")
        e512 = col(pr, "eta_512")
        a512 = float(pr[0]["crest_512"])

        # Top row: crest-centered profile k(eta - a_512) on [-0.5, 0.5]
        ax_top = fig.add_axes([col_xs[idx], 0.565, col_w, 0.295])
        mask = (x >= -0.52) & (x <= 0.52)
        ax_top.fill_between(x[mask], -0.22, (e512 - a512)[mask], color=hs.TEAL, alpha=0.085)
        ax_top.plot(x[mask], (e512 - a512)[mask], color=hs.NAVY, ls=hs.DASHES[0], lw=1.35)
        ax_top.plot(x[mask], (e64 - a512)[mask], color=hs.WINE, ls=hs.DASHES[1], lw=1.25)
        ax_top.set(
            xlim=(-0.50, 0.50), ylim=(-0.20, 0.03),
            xticks=[-0.5, 0.0, 0.5], yticks=[-0.2, -0.1, 0.0],
            xlabel="$kx$",
            title=f"{labels_top[idx]}   $s = {s:.2f}$, $q = {q:.2f}$",
        )
        ax_top.title.set_fontsize(8.6)
        if idx == 0:
            ax_top.set_ylabel(r"$k(\eta - a_{512})$")
        else:
            ax_top.tick_params(labelleft=False)
        hs.grid(ax_top)

        # Bottom row: cosine spectrum |y_j|
        ax_bot = fig.add_axes([col_xs[idx], 0.145, col_w, 0.285])
        plot_ssgw_spectrum(ax_bot, sr, show_cutoff_label=(idx == 0))
        ax_bot.set(xlabel="Cosine mode $j$", xticks=[0, 32, 80, 160])
        ax_bot.set_title(f"{labels_bot[idx]}   Spectrum at $s = {s:.2f}$", fontsize=8.6)
        if idx == 0:
            ax_bot.set_ylabel(r"Amplitude $|y_j|$")
        else:
            ax_bot.tick_params(labelleft=False)

    b64_end = float(profs[36][0]["bern_64"])
    b512_end = float(profs[36][0]["bern_512"])
    fig.text(
        0.52, 0.022,
        rf"At $s = 0.42$, the Bernoulli defect is ${fmt_sci_tex(b64_end)}$ for $N = 64$ "
        rf"and ${fmt_sci_tex(b512_end)}$ for Möbius $N = 512$.",
        ha="center", fontsize=7.9, color=hs.SLATE,
    )
    out(fig, "anim-tut-ssgw-crest")


def draw_ssgw_gif():
    profs, specs = load_ssgw()
    key_titles = {
        1: "Small deep-water wave",
        12: "Moderate deep-water wave",
        24: "Uniform-grid aliasing onset",
        36: "Steep crest: uniform aliasing vs Möbius clustering",
    }
    handles = [
        keyline(0, "Converged Möbius ($N = 512$)", marker=True),
        keyline(1, "Uniform grid ($N = 64$)", marker=True),
    ]
    images, delays = [], []

    for f in range(1, 37):
        pr = profs[f]
        sr = specs[f]
        s = float(pr[0]["s"])
        q = float(pr[0]["q_512"])
        b64 = float(pr[0]["bern_64"])
        b512 = float(pr[0]["bern_512"])
        x = col(pr, "x")
        e64 = col(pr, "eta_64")
        e512 = col(pr, "eta_512")
        diff_mm = 1000.0 * (e64 - e512)

        fig = plt.figure(figsize=(6.4, 3.2), dpi=160, facecolor=hs.PAPER)

        # Left top: full free surface k*eta on [-pi, pi]
        ax_wave = fig.add_axes([0.100, 0.475, 0.420, 0.285], facecolor=hs.PAPER)
        ax_wave.fill_between(x, -0.44, e512, color=hs.TEAL, alpha=0.09)
        ax_wave.axhline(0.0, color=hs.SLATE, ls=hs.DASHES[1], lw=0.6)
        ax_wave.plot(x, e512, color=hs.NAVY, ls=hs.DASHES[0], lw=1.45)
        ax_wave.plot(x, e64, color=hs.WINE, ls=hs.DASHES[1], lw=1.25)
        ax_wave.set(
            xlim=(-np.pi, np.pi), ylim=(-0.44, 0.62),
            xticks=[-3, -2, -1, 0, 1, 2, 3], yticks=[-0.4, 0.0, 0.4],
            ylabel=r"$k\eta$", title="Free surface",
        )
        ax_wave.tick_params(labelbottom=False)
        ax_wave.title.set_fontsize(8.8)

        # Left bottom: aliasing error 10^3 k(eta_64 - eta_512)
        ax_err = fig.add_axes([0.100, 0.200, 0.420, 0.215], facecolor=hs.PAPER)
        ax_err.axhline(0.0, color=hs.SLATE, lw=0.6)
        ax_err.fill_between(x, 0.0, diff_mm, color=hs.WINE, alpha=0.11)
        ax_err.plot(x, diff_mm, color=hs.WINE, lw=1.15)
        ax_err.set(
            xlim=(-np.pi, np.pi), ylim=(-17.5, 17.5),
            xticks=[-3, -2, -1, 0, 1, 2, 3], yticks=[-15, 0, 15],
            xlabel="$kx$", ylabel=r"$10^3\Delta(k\eta)$",
        )
        hs.grid(ax_err)

        # Right: cosine spectrum |y_j|
        ax_spec = fig.add_axes([0.648, 0.200, 0.328, 0.560], facecolor=hs.PAPER)
        plot_ssgw_spectrum(ax_spec, sr, show_cutoff_label=True)
        ax_spec.set(xlabel="Cosine mode $j$", ylabel=r"$|y_j|$", title="Cosine spectrum")
        ax_spec.title.set_fontsize(8.8)

        title = key_titles.get(
            f,
            "Steepening towards the crest limit" if f > 24
            else "Crest sharpening in deep water" if f > 12
            else "Steepening in deep water",
        )
        fig.text(0.50, 0.946, title, color=hs.NAVY, fontsize=10.6, ha="center", va="center")
        legend(fig, handles, y=0.892, x=0.50, ncol=2)

        fig.text(0.135, 0.040, f"$s = {s:.3f}$", ha="center", fontsize=8.2)
        fig.text(0.325, 0.040, f"$q_{{512}} = {q:.3f}$", ha="center", fontsize=8.2)
        fig.text(0.590, 0.040, rf"Defect ($N=64$): ${fmt_sci_tex(b64)}$", ha="center", fontsize=8.2, color=hs.WINE)
        fig.text(0.855, 0.040, rf"Defect ($N=512$): ${fmt_sci_tex(b512)}$", ha="center", fontsize=8.2, color=hs.NAVY)

        key_frame = f"anim-tut-ssgw-crest frame {f}"
        hs.check_layout(fig, key_frame)
        check_edges(fig, key_frame, fixed=True)
        rgba = np.asarray(fig.canvas.buffer_rgba())
        images.append(Image.fromarray(rgba).convert("RGB"))
        delays.append(1100 if f in key_titles else 170 if f > 24 else 120)
        plt.close(fig)

    save_gif("anim-tut-ssgw-crest", images, delays)


# =============================================================================
# 2. Tutorial 2: Propagating P1 vs P2 over one period tau = 10
# =============================================================================

def load_fourier():
    surfs = {}
    meta = {}
    for r in data("tut_fourier_anim"):
        cid = r["case"]
        f = int(r["frame"])
        surfs.setdefault((cid, f), []).append(r)
        if cid not in meta:
            meta[cid] = {
                "k": float(r["k"]),
                "lambda": float(r["lambda"]),
                "c": float(r["c"]),
                "U1": float(r["U1"]),
                "U2": float(r["U2"]),
            }
    arrows, probes, drifts, tracers = {}, {}, {}, {}
    for r in data("tut_fourier_anim_vel"):
        kind = r["kind"]
        cid = r["case"]
        f = int(r["frame"])
        if kind == "arrow":
            arrows.setdefault((cid, f), []).append(r)
        elif kind == "probe":
            probes.setdefault((cid, f), []).append(r)
        elif kind == "drift":
            drifts.setdefault(cid, []).append(r)
        elif kind == "tracer":
            tracers.setdefault((cid, int(r["level"])), []).append(r)
    assert len(meta) == 2 and len(surfs) == 72
    return surfs, meta, arrows, probes, drifts, tracers


def plot_tank_panel(ax, surf_rows, arrow_rows, *, case, tracer_paths=None, frame_idx=None, arrow_scale=0.34):
    x = col(surf_rows, "x")
    eta = col(surf_rows, "eta")
    is_p1 = case == "P1"
    line_col = hs.NAVY if is_p1 else hs.WINE
    line_ls = hs.DASHES[0] if is_p1 else hs.DASHES[1]

    ax.fill_between(x, -1.0, eta, color=hs.TEAL, alpha=0.085)
    ax.axhline(0.0, color=hs.SLATE, ls=hs.DASHES[3], lw=0.6)
    ax.axhline(-1.0, color=hs.INK, lw=0.9)
    ax.axvline(0.0, color=hs.MIST, ls=hs.DASHES[1], lw=0.65)
    ax.plot(x, eta, color=line_col, ls=line_ls, lw=1.4)

    ax_x = col(arrow_rows, "x")
    ax_z = col(arrow_rows, "z")
    ax_u = col(arrow_rows, "u")
    ax_w = col(arrow_rows, "w")

    # Colour forward (u >= 0) and backward (u < 0) velocity arrows distinctly.
    pos = ax_u >= 0.0
    neg = ~pos
    qkw = dict(
        scale_units="xy", angles="xy", scale=arrow_scale,
        width=0.0048, headwidth=3.6, headlength=4.0, pivot="mid",
    )
    if np.any(pos):
        ax.quiver(ax_x[pos], ax_z[pos], ax_u[pos], ax_w[pos], color=hs.NAVY, **qkw)
    if np.any(neg):
        ax.quiver(ax_x[neg], ax_z[neg], ax_u[neg], ax_w[neg], color=hs.WINE, **qkw)

    if tracer_paths is not None and frame_idx is not None:
        for lvl in (1, 3):  # surface and bed tracers at x = 0
            tr = tracer_paths[(case, lvl)]
            tx = col(tr[:frame_idx], "x")
            tz = col(tr[:frame_idx], "z")
            c_tr = hs.TEAL if lvl == 1 else hs.OCHRE
            ax.plot(tx, tz, color=c_tr, lw=0.95, zorder=4)
            ax.plot(tx[0], tz[0], "o", ms=2.4, mfc=hs.PAPER, mec=hs.INK, mew=0.6, zorder=5)
            ax.plot(tx[-1], tz[-1], "o", ms=3.0, mfc=c_tr, mec=hs.PAPER, mew=0.5, zorder=6)

    ax.set(xlim=(-5.0, 5.0), ylim=(-1.04, 0.28), xticks=[-4, -2, 0, 2, 4], yticks=[-1.0, -0.5, 0.0])


def plot_drift_profile(ax, drifts, meta, *, show_ylabel=True):
    ax.axvspan(-14.5, 0.0, color=hs.SAND, zorder=-2)
    ax.axvline(0.0, color=hs.SLATE, lw=0.65)
    for i, cid in enumerate(("P1", "P2")):
        rows = drifts[cid]
        z = col(rows, "z")
        uL = 1000.0 * col(rows, "u")
        ax.plot(
            uL, z, color=hs.SERIES[i], ls=hs.DASHES[i], lw=1.35,
            marker=hs.MARKERS[i], markevery=(i * 4, 10), ms=2.8, mfc=hs.PAPER, mew=0.75,
        )
    u1_p2 = 1000.0 * meta["P2"]["U1"]
    ax.axvline(u1_p2, color=hs.WINE, ls=hs.DASHES[3], lw=0.9)
    ax.set(xlim=(-14.5, 22.5), ylim=(-1.04, 0.28), xticks=[-10, 0, 10, 20], yticks=[-1.0, -0.5, 0.0])
    if show_ylabel:
        ax.set_ylabel("$z/d$")
    hs.grid(ax)


def draw_fourier_montage():
    surfs, meta, arrows, probes, drifts, _ = load_fourier()
    fig = canvas(5.45)

    handles = [
        keyline(0, r"P1: open channel ($\bar{u}_1 = 0$, $\bar{u}_2 > 0$)", marker=True),
        keyline(1, r"P2: closed tank ($\bar{u}_1 < 0$, $\bar{u}_2 = 0$)", marker=True),
    ]
    legend(fig, handles, y=0.990, ncol=2, columnspacing=1.2)

    # Row 1: P1 at t = 0 (frame 1) and t = tau/2 (frame 19)
    # Row 2: P2 at t = 0 (frame 1) and t = tau/2 (frame 19)
    specs_grid = [
        ("P1", 1,  0.095, 0.720, r"(a)   P1 at $t = 0$ (crest at $x = 0$)"),
        ("P1", 19, 0.560, 0.720, r"(b)   P1 at $t = \tau/2$ (trough at $x = 0$)"),
        ("P2", 1,  0.095, 0.475, r"(c)   P2 at $t = 0$ (crest at $x = 0$)"),
        ("P2", 19, 0.560, 0.475, r"(d)   P2 at $t = \tau/2$ (trough at $x = 0$)"),
    ]
    for cid, f, x0, y0, title in specs_grid:
        ax = fig.add_axes([x0, y0, 0.415, 0.180])
        plot_tank_panel(ax, surfs[(cid, f)], arrows[(cid, f)], case=cid, arrow_scale=0.44)
        ax.set_title(title, fontsize=8.5)
        if x0 < 0.2:
            ax.set_ylabel("$z/d$")
        else:
            ax.tick_params(labelleft=False)
        if cid == "P1":
            ax.tick_params(labelbottom=False)
        else:
            ax.set_xlabel("$x/d$")

    # Row 3 left: instantaneous horizontal velocity at x = 0 under crest and trough
    ax_u = fig.add_axes([0.095, 0.125, 0.400, 0.215])
    ax_u.axvspan(-0.16, 0.0, color=hs.SAND, zorder=-2)
    ax_u.axvline(0.0, color=hs.SLATE, lw=0.65)
    for f, mark_shift in ((1, 0), (19, 3)):
        for i, cid in enumerate(("P1", "P2")):
            pr = probes[(cid, f)]
            ax_u.plot(
                col(pr, "u"), col(pr, "z"), color=hs.SERIES[i], ls=hs.DASHES[i], lw=1.25,
                marker=hs.MARKERS[i], markevery=(mark_shift + i * 2, 10), ms=2.6, mfc=hs.PAPER, mew=0.75,
            )
    ax_u.text(-0.105, 0.13, "Trough", color=hs.SLATE, fontsize=7.6, ha="center")
    ax_u.text(0.078, 0.13, "Crest", color=hs.SLATE, fontsize=7.6, ha="center")
    ax_u.set(
        xlim=(-0.16, 0.24), ylim=(-1.04, 0.28),
        xticks=[-0.1, 0.0, 0.1, 0.2], yticks=[-1.0, -0.5, 0.0],
        xlabel=r"Horizontal velocity $u(0, z, t)/\sqrt{gd}$", ylabel="$z/d$",
        title="(e)   Velocity at $x = 0$ (crest and trough)",
    )
    ax_u.title.set_fontsize(8.5)
    hs.grid(ax_u)

    # Row 3 right: period-averaged Lagrangian drift u_L(z) and Eulerian current U1
    ax_d = fig.add_axes([0.575, 0.125, 0.400, 0.215])
    plot_drift_profile(ax_d, drifts, meta, show_ylabel=False)
    ax_d.tick_params(labelleft=False)
    ax_d.text(-7.3, 0.10, "Return\nflow", color=hs.WINE, fontsize=7.4, ha="center", va="center")
    ax_d.set(
        xlabel=r"Period-averaged drift $10^3 u_L/\sqrt{gd}$",
        title=r"(f)   Mean drift $u_L(z)$ and P2 current $\bar{u}_1$",
    )
    ax_d.title.set_fontsize(8.5)

    fig.text(
        0.52, 0.015,
        r"Navy arrows indicate forward flow ($u \geqslant 0$), wine arrows backward flow ($u < 0$). "
        rf"In P2, $10^3\bar{{u}}_1 = {1000.0 * meta['P2']['U1']:.2f}$ (dotted line).",
        ha="center", fontsize=7.7, color=hs.SLATE,
    )
    out(fig, "anim-tut-fourier-currents")


def draw_fourier_gif():
    surfs, meta, arrows, probes, drifts, tracers = load_fourier()
    handles = [
        keyline(0, r"P1: open channel ($\bar{u}_1 = 0$)", marker=True),
        keyline(1, r"P2: closed tank ($\bar{u}_2 = 0$)", marker=True),
        Patch(facecolor=hs.SAND, edgecolor=hs.SLATE, lw=0.5, label="Return flow ($u < 0$)"),
    ]
    images, delays = [], []
    pause_frames = {1, 10, 19, 28}

    for f in range(1, 37):
        t = float(surfs[("P1", f)][0]["t"])
        fig = plt.figure(figsize=(6.4, 3.2), dpi=160, facecolor=hs.PAPER)

        # Left top: P1 propagating tank
        ax_p1 = fig.add_axes([0.088, 0.536, 0.505, 0.232], facecolor=hs.PAPER)
        plot_tank_panel(
            ax_p1, surfs[("P1", f)], arrows[("P1", f)],
            case="P1", tracer_paths=tracers, frame_idx=f, arrow_scale=0.44,
        )
        ax_p1.tick_params(labelbottom=False)
        ax_p1.set_ylabel("$z/d$")
        ax_p1.set_title(r"P1: open channel ($\bar{u}_1 = 0$, $\bar{u}_2 > 0$)", fontsize=8.4)

        # Left bottom: P2 propagating tank
        ax_p2 = fig.add_axes([0.088, 0.208, 0.505, 0.232], facecolor=hs.PAPER)
        plot_tank_panel(
            ax_p2, surfs[("P2", f)], arrows[("P2", f)],
            case="P2", tracer_paths=tracers, frame_idx=f, arrow_scale=0.44,
        )
        ax_p2.set(xlabel="$x/d$", ylabel="$z/d$")
        ax_p2.set_title(r"P2: closed tank ($\bar{u}_1 < 0$, $\bar{u}_2 = 0$)", fontsize=8.4)

        # Right top: live velocity profile u(0, z, t) at x = 0
        ax_vel = fig.add_axes([0.722, 0.556, 0.252, 0.212], facecolor=hs.PAPER)
        ax_vel.axvspan(-0.16, 0.0, color=hs.SAND, zorder=-2)
        ax_vel.axvline(0.0, color=hs.SLATE, lw=0.65)
        for i, cid in enumerate(("P1", "P2")):
            pr = probes[(cid, f)]
            ax_vel.plot(col(pr, "u"), col(pr, "z"), color=hs.SERIES[i], ls=hs.DASHES[i], lw=1.35)
        ax_vel.set(
            xlim=(-0.16, 0.24), ylim=(-1.04, 0.28),
            xticks=[-0.1, 0.0, 0.1, 0.2], yticks=[-1.0, -0.5, 0.0],
            title=r"$u(0,z,t)/\sqrt{gd}$",
        )
        ax_vel.title.set_fontsize(8.4)
        hs.grid(ax_vel)

        # Right bottom: period-averaged Lagrangian drift u_L(z) + bed return flow
        ax_dr = fig.add_axes([0.722, 0.208, 0.252, 0.212], facecolor=hs.PAPER)
        plot_drift_profile(ax_dr, drifts, meta, show_ylabel=False)
        ax_dr.set_title("Mean drift $u_L(z)$", fontsize=8.4)
        ax_dr.set_xlabel(r"$10^3 u_L/\sqrt{gd}$", labelpad=2)

        fig.text(
            0.50, 0.946,
            r"Fixed period $\tau = 10$: open channel (P1) vs closed tank (P2)",
            color=hs.NAVY, fontsize=10.5, ha="center", va="center",
        )
        legend(fig, handles, y=0.892, x=0.50, ncol=3, columnspacing=1.0)

        p1_u2 = 1000.0 * meta["P1"]["U2"]
        p2_u1 = 1000.0 * meta["P2"]["U1"]
        fig.text(0.115, 0.024, rf"$t/\tau = {t / 10.0:.2f}$", ha="center", va="bottom", fontsize=7.9)
        fig.text(
            0.405, 0.024,
            rf"P1: $\lambda/d = {meta['P1']['lambda']:.2f}$, $10^3\bar{{u}}_2 = +{p1_u2:.2f}$",
            ha="center", va="bottom", fontsize=7.9, color=hs.NAVY,
        )
        fig.text(
            0.785, 0.024,
            rf"P2: $\lambda/d = {meta['P2']['lambda']:.2f}$, $10^3\bar{{u}}_1 = {p2_u1:.2f}$",
            ha="center", va="bottom", fontsize=7.9, color=hs.WINE,
        )

        key_frame = f"anim-tut-fourier-currents frame {f}"
        hs.check_layout(fig, key_frame)
        check_edges(fig, key_frame, fixed=True)
        rgba = np.asarray(fig.canvas.buffer_rgba())
        images.append(Image.fromarray(rgba).convert("RGB"))
        delays.append(550 if f in pause_frames else 110)
        plt.close(fig)

    save_gif("anim-tut-fourier-currents", images, delays)


# =============================================================================
# 3. Tutorial 3: Stokes vs Cnoidal sweep across SU = 1/2 (lambda/d in [2, 100])
# =============================================================================

def load_asymptotics():
    frames = {}
    summary = []
    for r in data("tut_asymptotics_anim"):
        f = int(r["frame"])
        frames.setdefault(f, []).append(r)
    assert len(frames) == 36
    for f in range(1, 37):
        r0 = frames[f][0]
        summary.append({
            "frame": f,
            "lambda_d": float(r0["lambda_d"]),
            "SU": float(r0["SU"]),
            "c_euler": float(r0["c_euler"]),
            "ec_stokes": float(r0["err_c_stokes"]) if r0["err_c_stokes"] != "" else np.nan,
            "ec_cnoidal": float(r0["err_c_cnoidal"]) if r0["err_c_cnoidal"] != "" else np.nan,
            "ea_stokes": float(r0["err_a_stokes"]) if r0["err_a_stokes"] != "" else np.nan,
            "ea_cnoidal": float(r0["err_a_cnoidal"]) if r0["err_a_cnoidal"] != "" else np.nan,
        })
    return frames, summary


def plot_asymp_profile(ax, rows):
    xn = col(rows, "x_norm")
    ee = col(rows, "eta_euler")
    es = col(rows, "eta_stokes")
    ec = col(rows, "eta_cnoidal")

    ax.fill_between(xn, -0.24, ee, color=hs.TEAL, alpha=0.085)
    ax.axhline(0.0, color=hs.SLATE, ls=hs.DASHES[3], lw=0.6)
    ax.plot(xn, ee, color=hs.NAVY, ls=hs.DASHES[0], lw=1.5)
    if np.all(np.isfinite(es)):
        ax.plot(
            xn, es, color=hs.WINE, ls=hs.DASHES[1], lw=1.3,
            marker=hs.MARKERS[1], markevery=(10, 28), ms=2.6, mfc=hs.PAPER, mew=0.75,
        )
    if np.all(np.isfinite(ec)):
        ax.plot(
            xn, ec, color=hs.TEAL, ls=hs.DASHES[2], lw=1.3,
            marker=hs.MARKERS[2], markevery=(24, 28), ms=2.8, mfc=hs.PAPER, mew=0.75,
        )
    ax.set(
        xlim=(-0.50, 0.50), ylim=(-0.22, 0.34),
        xticks=[-0.5, -0.25, 0.0, 0.25, 0.5],
        yticks=[-0.2, -0.1, 0.0, 0.1, 0.2, 0.3],
    )
    hs.grid(ax)


def plot_asymp_errors(ax, summary, kind, *, highlight_frames=None, live_frame=None):
    lams = np.array([s["lambda_d"] for s in summary])
    y_st = np.array([s["ec_stokes" if kind == "speed" else "ea_stokes"] for s in summary])
    y_cn = np.array([s["ec_cnoidal" if kind == "speed" else "ea_cnoidal"] for s in summary])

    lam_star = 4.0 * np.pi
    ax.axvspan(lam_star, 120.0, color=hs.SAND, zorder=-2)
    ax.axvline(lam_star, color=hs.OCHRE, ls=hs.DASHES[3], lw=0.95)

    ms = np.isfinite(y_st) & (y_st > 0)
    mc = np.isfinite(y_cn) & (y_cn > 0)
    ax.plot(
        lams[ms], y_st[ms], color=hs.WINE, ls=hs.DASHES[1], lw=1.25,
        marker=hs.MARKERS[1], markevery=4, ms=2.5, mfc=hs.PAPER, mew=0.75,
    )
    ax.plot(
        lams[mc], y_cn[mc], color=hs.TEAL, ls=hs.DASHES[2], lw=1.25,
        marker=hs.MARKERS[2], markevery=4, ms=2.7, mfc=hs.PAPER, mew=0.75,
    )

    if highlight_frames is not None:
        for f in highlight_frames:
            s = summary[f - 1]
            lam = s["lambda_d"]
            vs = s["ec_stokes" if kind == "speed" else "ea_stokes"]
            vc = s["ec_cnoidal" if kind == "speed" else "ea_cnoidal"]
            if np.isfinite(vs) and vs > 0:
                ax.plot(lam, vs, "s", ms=4.2, color=hs.WINE, mfc=hs.WINE, mec=hs.PAPER, mew=0.6, zorder=5)
            if np.isfinite(vc) and vc > 0:
                ax.plot(lam, vc, "^", ms=4.5, color=hs.TEAL, mfc=hs.TEAL, mec=hs.PAPER, mew=0.6, zorder=5)

    if live_frame is not None:
        s = summary[live_frame - 1]
        lam = s["lambda_d"]
        ax.axvline(lam, color=hs.NAVY, ls="-", lw=0.6, alpha=0.45)
        vs = s["ec_stokes" if kind == "speed" else "ea_stokes"]
        vc = s["ec_cnoidal" if kind == "speed" else "ea_cnoidal"]
        if np.isfinite(vs) and vs > 0:
            ax.plot(lam, vs, "s", ms=5.0, color=hs.WINE, mfc=hs.WINE, mec=hs.PAPER, mew=0.75, zorder=6)
        if np.isfinite(vc) and vc > 0:
            ax.plot(lam, vc, "^", ms=5.2, color=hs.TEAL, mfc=hs.TEAL, mec=hs.PAPER, mew=0.75, zorder=6)

    logaxis(ax, "x", [2.0, 5.0, lam_star, 30.0, 100.0], ["2", "5", r"$4\pi$", "30", "100"])
    if kind == "speed":
        logaxis(ax, "y", [1e-7, 1e-5, 1e-3, 1e-1])
        ax.set(xlim=(1.75, 118.0), ylim=(4e-8, 3.5))
    else:
        logaxis(ax, "y", [1e-5, 1e-3, 1e-1, 10.0])
        ax.set(xlim=(1.75, 118.0), ylim=(5e-6, 15.0))
    hs.grid(ax)


def fmt_su(su):
    if su < 0.1:
        return f"{su:.3f}"
    if su < 10.0:
        return f"{su:.2f}"
    return f"{su:.1f}"


def draw_asymptotics_montage():
    frames, summary = load_asymptotics()
    # Select 4 informative key frames:
    #   (a) frame 6  (lambda/d ~ 3.4, cnoidal speed breaks down ~55%, Stokes accurate)
    #   (b) frame 18 (lambda/d = 4*pi, exact SU = 1/2 boundary)
    #   (c) frame 22 (lambda/d ~ 20, Stokes profile breaks down visibly, cnoidal exact)
    #   (d) frame 36 (lambda/d = 100, solitary-like cnoidal wave, Stokes outside domain)
    key_frames = [6, 18, 22, 36]
    panel_tags = ["(a)", "(b)", "(c)", "(d)"]
    fig = canvas(5.45)

    handles = [
        keyline(0, "Exact Euler"),
        keyline(1, "5th-order Stokes", marker=True),
        keyline(2, "5th-order cnoidal", marker=True),
        keyline(3, r"$SU = 1/2$ ($\lambda/d = 4\pi$)"),
    ]
    legend(fig, handles, y=0.990, ncol=4, columnspacing=0.95, handlelength=1.7)

    coords = [
        (0.100, 0.725),
        (0.575, 0.725),
        (0.100, 0.480),
        (0.575, 0.480),
    ]
    for idx, (f, (x0, y0)) in enumerate(zip(key_frames, coords)):
        s = summary[f - 1]
        ax = fig.add_axes([x0, y0, 0.400, 0.180])
        plot_asymp_profile(ax, frames[f])
        ax.set_title(
            rf"{panel_tags[idx]}   $\lambda/d = {s['lambda_d']:.2f}$, $SU = {fmt_su(s['SU'])}$",
            fontsize=8.5,
        )
        if idx % 2 == 0:
            ax.set_ylabel(r"$\eta/d$")
        else:
            ax.tick_params(labelleft=False)
        if idx < 2:
            ax.tick_params(labelbottom=False)
        else:
            ax.set_xlabel(r"$x/\lambda$")

    # Bottom row: speed error and crest error across the full sweep
    ax_ec = fig.add_axes([0.100, 0.125, 0.390, 0.215])
    plot_asymp_errors(ax_ec, summary, "speed", highlight_frames=key_frames)
    ax_ec.set(
        xlabel=r"Wavelength $\lambda/d$",
        ylabel=r"$|c/c_E - 1|$",
        title="(e)   Relative speed error",
    )
    ax_ec.title.set_fontsize(8.5)

    ax_ea = fig.add_axes([0.585, 0.125, 0.390, 0.215])
    plot_asymp_errors(ax_ea, summary, "crest", highlight_frames=key_frames)
    ax_ea.set(
        xlabel=r"Wavelength $\lambda/d$",
        ylabel=r"$|a/a_E - 1|$",
        title="(f)   Relative crest error",
    )
    ax_ea.title.set_fontsize(8.5)

    fig.text(
        0.52, 0.015,
        r"Fixed height $H_w/d = 0.25$. Shaded region marks $SU \geqslant 1/2$ "
        "(cnoidal side); filled symbols mark panels (a) to (d).",
        ha="center", fontsize=7.8, color=hs.SLATE,
    )
    out(fig, "anim-tut-stokes-cnoidal")


def draw_asymptotics_gif():
    frames, summary = load_asymptotics()
    handles = [
        keyline(0, "Exact Euler"),
        keyline(1, "5th-order Stokes", marker=True),
        keyline(2, "5th-order cnoidal", marker=True),
        keyline(3, "$SU = 1/2$"),
    ]
    pause_frames = {1, 6, 18, 22, 36}
    images, delays = [], []

    for f in range(1, 37):
        s = summary[f - 1]
        lam = s["lambda_d"]
        su = s["SU"]
        ec_s, ec_c = s["ec_stokes"], s["ec_cnoidal"]
        ea_s, ea_c = s["ea_stokes"], s["ea_cnoidal"]

        fig = plt.figure(figsize=(6.4, 3.2), dpi=160, facecolor=hs.PAPER)

        # Left: surface profile comparison
        ax_p = fig.add_axes([0.095, 0.208, 0.480, 0.552], facecolor=hs.PAPER)
        plot_asymp_profile(ax_p, frames[f])
        ax_p.set(
            xlabel=r"$x/\lambda$",
            ylabel=r"$\eta/d$",
            title=r"Surface profile ($H_w/d = 0.25$)",
        )
        ax_p.title.set_fontsize(8.8)

        # Right top: relative speed error
        ax_ec = fig.add_axes([0.715, 0.540, 0.258, 0.220], facecolor=hs.PAPER)
        plot_asymp_errors(ax_ec, summary, "speed", live_frame=f)
        ax_ec.tick_params(labelbottom=False)
        ax_ec.set(ylabel=r"$|\Delta c|/c_E$", title="Relative speed error")
        ax_ec.title.set_fontsize(8.5)

        # Right bottom: relative crest error
        ax_ea = fig.add_axes([0.715, 0.208, 0.258, 0.220], facecolor=hs.PAPER)
        plot_asymp_errors(ax_ea, summary, "crest", live_frame=f)
        ax_ea.set(
            xlabel=r"Wavelength $\lambda/d$",
            ylabel=r"$|\Delta a|/a_E$",
            title="Relative crest error",
        )
        ax_ea.title.set_fontsize(8.5)

        if f == 18:
            banner = r"Stokes–Ursell boundary ($SU = 1/2$, $\lambda/d = 4\pi$)"
        elif f < 18:
            if not np.isfinite(ec_c):
                banner = r"Stokes regime ($SU \leqslant 1/2$): cnoidal outside domain"
            elif ec_c > 0.05:
                banner = r"Stokes regime ($SU \leqslant 1/2$): cnoidal speed breakdown"
            else:
                banner = r"Stokes regime ($SU \leqslant 1/2$)"
        else:
            if np.isfinite(ea_s):
                banner = r"Cnoidal regime ($SU \geqslant 1/2$): Stokes breakdown"
            else:
                banner = r"Cnoidal regime ($SU \geqslant 1/2$): Stokes outside domain"

        fig.text(0.50, 0.946, banner, color=hs.NAVY, fontsize=10.4, ha="center", va="center")
        legend(fig, handles, y=0.892, x=0.50, ncol=4, columnspacing=0.95, handlelength=1.6)

        st_txt = (
            rf"Stokes: $|\Delta a|/a_E = {fmt_sci_tex(ea_s)}$"
            if np.isfinite(ea_s) else "Stokes: outside domain"
        )
        cn_txt = (
            rf"Cnoidal: $|\Delta c|/c_E = {fmt_sci_tex(ec_c)}$"
            if np.isfinite(ec_c) else "Cnoidal: outside domain"
        )
        fig.text(0.115, 0.026, rf"$\lambda/d = {lam:.2f}$", ha="center", va="bottom", fontsize=8.0)
        fig.text(0.285, 0.026, rf"$SU = {fmt_su(su)}$", ha="center", va="bottom", fontsize=8.0)
        fig.text(0.555, 0.026, st_txt, ha="center", va="bottom", fontsize=8.0, color=hs.WINE)
        fig.text(0.845, 0.026, cn_txt, ha="center", va="bottom", fontsize=8.0, color=hs.TEAL)

        key_frame = f"anim-tut-stokes-cnoidal frame {f}"
        hs.check_layout(fig, key_frame)
        check_edges(fig, key_frame, fixed=True)
        rgba = np.asarray(fig.canvas.buffer_rgba())
        images.append(Image.fromarray(rgba).convert("RGB"))
        delays.append(1100 if f in pause_frames else 160 if 17 <= f <= 24 else 120)
        plt.close(fig)

    save_gif("anim-tut-stokes-cnoidal", images, delays)


def main():
    draw_ssgw_montage()
    draw_ssgw_gif()
    draw_fourier_montage()
    draw_fourier_gif()
    draw_asymptotics_montage()
    draw_asymptotics_gif()


if __name__ == "__main__":
    main()
