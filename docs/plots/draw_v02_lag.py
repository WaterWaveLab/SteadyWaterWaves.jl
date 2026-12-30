# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Render the Lagrangian accuracy figure and Tutorial 7 from measured CSVs."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import style as hs
from draw_tut_v1 import (GIF_COMMENT, canvas, check_edges, col, data, keyline,
                         legend, logaxis, save_gif)
from matplotlib.lines import Line2D
from PIL import Image
from style import DOCS, plt

ACCURACY = "lagrangian-gerstner-accuracy"
ORBITS = "anim-lagrangian-orbits"
MODELS = ("Gerstner", "Clamond")
LEVELS = (0.0, -0.5, -1.2)


def save_svg(fig, key, description):
    assert fig.get_figwidth() == hs.WIDTH
    check_edges(fig, key)
    hs.save(fig, key, description)  # Both hs.check_layout and hs.validate run here.
    print(key + ".svg", flush=True)


def accuracy():
    rows = data("lagrangian_gerstner")
    surface = [r for r in rows if r["kind"] == "surface"]
    errors = [r for r in rows if r["kind"] == "errors"]
    fig = canvas(5.88)
    ax = fig.add_axes([0.099, 0.609, 0.373, 0.282])
    ax.set_title(r"(a)   Finite depth, $kd = \pi/4$", loc="left")
    x = col(surface, "kx") / np.pi
    curves = [("euler_d", "Euler"), ("printed_d", "Printed"), ("corrected_d", "Corrected")]
    for i, (field, _) in enumerate(curves):
        ax.plot(x, col(surface, field), color=hs.SERIES[i], ls=hs.DASHES[i],
                lw=1.4 if not i else 1.15, marker="^" if i == 2 else None,
                markevery=(7, 29), ms=3, mfc=hs.PAPER, mew=0.8)
    ax.set(xlim=(-0.025, 1.025), ylim=(-0.23, 0.37), yticks=[-0.2, 0, 0.2],
           xticks=[0, 0.5, 1], xlabel=r"Position $kx/\pi$", ylabel=r"Elevation $\eta/d$")
    legend(fig, [keyline(i, name, marker=i == 2) for i, (_, name) in enumerate(curves)],
           x=0.265, y=0.991, columnspacing=0.8, handlelength=1.6)

    ax = fig.add_axes([0.607, 0.609, 0.366, 0.282])
    ax.set_title("(b)   Deep water", loc="left")
    s = col(errors, "epsilon")
    assert s[0] == 0.05 and s[-1] == 0.38
    for i, method in enumerate(("C7", "B5", "S5")):
        for field, ls in (("c", "-"), ("a", hs.DASHES[1])):
            ax.plot(s, col(errors, field + method), color=hs.SERIES[i], ls=ls, lw=1.1,
                    marker=hs.MARKERS[i], markevery=(i + 1, 6), ms=3, mew=0.75, mfc=hs.PAPER)
    logaxis(ax, "y", [1e-11, 1e-8, 1e-5, 1e-2])
    hs.grid(ax)
    ax.set(xlim=(0.039, 0.392), ylim=(4e-12, 0.056), xticks=[0.05, 0.15, 0.25, 0.35],
           xlabel=r"Steepness $\epsilon$", ylabel="Absolute relative error")
    names = ["Clamond 7", "Buldakov 5", "Stokes 5"]
    legend(fig, [keyline(i, n, marker=True, ls="-") for i, n in enumerate(names)],
           x=0.760, y=0.991, columnspacing=0.7, handlelength=1.35)
    legend(fig, [Line2D([], [], color=hs.SLATE, ls=hs.DASHES[i], label=n)
                 for i, n in enumerate(("Speed", "Crest"))], x=0.858, y=0.942)

    ax = fig.add_axes([0.099, 0.080, 0.874, 0.423])
    ax.set_title("(c)   Exact Gerstner waves", loc="left")
    for i, ε in enumerate((0.2, 0.5, 0.9)):
        profile = [r for r in rows if r["kind"] == "gerstner" and float(r["epsilon"]) == ε]
        ax.plot(col(profile, "kx"), col(profile, "kz"), color=hs.SERIES[i], ls=hs.DASHES[i])
        x, z = col(profile, "orbit_kx"), col(profile, "orbit_kz")
        ax.plot(x, z, color=hs.SERIES[i], lw=1.1)
        ax.plot(x[0], z[0], marker=hs.MARKERS[i], ms=3.2, color=hs.SERIES[i], mfc=hs.PAPER)
    ax.set(xlim=(-3.27, 3.27), ylim=(-1.52, 1.46), xticks=range(-3, 4), yticks=[-1, 0, 1],
           xlabel="$kx$", ylabel="$kz$", aspect="equal")
    legend(fig, [keyline(i, rf"$\epsilon = {s}$", marker=True)
                 for i, s in enumerate((0.2, 0.5, 0.9))], x=0.73, y=0.545)
    save_svg(fig, ACCURACY,
             "The printed finite-depth surface gives height 0.52539 times depth. "
             "The correction restores 0.4. Deep-water speed (solid) and crest (dashed) "
             "errors are relative to the conformal wave. Below three Gerstner profiles, "
             "circles at material depth k beta = minus 1.25 increase in radius from left "
             "to right with steepness 0.2, 0.5 and 0.9. Markers give initial positions.")


def tracks():
    rows = data("anim_lagrangian_orbits")
    paths = {}
    for model in MODELS:
        for b in LEVELS:
            trail = [r for r in rows if r["model"] == model and float(r["kbeta"]) == b]
            ids = col(trail, "frame")
            ends = np.flatnonzero(ids)
            assert np.array_equal(ids[ends], np.arange(1, 37))
            x, z = col(trail, "kx"), col(trail, "kz")
            s, d = col(trail, "passages"), col(trail, "kdrift")
            assert np.allclose(s[ends[[0, 17, 35]]], [0, 1, 2])
            assert np.allclose(x[ends[[17, 35]]] - x[0], d[ends[[17, 35]]], atol=1e-13, rtol=0)
            paths[model, b] = (x, z, s, d, ends)
    return paths


def level_key(fig, y):
    legend(fig, [keyline(i, rf"$k\beta = {b:g}$", marker=True)
                 for i, b in enumerate(LEVELS)], y=y)


def path_panel(ax, paths, model, frame, *, drift=False):
    if drift:
        ax.axvline(1.0, color=hs.MIST, lw=0.75)
    else:
        ax.axvline(0.0, color=hs.MIST, lw=0.75)
    for i, b in enumerate(LEVELS):
        x, z, s, d, ends = paths[model, b]
        end = ends[frame - 1]
        u, v = (s, d) if drift else (x, z)
        if drift and model == "Gerstner" and i:
            continue  # All three mean displacements coincide exactly.
        last = min(end, ends[17]) if not drift and model == "Gerstner" else end
        ax.plot(u[:last+1], v[:last+1], color=hs.SERIES[i], lw=1.3, ls=hs.DASHES[i])
        ax.plot(u[0], v[0], marker=hs.MARKERS[i], mfc=hs.PAPER, mec=hs.SLATE, ms=3.8, mew=0.8)
        ax.plot(u[end], v[end], marker=hs.MARKERS[i], mfc=hs.SERIES[i], mec=hs.PAPER,
                ms=5.0, mew=0.65, zorder=4)
    if drift:
        ax.set(xlim=(-0.04, 2.05), ylim=(-0.22, 2.05), yticks=[0, 1, 2],
               xticks=[0, 1, 2], xlabel=r"Passages $t/T_p$")
    else:
        ax.set(xlim=(-0.66, 2.39), ylim=(-1.48, 0.56), xticks=[-0.5, 0, 1, 2],
               yticks=[-1, -0.5, 0, 0.5], aspect="equal")
    if model == "Gerstner":
        ax.set_ylabel(r"Drift $k u_D t$" if drift else "$kz$")
    else:
        ax.tick_params(labelleft=False)


def montage(paths):
    fig = canvas(5.87)
    level_key(fig, 0.998)
    for j, model in enumerate(MODELS):
        left = (0.10, 0.56)[j]
        for i, frame in enumerate((18, 36)):
            ax = fig.add_axes([left, (0.628, 0.298)[i], 0.412, 0.285])
            path_panel(ax, paths, model, frame)
            label = "abcd"[2*i+j]
            ax.set_title(rf"({label})   {model} at $t/T_p = {i+1}$", loc="left")
            if i == 0:
                ax.tick_params(labelbottom=False)
            else:
                ax.set_xlabel("$kx$", labelpad=1)
        ax = fig.add_axes([left, 0.080, 0.412, 0.098])
        path_panel(ax, paths, model, 36, drift=True)
        ax.set_title([r"(e)   All three drifts vanish", r"(f)   Drift grows fastest at the surface"][j],
                     loc="left", fontsize=8.7)
    save_svg(fig, ORBITS,
             "At steepness 0.35, each particle is shown after one and two of its own "
             "passage periods. Gerstner particles return to their starting points. "
             "Clamond particles advance by 1.797, 0.439 and 0.096 in dimensionless "
             "distance after two passages at material levels 0, minus 0.5 and minus 1.2. "
             "The lower panels show accumulated mean drift.")


def animation(paths):
    images, delays = [], []
    _, _, s, _, ends = paths["Clamond", 0.0]
    for frame, end in enumerate(ends, 1):
        fig = plt.figure(figsize=(6.4, 3.2), dpi=160, facecolor=hs.PAPER)
        fig.text(0.5, 0.95, rf"Particle paths at $\epsilon=0.35$     ·     "
                 rf"Passages $t/T_p = {s[end]:.2f}$", ha="center", va="center",
                 color=hs.NAVY, fontsize=10.5)
        level_key(fig, 0.902)
        for j, model in enumerate(MODELS):
            left = (0.106, 0.56)[j]
            ax = fig.add_axes([left, 0.375, 0.41, 0.39], facecolor=hs.PAPER)
            path_panel(ax, paths, model, frame)
            ax.set_title(["Gerstner circles", "Clamond paths, order seven"][j])
            ax.set_xlabel("$kx$", labelpad=1.5)
            ax = fig.add_axes([left, 0.137, 0.41, 0.103], facecolor=hs.PAPER)
            path_panel(ax, paths, model, frame, drift=True)
            ax.set_xlabel(r"Passages $t/T_p$", labelpad=2)
        key = f"{ORBITS} frame {frame}"
        hs.check_layout(fig, key)
        check_edges(fig, key, fixed=True)
        images.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())).convert("RGB"))
        delays.append(950 if frame in (1, 18, 36) else 120 if frame < 18 else 110)
        plt.close(fig)
    save_gif(ORBITS, images, delays)
    with Image.open(DOCS / "figures" / (ORBITS + ".gif")) as gif:
        assert gif.info["comment"] == GIF_COMMENT


if __name__ == "__main__":
    accuracy()
    particle_paths = tracks()
    montage(particle_paths)
    animation(particle_paths)
