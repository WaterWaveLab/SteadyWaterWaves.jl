# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Draw the SteadyWaterWaves manual and website from the same measured waves."""
import csv
import json
import shutil
import subprocess
from functools import lru_cache
from pathlib import Path

import numpy as np
import style as hs
from matplotlib import font_manager, tri
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, NullLocator
from PIL import Image
from style import DOCS, plt


DESCRIPTIONS = {
    "geometry-datum": "The still-water level separates the crest height from the trough depth. Matching dots on the free surface and the top of the strip show how the conformal grid resolves the crest.",
    "regime-map": "The limiting wave bounds a map of relative phase-speed errors. Fifth-order Stokes theory occupies the short-wave side and cnoidal theory the long-wave side, with reference waves marked on both sides.",
    "ssgw-convergence": "Cosine coefficients decay at different rates for four waves. Increasing arithmetic precision reduces the Bernoulli defect beyond the resolution of the 35-digit speed reference.",
    "turning-points": "Energy and impulse attain their first maxima together before either speed peaks. Enlargements of the subsequent minima show the same sequence at three depths.",
    "mobius-crest": "Near a rounded crest approaching the 120 degree corner, Möbius clustering places more nodes near the tip and restores rapid decay of the cosine coefficients.",
    "fourier-currents": "Closing the tank shortens the wavelength at fixed period. An opposing current allows two wavenumbers below the blocking frequency and none above it.",
    "stokes-cnoidal-accuracy": "Measured speed and crest errors show how five successive orders approach the Euler waves in deep and intermediate water and in the long-wave regime.",
    "subsurface-kinematics": "The steep M55 wave concentrates velocity near the crest. Streamlines, laboratory velocity, dynamic pressure and three crest-line fields share the same vertical datum.",
    "stokes-drift-frames": "The Stokes drift stays positive while the laboratory mean reverses near the bed of a closed tank. Particle paths span two passage periods.",
    "literature-corrections": "The drift series needs higher powers of the elliptic ratio. A bed mean square stays positive with current, and changing the expansion amplitude reconciles the two quartic speed coefficients.",
    "anim-wave-steepening": "The deep-water wave steepens through the energy maximum and then the speed maximum. Each marked state uses the computed surface and streamlines of that same wave.",
}

# TeX often provides Libertinus in a tree outside the system font cache.
if shutil.which("kpsewhich"):
    path = subprocess.run(["kpsewhich", "LibertinusSerif-Regular.otf"],
                          capture_output=True, text=True, check=False).stdout.strip()
    if Path(path).is_file():
        font_manager.fontManager.addfont(path)
hs.mpl.rcParams["font.serif"] = ["Libertinus Serif", *hs.mpl.rcParams["font.serif"]]
hs.mpl.rcParams["axes.formatter.useoffset"] = False


@lru_cache(None)
def data(name):
    with (DOCS / "data" / (name + ".csv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def select(name, **filters):
    return [r for r in data(name) if all(r[k] == str(v) for k, v in filters.items())]


def col(rows, name):
    return np.array([float(row[name]) for row in rows])


def values(row, *names):
    return [float(row[name]) for name in names]


def sci(x):
    return format(float(x), ".2e")


def build_numbers():
    result = {}

    def scalar(key, x, digits=8):
        assert key not in result
        result[key] = {"value": sci(x) if digits is None else float(x),
                       "digits": 3 if digits is None else digits}

    def table(key, header, digits, rows):
        assert key not in result and rows and all(len(r) == len(header) == len(digits) for r in rows)
        result[key] = {"header": header, "digits": digits, "rows": rows}

    cases = []
    for r in data("benchmarks"):
        tag = r["case"].lower()
        for key, field in (("Speed", "c"), ("Crest", "crest"), ("Steepness", "s"),
                           ("Impulse", "I"), ("Energy", "E"), ("Ce", "ce"), ("Cs", "cs")):
            scalar(tag + key, r[field])
        kd = "∞" if r["kd"] == "deep" else float(r["kd"])
        cases.append([r["case"], kd, *values(r, "s", "c", "crest", "I", "E")])
    table("benchmarkTable", ["Case", "kd", "s", "c", "a", "I", "E"], [0, 5, 6, 7, 7, 7, 7], cases)
    scalar("maxBenchmarkSpeedErr", max(col(data("benchmarks"), "speed_error")), None)

    points = []
    labels = {"I_e": ("Impulse", "Iₑ"), "E_e": ("Energy", "Eₑ"), "E_s": ("Es", "Eₛ"),
              "c_e": ("Speed", "cₑ"), "c_s": ("Cs", "cₛ")}
    for d, key in (("deep", "deep"), ("1.0", "kd1"), ("0.5", "kd05")):
        branch = select("branches", kd=d)
        scalar(key + "FinalS", branch[-1]["s"], 9)
        scalar(key + "FinalGap", branch[-1]["gap"], 6)
        for kind in ("maximum", "minimum"):
            for quantity, (name, symbol) in labels.items():
                r, = select("turning_points", kd=d, quantity=quantity, kind=kind)
                tag = key + kind[:3].title() + name
                scalar(tag + "S", r["s"], 9)
                scalar(tag + "Value", r["value"], 9)
                if d != "deep" or quantity not in ("E_s", "c_s"):
                    points.append(["∞" if d == "deep" else d, symbol, kind[:3],
                                   *values(r, "s", "gap", "value")])
    table("turningPointsTable", ["kd", "Quantity", "Turn", "s", "Δ", "Value"],
          [0, 0, 0, 9, 8, 9], points)
    fraction = max(col(select("branches", kd="deep"), "deep_fraction"))
    scalar("maxDeepFraction", fraction, 8)
    scalar("maxDeepPercent", 100*fraction, 4)
    scalar("crestClustering", data("crest_nodes")[0]["q"], 4)

    current, drift = [], []
    for r in data("currents"):
        for key, field in (("Kd", "k"), ("Wavelength", "lambda"), ("Current", "U1"),
                           ("U1", "U1"), ("U2", "U2"), ("SurfaceDrift", "surface_D"),
                           ("SurfaceLabDrift", "surface_L"), ("BedDrift", "bed_D"),
                           ("BedLabDrift", "bed_L")):
            scalar(r["case"].lower() + key, r[field])
        current.append([r["case"], *values(r, "k", "lambda", "c", "U1", "U2")])
        drift.append([r["case"], *values(r, "surface_D", "surface_L", "bed_D", "bed_L")])
    table("periodCurrentTable", ["Case", "kd", "λ/d", "c", "ū₁", "ū₂"], [0, 8, 7, 7, 7, 7], current)
    table("driftTable", ["Case", "Surface drift", "Surface lab", "Bed drift", "Bed lab"], [0, 7, 7, 7, 7], drift)
    for tag, field in (("U", "u"), ("Az", "az"), ("Gauge", "gauge")):
        scalar("m55Mid" + tag, data("crest_reference")[0][field])
    scalar("blockingOmega", max(col(data("dispersion"), "omega")), 3)
    for root in ("long", "short"):
        scalar(root + "Root", data("dispersion")[0][root], 3)

    approx = []
    for name in ("C50", "C100"):
        for acc, key in (("false", "Full"), ("true", "Aitken")):
            r, = select("cnoidal_errors", case=name, order=5, aitken=acc)
            scalar(name.lower() + key + "SpeedErr", abs(float(r["dc"])), None)
            scalar(name.lower() + key + "RelativeSpeedErr", r["speed"], None)
            approx.append([name, key, *values(r, "Euler", "c"), sci(r["dc"]), sci(r["crest"])])
    table("asymptoticsTable", ["Case", "Series", "Euler c", "Approx. c", "Δc", "Rel. crest error"],
          [0, 0, 8, 8, 0, 0], approx)
    rates = []
    for kd in ("deep", "1.0"):
        for order in (1, 3, 5):
            samples = select("stokes_errors", kd=kd, order=order)[:5]
            log_s = np.log(col(samples, "s"))
            slopes = [float(np.polyfit(log_s, np.log(col(samples, q)), 1)[0])
                      for q in ("speed", "crest")]
            assert abs(slopes[0]-order-1) < .015 and abs(slopes[1]-order) < .05
            rates.append(["∞" if kd == "deep" else kd, order, *slopes])
    table("stokesRatesTable", ["kd", "Order", "Speed slope", "Crest slope"], [0, 0, 3, 3], rates)
    closures = []
    for r in data("closures"):
        tag = "ultraLong" + ("" if r["method"] == "Series" else r["method"])
        scalar(tag + "LogM1", r["log_m1"], 9)
        scalar(tag + "M1", r["m1"], None)
        closures.append([r["method"], float(r["log_m1"]), sci(r["m1"])])
    table("closureTable", ["Closure", "−log m₁", "m₁"], [0, 9, 0], closures)
    scalar("maxQuarticError", max(col(data("quartic"), "error")), None)
    prec = []
    for r in data("precision"):
        d = {"deep": "∞", "1.0": "1", "1.0e6": "10⁶"}[r["kd"]]
        prec.append([d, r["type"], int(r["bits"]), int(r["nodes"]),
                     sci(r["bernoulli"]), sci(r["speed_error"])])
    table("precisionTable", ["kd", "Type", "Bits", "Nodes", "Bernoulli", "Speed error"],
          [0]*6, prec)
    target = DOCS / "numbers.json"
    payload = json.dumps(result, ensure_ascii=False, allow_nan=False, indent=2) + "\n"
    if not target.exists() or target.read_text(encoding="utf-8") != payload:
        target.write_text(payload, encoding="utf-8")


def canvas(height, **kwargs):
    return plt.figure(figsize=(hs.WIDTH, height), **kwargs)


def check_edges(fig, key, *, fixed=False):
    """Also check each visible spine and the fixed-size animation canvas."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    edges = [spine.get_path().get_extents(spine.get_transform()).padded(.4)
             for ax in fig.axes if ax.axison for spine in ax.spines.values() if spine.get_visible()]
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
    print(key, flush=True)


def keyline(i, label, *, marker=False, **options):
    args = dict(color=hs.SERIES[i], ls=hs.DASHES[i], label=label)
    if marker:
        args.update(marker=hs.MARKERS[i], ms=3.6, mfc=hs.PAPER)
    return Line2D([], [], **(args | options))


def legend(fig, handles, y=1., x=.5, **kwargs):
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(x, y),
               ncol=kwargs.pop("ncol", len(handles)), borderaxespad=0., **kwargs)


def logaxis(ax, axis, ticks, labels=None):
    getattr(ax, "set_" + axis + "scale")("log")
    which = getattr(ax, axis + "axis")
    which.set_minor_locator(NullLocator())
    which.set_major_locator(FixedLocator(ticks))
    if labels is not None:
        getattr(ax, "set_" + axis + "ticklabels")(labels)


def geometry():
    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.48))
    fig.subplots_adjust(wspace=.29, left=.07, right=.99, bottom=.18, top=.85)
    dense, nodes = select("geometry", nodes=384), select("geometry", nodes=24)
    x, z = col(dense, "x"), col(dense, "z")
    crest, trough, h = z.max(), z.min(), float(dense[0]["h"])
    p = np.pi
    for ax, title in ((a, "(a)   Physical plane"), (b, "(b)   Conformal strip")):
        ax.set(xlim=(-3.62, 3.62), ylim=(-1.32, 1.06), title=title)
        ax.axis("off")
    a.fill_between(x, -1, z, color=hs.TEAL, alpha=.085)
    a.plot(x, z, color=hs.NAVY, lw=1.5)
    a.plot([-p, p], [0, 0], color=hs.SLATE, ls=hs.DASHES[1], lw=.8)
    a.plot([-p, p], [-1, -1], color=hs.INK)
    for side in (-p, p):
        a.plot([side]*2, [-1, trough], color=hs.MIST, lw=.75)
    a.text(0, -1.08, r"Bed   $z=-d$", ha="center", va="top")
    a.text(0, -.57, r"Still water   $z=0$", ha="center", va="center")
    a.annotate("", xy=(0, -.01), xytext=(0, -.4),
               arrowprops=dict(arrowstyle="->", lw=.7, color=hs.SLATE))
    a.plot(col(nodes, "x"), col(nodes, "z"), "o", ms=2.8, color=hs.NAVY, mew=.5, mfc=hs.PAPER)

    def dimension(ax, start, end, both=True, color=hs.INK):
        ax.annotate("", xy=end, xytext=start,
                    arrowprops=dict(arrowstyle="<->" if both else "->", color=color,
                                    shrinkA=0, shrinkB=0, lw=.75, mutation_scale=7))
    a.plot([-p, -.05], [crest]*2, lw=.6, ls=hs.DASHES[3], color=hs.SLATE)
    dimension(a, (-p, trough), (-p, crest))
    a.text(-3.30, .1, r"$H_w$", va="center", ha="right")
    dimension(a, (-1.45, 0), (-1.45, crest))
    a.text(-1.66, .2, "$a$", ha="right", va="center")
    a.text(3.27, trough, "$-b$", va="center")
    dimension(a, (.5, .55), (2.8, .55), False, hs.WINE)
    a.text(1.65, .635, r"$c=c_e+\bar{u}_1$", color=hs.WINE, ha="center")
    dimension(a, (-p, .91), (p, .91))
    a.text(0, .79, r"$\lambda$", ha="center", va="top")
    a.text(0, -1.47, r"Wave height   $H_w=a+b$", ha="center")
    b.fill_between([-p, p], -h, 0, color=hs.TEAL, alpha=.085)
    b.plot([-p, p], [-h]*2, color=hs.INK)
    b.plot([-p, p], [0, 0], color=hs.NAVY)
    for j, r in enumerate(nodes):
        θ, u = values(r, "theta", "u")
        b.plot([θ]*2, [-h, 0], lw=.48, color=hs.TEAL, alpha=.7)
        b.plot([u, θ], [.72, .04], lw=.55, color=hs.SLATE, alpha=.65)
    b.plot(col(nodes, "theta"), np.zeros(len(nodes)), "o", ms=2.6, color=hs.NAVY, mew=.55,
           mfc=hs.PAPER)
    b.plot(col(nodes, "u"), np.full(len(nodes), .72), "s", ms=2.1, color=hs.WINE, mew=0)
    b.text(0, .84, r"Uniform angle $u$", ha="center", color=hs.WINE)
    b.text(-3.29, 0, "$0$", va="center", ha="right")
    b.text(-3.29, -h, "$-h$", va="center", ha="right")
    b.text(-3.29, -.5*h, r"$\beta$", va="center", ha="right")
    for θ, label in ((-p, r"$-\pi$"), (0, "$0$"), (p, r"$\pi$")):
        b.text(θ, -1.055, label, ha="center", va="top")
    b.text(0, -1.47, r"Surface angle   $\tan(\theta/2)=q\tan(u/2)$", ha="center")
    out(fig, "geometry-datum")


def regime_map():
    fig = canvas(3.82)
    ax = fig.add_axes([.083, .235, .788, .596])
    levels = np.arange(-10., 0.1, 1)
    for theory in ("Stokes", "Cnoidal"):
        rows = select("atlas", theory=theory)
        x, y = np.log10(col(rows, "lambda")), col(rows, "H")
        mesh = tri.Triangulation(x, y)
        # Do not interpolate across missing rows along the validity boundaries.
        mesh.set_mask(np.ptp(x[mesh.triangles], axis=1) > .06)
        errors = np.clip(np.log10(col(rows, "error")), levels[0], levels[-1])
        contours = ax.tricontourf(mesh, errors, levels, cmap="cavity")
        ax.tricontour(mesh, errors, [-8, -6, -4, -2], colors=hs.SLATE, linewidths=.4)
    bar = fig.colorbar(contours, cax=fig.add_axes([.898, .235, .017, .596]),
                       ticks=levels[::2])
    bar.ax.set_yticklabels([r"$\leqslant 10^{-10}$" if int(v) == -10 else rf"$10^{{{int(v)}}}$" for v in levels[::2]])
    bar.set_label("Relative speed error")
    limits, will, cn = data("limits"), data("williams"), data("cnoidal_limit")
    xx = np.log10(col(limits, "lambda"))
    ax.plot(xx, col(limits, "Hm"), color=hs.NAVY)
    ax.plot(np.log10(col(will, "lambda")), col(will, "Hm"), "o", color=hs.NAVY,
            mfc=hs.PAPER, ms=3, mew=.8)
    ax.plot(xx, col(limits, "SU"), color=hs.WINE, ls=hs.DASHES[1])
    ax.plot(np.log10(col(cn, "lambda")), col(cn, "H"), color=hs.OCHRE, ls=hs.DASHES[2])
    ax.plot([np.log10(2*np.pi/np.sqrt(.6)), xx[-1]], [.6, .6],
            color=hs.PLUM, ls=hs.DASHES[3])
    # D20 lies at the origin in these variables. The closed-tank and
    # zero-current cases have distinct, very close abscissae.
    for i, group in enumerate((("M40", "M55"), ("P1", "P2"), ("C50", "C100"), ("L100",))):
        for case in group:
            r, = select("benchmarks", case=case)
            ax.plot(np.log10(float(r["lambda_d"])), float(r["H_d"]),
                    color=hs.INK, marker=hs.MARKERS[i], ms=4.1, mew=.85, mfc=hs.PAPER)
    # The origin is missing on a logarithmic axis. A linear inset locates
    # D20 as a limit at fixed steepness and is clear of the Euler samples.
    origin = fig.add_axes([.137, .648, .148, .123])
    origin.set(xticks=[], yticks=[], xlim=(0, 1.), ylim=(0, .088))
    d20, = select("benchmarks", case="D20")
    origin.plot([0, 1], [0, float(d20["s"])/np.pi], color=hs.PLUM, ls=hs.DASHES[1])
    origin.plot(*values(d20, "lambda_d", "H_d"), "D", ms=3.4, clip_on=False,
                color=hs.PLUM, zorder=4)
    origin.text(.05, .066, "D20", color=hs.PLUM, va="center")
    origin.text(-.03, -.013, "0", ha="right", va="top", fontsize=7)
    ax.text(np.log10(1.65), .41, "Stokes", ha="center", color=hs.NAVY, fontsize=10.5)
    ax.text(np.log10(38), .49, "Cnoidal", ha="center", color=hs.PAPER, fontsize=10.5)
    ticks = [.6, 1, 2, 5, 10, 20, 50, 100]
    ax.set(xticks=np.log10(ticks), xticklabels=[str(v) for v in ticks],
           xlim=(xx[0], xx[-1]), ylim=(0, .9), yticks=np.arange(0, .9, .2),
           xlabel=r"Wavelength $\lambda/d$", ylabel=r"Height $H_w/d$")
    legend(fig, [keyline(0, "Williams and fit", marker=True), keyline(1, r"$SU=1/2$"),
                 keyline(2, "$m=0.9$", color=hs.OCHRE), keyline(3, "$H_w/d=0.6$", color=hs.PLUM)], y=.989)
    legend(fig, [keyline(i, s, marker=True, ls="none", color=hs.INK) for i, s in
                 enumerate(("M40, M55", "P1, P2", "C50, C100", "L100"))], y=.922, handlelength=.7)
    fig.text(.5, .032, r"In the linear inset, D20 approaches the origin along $H_w/\lambda=0.2/\pi$.",
             ha="center", color=hs.SLATE, fontsize=8)
    out(fig, "regime-map")


def convergence():
    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.95))
    fig.subplots_adjust(left=.085, right=.986, bottom=.27, top=.775, wspace=.36)
    spectra = ("D20", "D40", "M55", "L50")
    for i, name in enumerate(spectra):
        r = select("spectra", case=name)
        j, v = col(r, "j"), col(r, "magnitude")
        # Leave the roundoff plateau out of the decay-rate comparison.
        tail = np.flatnonzero(v > 8e-16)[-1] + 1
        a.plot(j[:tail], v[:tail], ls=hs.DASHES[i], color=hs.SERIES[i], lw=1.15,
               marker=hs.MARKERS[i], markevery=max(1, tail//5), ms=2.8, mfc=hs.PAPER, mew=.8)
    logaxis(a, "y", [1e-15, 1e-10, 1e-5, 1])
    a.set(xlabel="Cosine mode $j$", ylabel=r"Amplitude $|y_j|$", xticks=[0, 100, 200, 300, 400],
          xlim=(-5, 420), ylim=(2e-16, 1.2), title="(a)   Surface spectra")
    legend(fig, [keyline(i, n, marker=True) for i, n in enumerate(spectra)], x=.275, y=.994,
           handlelength=1.3, ncol=2, columnspacing=1.55)
    depths = (("1.0", "$1$"), ("1.0e6", "$10^6$"), ("deep", r"$\infty$"))
    for i, (kd, _) in enumerate(depths):
        r = select("precision", kd=kd)
        for j, field in enumerate(("bernoulli", "speed_error")):
            x = np.arange(4) + (i-1)*.105
            c = hs.SERIES[i]
            b.plot(x, col(r, field), color=c, ls=hs.DASHES[j], marker=hs.MARKERS[i],
                   mfc=hs.PAPER if j else c, ms=3.15, lw=.8, mew=.7)
    logaxis(b, "y", [10.**(-k) for k in range(0, 51, 10)])
    b.set(xticks=np.arange(4), xticklabels=["Float32", "Float64", "Double64", "BigFloat\n192 bits"],
          xlim=(-.37, 3.37), ylim=(1e-54, 1.), ylabel="Absolute defect or error",
          title="(b)   Precision at $s=0.2$")
    legend(fig, [keyline(i, "$kd=$" + label, ls="none", marker=True)
                 for i, (_, label) in enumerate(depths)], x=.795, y=.999, handlelength=.5,
           handletextpad=.3, columnspacing=.75)
    legend(fig, [keyline(i, t, color=hs.INK, marker=True, mfc=(hs.INK, hs.PAPER)[i])
                 for i, t in enumerate(("Bernoulli", "Speed"))], x=.795, y=.919, handlelength=1.5)
    for ax in (a, b):
        hs.grid(ax)
    fig.text(.5, .03, "The speed reference has 35 significant digits.", ha="center", color=hs.SLATE)
    out(fig, "ssgw-convergence")


def turning():
    fig, axes = plt.subplots(3, 2, figsize=(hs.WIDTH, 5.2))
    fig.subplots_adjust(left=.13, right=.98, bottom=.14, top=.86, wspace=.22, hspace=.50)
    style = (("I_e", "I", "$I_e$"), ("E_e", "E", "$E_e$"),
             ("c_e", "ce", "$c_e$"), ("c_s", "cs", "$c_s$"))
    legend(fig, [keyline(i, label, marker=True) for i, (_, _, label) in enumerate(style)])
    depths = (("deep", r"$kd=\infty$"), ("1.0", "$kd=1$"), ("0.5", "$kd=0.5$"))
    bounds = [((.425, .441), (.44210, .44296)),
              ((.299, .315), (.31496, .31568)),
              ((.171, .182), (.18212, .18255))]
    ticks = [([.426, .432, .438], [.4422, .4425, .4428]),
             ([.30, .306, .312], [.3150, .3153, .3156]),
             ([.172, .176, .180], [.1822, .18235, .1825])]
    for j, (d, label) in enumerate(depths):
        waves = select("branches", kd=d)
        for m, kind in enumerate(("maximum", "minimum")):
            ax = axes[j, m]
            for i, (field, q, _) in enumerate(style):
                e, = select("turning_points", kd=d, quantity=field, kind=kind)
                s, q0 = values(e, "s", "value")
                # Insert the corrected turning point into its measured arc.
                t = np.append(col(waves, "s"), s)
                v = np.append(col(waves, q), q0)
                order = np.argsort(t)
                scale = 1e5 if m else 100.
                ax.plot(t[order], (v[order]/q0 - 1)*scale, color=hs.SERIES[i], ls=hs.DASHES[i],
                        lw=1.45 if i % 2 == 0 else 1.)
                ax.plot(s, 0, marker=hs.MARKERS[i], color=hs.SERIES[i],
                        mfc=hs.PAPER if i % 2 == 0 else hs.SERIES[i], mew=.9,
                        ms=5.5 if i % 2 == 0 else 2.5, zorder=5+i)
            ax.set(xlim=bounds[j][m], ylim=(-.55, 4.) if m else (-.31, .043),
                   xticks=ticks[j][m], yticks=[0, 1, 2, 3, 4] if m else [-.3, -.2, -.1, 0])
            if not m:
                ax.set_ylabel(label, labelpad=5)
            if not j:
                ax.set_title(r"Minima    $10^5(\Phi/\Phi_{\min}-1)$" if m
                             else r"Maxima    $10^2(\Phi/\Phi_{\max}-1)$")
            hs.grid(ax)
    fig.text(.54, .058, r"Steepness   $s=kH_w/2$", ha="center")
    fig.text(.54, .013, "Each curve uses its own extremum. The two speeds coincide in deep water.",
             fontsize=8, ha="center", color=hs.SLATE)
    out(fig, "turning-points")


def mobius():
    fig = canvas(2.78)
    a, b = fig.add_axes([.09, .255, .393, .525]), fig.add_axes([.602, .255, .38, .525])
    nodes = data("crest_nodes")
    x = col(nodes, "x_cluster")*1000
    z = col(nodes, "z_cluster")*1000
    for sign in (-1, 1):
        a.plot(sign*x, z-z[0], color=hs.NAVY, lw=1.15)
        a.plot([0, sign*14], [0, -14/np.sqrt(3)], color=hs.OCHRE, ls=hs.DASHES[2], lw=.95)
        # Retain every node. Offset the two rows of ticks below the profile.
        for i, grid in enumerate(("cluster", "uniform")):
            xx = col(nodes, "x_" + grid)*1000
            xx = xx[xx < 14]
            a.vlines(sign*xx, -10.2-i*1.9, -9.05-i*1.9, color=hs.SERIES[i], lw=.36+i*.9)
            a.plot(sign*xx, np.full_like(xx, -9.05-i*1.9), hs.MARKERS[i], ms=.55+2.5*i,
                   color=hs.SERIES[i], mew=.5)
    a.set(xlim=(-14, 14), ylim=(-13.1, 2), xticks=[-10, -5, 0, 5, 10], yticks=[-8, -4, 0],
          xlabel="$10^3 kx$", ylabel=r"$10^3 k(\eta-a)$", title="(a)   Crest and node positions")
    a.set_aspect("equal", adjustable="box")
    r = data("crest_spectra")
    for i, name in enumerate(("cluster", "uniform")):
        # At high mode numbers show the maximum magnitude in each small bin.
        j, c = col(r, "j"), col(r, name)
        ix = np.r_[0:32, [k+np.argmax(c[k:k+16]) for k in range(32, len(c), 16)]]
        b.plot(j[ix], c[ix], color=hs.SERIES[i], ls=hs.DASHES[i],
               marker=hs.MARKERS[i], ms=3.0, markevery=38, mfc=hs.PAPER, mew=.8)
    logaxis(b, "y", [1., 1e-5, 1e-10, 1e-15])
    b.set(xlim=(-50, 3680), ylim=(1e-17, 2.), xticks=[0, 1000, 2000, 3000],
          xlabel="Cosine mode $j$", ylabel=r"Amplitude $|y_j|$", title="(b)   Spectral decay")
    hs.grid(b)
    legend(fig, [keyline(0, r"Möbius $u$", marker=True), keyline(1, r"Uniform $\theta$", marker=True),
                 keyline(2, "120° corner", color=hs.OCHRE)])
    fig.text(.5, .023, "Ticks show all nodes. The spectra show peak amplitudes in groups of 16 modes.",
             ha="center", fontsize=7.9, color=hs.SLATE)
    out(fig, "mobius-crest")


def fourier():
    fig = canvas(3.03)
    a = fig.add_axes([.106, .50, .368, .275])
    residual = fig.add_axes([.106, .225, .368, .19])
    b = fig.add_axes([.608, .225, .369, .55])
    profiles, keys = [], []
    for i, name in enumerate(("P1", "P2")):
        r = select("period_profiles", case=name)
        kd = float(select("currents", case=name)[0]["k"])
        x, y = col(r, "x"), col(r, "eta")
        profiles.append(y)
        a.plot(x, y, color=hs.SERIES[i], ls=hs.DASHES[i], lw=1.35, marker=hs.MARKERS[i],
               ms=3.0, mfc=hs.PAPER, mew=.8, markevery=(22*i+12, 52))
        keys.append(keyline(i, f"{name}   $kd={kd:.5f}$", marker=True))
    a.set(ylabel=r"$\eta/d$", xlim=(-5, 5), xticks=[], yticks=[-.1, 0., .1, .2],
          ylim=(-.13, .23), title=r"(a)   Period fixed at $10\sqrt{d/g}$")
    residual.plot(x, 1000*(profiles[1]-profiles[0]), color=hs.TEAL)
    residual.set(xlim=(-5, 5), xticks=[-4, -2, 0, 2, 4], xlabel="$x/d$",
                 ylabel=r"$10^3\,\Delta\eta/d$", ylim=(-2, -.3), yticks=[-2, -1, -.5])
    r = data("dispersion")
    k, om = col(r, "k"), col(r, "omega")
    left, right, goal = values(r[0], "long", "short", "target")
    km = k[np.argmax(om)]
    b.axhspan(om.max(), 1.26, color=hs.SAND, zorder=-2)
    b.text(6, 1.135, "Blocked", color=hs.WINE, ha="center", va="center")
    b.plot(k, om, color=hs.NAVY)
    b.axhline(goal, ls=hs.DASHES[1], color=hs.WINE, lw=1)
    b.plot([left, right], [goal, goal], ls="none", marker="s", ms=4, mfc=hs.PAPER, color=hs.WINE)
    b.plot(km, om.max(), "D", ms=4.1, color=hs.OCHRE)
    b.vlines([left, right], 0, goal, color=hs.WINE, lw=.7, ls=hs.DASHES[3])
    b.set(xlim=(0., 12.25), ylim=(0, 1.26), ylabel=r"$\omega_{\mathrm{obs}}$",
          xlabel="Wavenumber $k$", xticks=[0, 1, 4, 9, 12], yticks=[0, .25, .5, .75, 1.],
          title=r"(b)   Adverse current $U=-1/4$")
    for ax in (a, residual, b):
        hs.grid(ax)
    legend(fig, keys, x=.277, y=.993, ncol=1)
    legend(fig, [keyline(1, r"Two roots at $\omega=3/4$", marker=True),
                 keyline(3, r"Blocking at $\omega=1$", marker=True, ls="none", mfc=hs.OCHRE)],
           x=.792, y=.993, ncol=1)
    fig.text(.285, .02, "Difference   P2 minus P1", ha="center", color=hs.SLATE, fontsize=8)
    fig.text(.795, .02, r"Deep water   $\omega_{\mathrm{obs}}=\sqrt{k}-k/4$", ha="center",
             color=hs.SLATE, fontsize=8)
    out(fig, "fourier-currents")


def accuracy():
    fig, axes = plt.subplots(2, 2, figsize=(hs.WIDTH, 4.67))
    fig.subplots_adjust(left=.1, bottom=.206, top=.828, right=.978, wspace=.265, hspace=.24)
    legend(fig, [keyline(i, f"Order {i+1}", marker=True) for i in range(5)],
           handlelength=1.6, columnspacing=1.0)
    legend(fig, [keyline(0, "Deep", marker=True, color=hs.INK),
                 keyline(0, "$kd=1$", marker=True, color=hs.INK, mfc=hs.INK)], x=.293, y=.944)
    legend(fig, [keyline(0, "Full", marker=True, color=hs.INK),
                 keyline(0, "Aitken", marker=True, color=hs.INK, mfc=hs.INK, ls="none")],
           x=.784, y=.944)
    axes[0, 0].set_title("(a)   Stokes")
    axes[0, 1].set_title("(b)   Cnoidal at $H_w/d=0.30$")
    for j, quantity in enumerate(("speed", "crest")):
        a, b = axes[j]
        a.set_ylabel("Relative " + quantity + " error")
        for i in range(5):
            for deep, d in enumerate(("1.0", "deep")):
                r = select("stokes_errors", kd=d, order=i+1)
                # Pairs of orders agree for these two observables. Alternate
                # the symbol locations to make both orders visible.
                a.plot(col(r, "s"), col(r, quantity), color=hs.SERIES[i], ls=hs.DASHES[i],
                       lw=.93, marker=hs.MARKERS[i], ms=3, mew=.67,
                       markevery=(i % 2*2, 4), mfc=hs.PAPER if deep else hs.SERIES[i])
            for accelerated in (False, True):
                r = select("cnoidal_errors", order=i+1, H=.3, aitken=str(accelerated).lower())
                if accelerated:
                    r = [row for row in r if row["used"] == "true"]
                    if not r:
                        continue
                    b.plot(col(r, "lambda"), col(r, quantity), color=hs.SERIES[i],
                           ls="none", marker=hs.MARKERS[i], ms=2.45, mew=.55,
                           mfc=hs.SERIES[i])
                else:
                    b.plot(col(r, "lambda"), col(r, quantity), color=hs.SERIES[i],
                           ls=hs.DASHES[i], lw=.95, marker=hs.MARKERS[i], ms=2.9, mew=.68,
                           markevery=(0, 4), mfc=hs.PAPER)
        logaxis(a, "x", [.012, .03, .08, .2], ["0.012", "0.03", "0.08", "0.20"])
        logaxis(b, "x", [15, 50, 100, 300, 1000], ["15", "50", "100", "300", "1000"])
        logaxis(a, "y", [1, 1e-3, 1e-6, 1e-9] if j else [1e-1, 1e-5, 1e-9, 1e-13])
        logaxis(b, "y", [1e-2, 1e-4, 1e-6] if j else [1e-2, 1e-4, 1e-6, 1e-8])
        a.set(xlim=(.011, .28), ylim=(1e-10, 1.6) if j else (4e-14, .25))
        b.set(xlim=(13.5, 1110), ylim=(6e-7, .035) if j else (8e-9, .03))
        if not j:
            a.tick_params(labelbottom=False)
            b.tick_params(labelbottom=False)
        for ax in (a, b):
            hs.grid(ax)
    axes[1, 0].set_xlabel(r"Steepness $s=kH_w/2$")
    axes[1, 1].set_xlabel(r"Wavelength $\lambda/d$")
    fig.text(.5, .081, "Stokes orders 2 and 3 coincide, as do 4 and 5. Speed errors scale as "
             r"$s^2$, $s^4$ and $s^6$.", ha="center", fontsize=8)
    m1 = {r["method"]: float(r["m1"])*1e175 for r in data("closures")}
    fig.text(.5, .028, rf"At $\lambda/d=1000$ the wavelength series gives $m_1={m1['Series']:.2f}"
             rf"\times10^{{-175}}$ and the implicit mean gives $ {m1['Implicit']:.2f}\times10^{{-175}}$.",
             ha="center", fontsize=8, color=hs.SLATE)
    out(fig, "stokes-cnoidal-accuracy")


def fields():
    fig = canvas(4.19)
    a = fig.add_axes([.094, .591, .503, .294])
    b = fig.add_axes([.094, .155, .503, .294])
    c = fig.add_axes([.745, .155, .24, .73])
    rows = data("field")
    shape = len(set(r["i"] for r in rows)), len(set(r["j"] for r in rows))
    x, z, u, w, speed, p = [col(rows, k).reshape(shape) for k in
                            ("x", "z", "u", "w", "speed", "pressure")]
    for ax, plot, levels, ticks, cmap in [(a, speed, np.linspace(0, .6, 25), [0, .2, .4, .6], "cavity"),
                                          (b, p, np.linspace(-.4, .4, 33), [-.4, -.2, 0, .2, .4],
                                           "cavity_diverging")]:
        cs = ax.contourf(x, z, plot, levels=levels, cmap=cmap)
        ax.plot(x[:, -1], z[:, -1], color=hs.NAVY, lw=1.25)
        ax.set(xlim=(-np.pi, np.pi), ylim=(-1, .46), xticks=[-3, -2, -1, 0, 1, 2, 3],
               ylabel="$z/d$", yticks=[-1, -.5, 0])
        bar = fig.colorbar(cs, cax=fig.add_axes([.616, ax.get_position().y0, .012, .294]), ticks=ticks)
        bar.ax.tick_params(labelsize=7, pad=2)
    a.set_title(r"(a)   Speed $|\mathbf{u}|/c_e$ and streamlines")
    b.set_title(r"(b)   Dynamic pressure $p_{\mathrm{dyn}}/(\rho gd)$")
    b.set_xlabel("$x/d$")
    b.contour(x, z, p, levels=[-.1, 0., .1, .2, .3], colors=hs.INK,
              linewidths=.57, linestyles=[hs.DASHES[1], "-", "-", "-", "-"])
    for j in range(1, 8):
        r = select("streamlines", line=j)
        a.plot(col(r, "x"), col(r, "z"), color=hs.NAVY, lw=.62)
    sl = np.s_[8::9, 4:42:7]
    a.quiver(x[sl], z[sl], u[sl], w[sl], scale_units="xy", angles="xy", scale=1.20, width=.0044, headwidth=3.7,
             pivot="mid", color=hs.WINE, edgecolor=hs.PAPER, linewidth=.24)
    profile = data("crest_profile")
    ref, = data("crest_reference")
    handles = []
    for i, (field, label) in enumerate((("u", r"$u/\sqrt{gd}$"), ("az", r"Material $a_z/g$"),
                                        ("gauge", r"$p_{\mathrm{gauge}}/(\rho gd)$"))):
        c.plot(col(profile, field), col(profile, "z"), color=hs.SERIES[i], ls=hs.DASHES[i])
        c.plot(float(ref[field]), float(ref["z"]), marker=hs.MARKERS[i], ms=4.3,
               mfc=hs.PAPER, color=hs.SERIES[i])
        handles.append(keyline(i, label, marker=True))
    c.set(ylim=(-1, .46), xlim=(-.41, 1.21), xticks=[0, .5, 1.], yticks=[-1, -.5, 0, .4],
          xlabel="Scaled value", title="Under the crest")
    hs.grid(c)
    legend(fig, handles, y=1., x=.51)
    fig.text(.5, .014, "Arrows give laboratory velocities. Symbols mark the independent M55 values at "
             "$z/d=-0.5$.", fontsize=7.9, ha="center", color=hs.SLATE)
    out(fig, "subsurface-kinematics")


def drift():
    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.61))
    fig.subplots_adjust(left=.102, right=.986, top=.798, bottom=.193, wspace=.27)
    a.axvline(0, lw=.78, color=hs.SLATE)
    a.axvspan(-5., 0., color=hs.SAND, zorder=-2)
    for i, (name, field) in enumerate((("P1", "lab"), ("P2", "stokes"), ("P2", "lab"))):
        r = select("drift", case=name)
        a.plot(1000*col(r, field), col(r, "z"), color=hs.SERIES[i], ls=hs.DASHES[i],
               marker=hs.MARKERS[i], markevery=(i*4, 16), ms=3, mfc=hs.PAPER, mew=.75)
    a.set(xlim=(-5., 21.), ylim=(-1.035, .245), yticks=[-1, -.75, -.5, -.25, 0, .2],
          xlabel=r"Mean velocity   $10^3 u/\sqrt{gd}$", ylabel=r"Height at the crest $z/d$",
          title="(a)   Particle transport")
    for i, case in enumerate(("P1", "P2")):
        for beta in (0., .5, .95):
            r = select("orbits", case=case, fraction=beta)
            x, z = col(r, "x"), col(r, "z")
            j = 2*i
            b.plot(x, z, color=hs.SERIES[j], ls=hs.DASHES[j], lw=1.)
            b.plot(x[-1], z[-1], hs.MARKERS[j], mfc=hs.SERIES[j], color=hs.SERIES[j], ms=3.7)
            b.plot(x[0], z[0], "o", mfc=hs.PAPER, color=hs.INK, ms=3.3, mew=.8)
    b.set(xlim=(-.31, .55), ylim=(-1.035, .245), xticks=[-.2, 0, .2, .4], xlabel=r"$x/d$",
          yticks=[-1, -.75, -.5, -.25, 0, .2], ylabel=r"$z/d$", title="(b)   Two passage periods")
    for ax in (a, b):
        hs.grid(ax)
    legend(fig, [keyline(i, l, marker=True) for i, l in enumerate(
        ("P1   $u_L=u_D$", "P2   $u_D$", "P2   $u_L$"))], y=.982)
    r = select("currents", case="P2")[0]
    fig.text(.5, .013, rf"The closed tank has $u_L/\sqrt{{gd}}={float(r['bed_L']):.5f}$ at the bed."
             " Open circles in (b) mark the initial points.", ha="center", fontsize=7.9, color=hs.SLATE)
    out(fig, "stokes-drift-frames")


def literature():
    fig = canvas(4.86)
    a = fig.add_axes([.107, .626, .854, .226])
    b = fig.add_axes([.107, .137, .366, .239])
    c = fig.add_axes([.609, .137, .352, .239])
    r = data("drift_correction")
    x = -np.log10(col(r, "m1"))
    for i, name in enumerate(("formal", "printed", "d2", "d3", "d4", "d5")):
        a.plot(x, np.abs(col(r, name)), color=hs.SERIES[i], ls=hs.DASHES[i],
               lw=1.15, marker=hs.MARKERS[i], markevery=(i*3, 21), ms=3, mfc=hs.PAPER, mew=.85)
    logaxis(a, "y", [1e-5, 1e-4, 1e-3, .01])
    a.set(xlim=(.955, 6.05), ylim=(3.5e-6, .027), ylabel="Absolute value",
          title=r"(a)   Fenton (1979), Table C7 at $H_w/(mh)=1/4$",
          xlabel=r"Elliptic parameter   $-\log_{10}(1-m)$")
    labels = [r"$-I^*/D_c$", "Printed C7", r"Omitted $\Delta_2$", r"$\Delta_3$", r"$\Delta_4$", r"$\Delta_5$"]
    legend(fig, [keyline(i, t, marker=True) for i, t in enumerate(labels)],
           columnspacing=.82, handlelength=1.55, handletextpad=.4, y=.986)
    r = data("bed_current")
    for i, field in enumerate(("mean_square", "legacy")):
        b.plot(col(r, "U"), col(r, field), color=hs.SERIES[i], ls=hs.DASHES[i])
    b.axhline(0., lw=.7, color=hs.SLATE)
    b.set(xlim=(-.30, .38), ylim=(-.89, .56), xticks=[-.2, 0, .2], yticks=[-.8, -.4, 0, .4],
          xlabel=r"Current $U/\sqrt{gd}$", ylabel=r"Mean square in units of $gd$",
          title="(b)   Bed velocity for M40")
    legend(fig, [keyline(0, "$D_b+U^2$"), keyline(1, "$B-c^2$")], y=.50, x=.29)
    r = data("quartic")
    for i, field in enumerate(("epsilon", "delta", "direct")):
        c.plot(col(r, "kd"), col(r, field), color=hs.SERIES[i],
               ls=hs.DASHES[i] if i < 2 else "none", marker="^" if i == 2 else None,
               markevery=7, ms=3.6, mfc=hs.PAPER, mew=.8)
    c.set(xlim=(.67, 4.07), xlabel="$kd$", xticks=[1, 2, 3, 4], ylabel="Quartic coefficient",
          title="(c)   Expansion amplitude")
    c.set_yscale("symlog", linthresh=1)
    c.set(ylim=(-36, 36), yticks=[-10, -1, 0, 1, 10], yticklabels=["−10", "−1", "0", "1", "10"])
    legend(fig, [keyline(0, r"$\varepsilon$"), keyline(1, r"Converted to $\delta$"),
                 keyline(2, r"Direct $\delta$", marker=True, ls="none")],
           y=.5, x=.79, columnspacing=.75, handlelength=1.35, handletextpad=.35)
    for ax in (a, b, c):
        hs.grid(ax)
    fig.text(.52, .016, "The converted Fenton (1985) and direct Zhao and Liu (2022) coefficients coincide.",
             ha="center", color=hs.SLATE, fontsize=8)
    out(fig, "literature-corrections")


ANIMATION = "anim-wave-steepening"


@lru_cache(None)
def streamlines():
    lines = {}
    for r in data("frame_lines"):
        frame = lines.setdefault(int(r["frame"]), {})
        frame.setdefault(float(r["beta"]), []).append(values(r, "x", "z"))
    return lines


def wave_panel(ax, r, zoom=False):
    lines = streamlines()[int(r["frame"])]
    x, z = np.asarray(lines[0.]).T
    assert abs(np.max(z)-float(r["crest"])) < 1e-12
    ax.fill_between(x, -1.1, z, color=hs.TEAL, alpha=.09)
    for j, (beta, points) in enumerate(lines.items()):
        if beta:
            xx, zz = np.asarray(points).T
            ax.plot(xx, zz, color=hs.TEAL, lw=.8, ls=hs.DASHES[1] if j % 2 == 0 else "-")
    ax.plot(x, z, color=hs.NAVY, lw=1.6)
    if zoom:
        ax.set(xlim=(-.55, .55), ylim=(.025, .657), xticks=[-.5, 0, .5], yticks=[.2, .4, .6])
    else:
        ax.set(xlim=(-np.pi, np.pi), ylim=(-1.06, .70), xticks=[-3, -2, -1, 0, 1, 2, 3],
               yticks=[-1, -.5, 0, .5])
    ax.set_ylabel("$kz$")


def phase_panel(ax, field, zoom):
    waves = select("branches", kd="deep")
    s, y = col(waves, "s"), col(waves, field)
    energy = field == "E"
    ax.plot(s, y, color=hs.NAVY, lw=1.2, ls=hs.DASHES[0 if energy else 1])
    if zoom:
        ax.set(xlim=(.423, .4445), xticks=[.425, .433, .441])
        if energy:
            ax.set(ylim=(.07262, .07424), yticks=[.073, .074])
        else:
            ax.set(ylim=(1.0902, 1.09325), yticks=[1.091, 1.093])
    else:
        ax.set(xlim=(.018, .465), xticks=[.1, .2, .3, .4])
        if energy:
            ax.set(ylim=(-.005, .08), yticks=[0., .035, .07])
        else:
            ax.set(ylim=(.993, 1.102), yticks=[1., 1.05, 1.1])
    ax.set_ylabel("$E_e$" if energy else "$c_e$")
    hs.grid(ax)


def milestones():
    states = data("frames")
    assert len(states) == 40 and np.all(np.diff(col(states, "s")) > 0)
    steps = [0, np.argmax(col(states, "E")), np.argmax(col(states, "ce")), len(states)-1]
    for i, name in zip(steps[1:3], ("E_e", "c_e")):
        peak, = select("turning_points", kd="deep", quantity=name, kind="maximum")
        assert abs(float(peak["s"])-float(states[i]["s"])) < 1e-12
    return dict(zip(steps, ["Small wave", "Energy maximum", "Speed maximum", "Near the limit"]))


def montage():
    states = data("frames")
    fig = canvas(4.86)
    keys = list(milestones().items())
    for i, (idx, label) in enumerate(keys):
        x = .10 if i % 2 == 0 else .6
        ax = fig.add_axes([x, .724 if i < 2 else .439, .38, .196])
        r = states[idx]
        wave_panel(ax, r)
        ax.set_title(f"{label}    $s={float(r['s']):.5f}$", fontsize=8.7)
    for j, field in enumerate(("E", "ce")):
        ax = fig.add_axes([.116 if j == 0 else .609, .124, .368, .19])
        phase_panel(ax, field, True)
        for i, (idx, _) in enumerate(keys[1:], 1):
            r = states[idx]
            ax.plot(float(r["s"]), float(r[field]), hs.MARKERS[i], color=hs.SERIES[i], ms=4.4,
                    mew=.95, mfc=hs.PAPER)
    fig.text(.507, .365, r"Surface and streamlines against $kx$     ·     Detail of the last three states below",
             ha="center", fontsize=8, color=hs.SLATE)
    legend(fig, [keyline(i, label, marker=True, ls="none") for i, (_, label) in enumerate(keys[1:], 1)],
           y=.061, handlelength=.7)
    fig.text(.507, .067, r"Steepness $s$", ha="center", fontsize=8)
    out(fig, ANIMATION)


def animation():
    keys = milestones()
    images, delays = [], []
    for i, r in enumerate(data("frames")):
        zoom = i >= list(keys)[1]
        fig = plt.figure(figsize=(6.4, 3.2), dpi=160, facecolor=hs.PAPER)
        a = fig.add_axes([.086, .211, .50, .585], facecolor=hs.PAPER)
        wave_panel(a, r, zoom)
        a.set_xlabel("$kx$")
        a.set_title("Crest detail" if zoom else "One wavelength")
        for j, q in enumerate(("E", "ce")):
            ax = fig.add_axes([.743, .595 if j == 0 else .211, .231, .235], facecolor=hs.PAPER)
            phase_panel(ax, q, zoom)
            ax.plot(float(r["s"]), float(r[q]), hs.MARKERS[j], ms=5.2, mfc=hs.WINE,
                    mec=hs.PAPER, mew=.75, zorder=4)
            if j:
                ax.set_xlabel("Steepness $s$")
        label = keys.get(i, "Past the speed maximum" if i > list(keys)[2] else
                         "Past the energy maximum" if zoom else "Steepening in deep water")
        fig.text(.5, .941, label, color=hs.NAVY, fontsize=11.3, ha="center", va="center")
        fig.text(.17, .046, f"$s={float(r['s']):.6f}$", ha="center")
        fig.text(.345, .046, f"$E_e={float(r['E']):.6f}$", ha="center")
        fig.text(.52, .046, f"$c_e={float(r['ce']):.6f}$", ha="center")
        hs.check_layout(fig, f"{ANIMATION} frame {i+1}")
        check_edges(fig, f"{ANIMATION} frame {i+1}", fixed=True)
        rgba = np.asarray(fig.canvas.buffer_rgba())
        images.append(Image.fromarray(rgba).convert("RGB"))
        delays.append(1100 if i in keys else 200 if zoom else 130)
        plt.close(fig)
    path = DOCS / "figures" / (ANIMATION + ".gif")
    images[0].save(path, save_all=True, append_images=images[1:], duration=delays, loop=0,
                   optimize=True, comment=b"Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
    with Image.open(path) as gif:
        assert gif.n_frames == len(images) == 40 and gif.info["loop"] == 0
        for i, delay in enumerate(delays):
            gif.seek(i)
            assert gif.info["duration"] == delay and gif.size == (1024, 512)
    print(path.name, flush=True)


if __name__ == "__main__":
    build_numbers()
    geometry()
    regime_map()
    convergence()
    turning()
    mobius()
    fourier()
    accuracy()
    fields()
    drift()
    literature()
    montage()
    animation()

