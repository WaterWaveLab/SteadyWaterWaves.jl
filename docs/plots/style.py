# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Self-contained WaterWaveLab cavity colours, Libertinus serif axes, overlap checks, and portable SVG/GIF output."""
import io
import re
import xml.etree.ElementTree as ET
from itertools import combinations
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.text import Text

DOCS = Path(__file__).resolve().parents[1]
NAVY, WINE, TEAL, OCHRE, PLUM, LILAC = SERIES = (
    "#17365D", "#8E2A3F", "#007F86", "#B66A19", "#6E4B9E", "#9C86C8")
INK, SLATE, MIST, SAND, PAPER = "#1C1C1C", "#5C6670", "#C7CDD4", "#F1EBDD", "#FBF9F4"
DASHES = ("-", (0, (5, 2)), (0, (4, 1.5, 1, 1.5)), (0, (1.3, 1.45)), (0, (7, 2)), ":")
MARKERS = ("o", "s", "^", "D", "v", "p")
WIDTH = 6.05

for name, colours in {
    "cavity": [PAPER, "#DCE7E3", "#9CC7C0", "#4FA3A6", "#1E6F86", NAVY, "#0B1A33"],
    "cavity_diverging": [WINE, PAPER, NAVY],
    "ember": [PAPER, "#F2DFB8", "#DDA153", OCHRE, "#7A2E2E", "#3B1F3A"],
}.items():
    if name not in mpl.colormaps:
        mpl.colormaps.register(LinearSegmentedColormap.from_list(name, colours, N=257))

mpl.rcParams.update({
    "svg.hashsalt": "SteadyWaterWaves",
    "svg.fonttype": "path",
    "svg.image_inline": True,
    "font.family": "serif",
    "font.serif": ["Linux Libertine O", "Libertinus Serif", "STIXGeneral", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 8.8,
    "text.color": INK,
    "text.usetex": False,
    "axes.titlesize": 9.3,
    "axes.labelsize": 8.8,
    "axes.labelcolor": INK,
    "axes.edgecolor": SLATE,
    "axes.linewidth": 0.7,
    "axes.axisbelow": True,
    "axes.spines.right": False,
    "axes.spines.top": False,
    "axes.titlepad": 5,
    "axes.prop_cycle": mpl.cycler(color=SERIES),
    "lines.linewidth": 1.25,
    "lines.markeredgewidth": 1.0,
    "legend.frameon": False,
    "legend.fontsize": 8.0,
    "legend.columnspacing": 1.2,
    "legend.handlelength": 2.2,
    "legend.handletextpad": 0.6,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "xtick.color": SLATE,
    "ytick.color": SLATE,
    "xtick.labelcolor": INK,
    "ytick.labelcolor": INK,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "xtick.minor.visible": False,
    "ytick.minor.visible": False,
    "image.cmap": "cavity",
    "figure.dpi": 144,
    "savefig.transparent": True,
    "path.simplify": False,
})


def grid(ax, axis="y"):
    ax.grid(axis=axis, which="major", color=MIST, linewidth=0.5, alpha=0.65)
    ax.minorticks_off()


def check_layout(fig, key):
    """Refuse a figure in which any visible text or legend overlaps another label or data frame."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    hidden = {t for a in fig.axes if not a.axison for axis in (a.xaxis, a.yaxis)
              for t in axis.findobj(Text)}
    labels = [(t.get_text(), t.get_window_extent(renderer)) for t in fig.findobj(Text)
              if t.get_visible() and t not in hidden and t.get_text().strip()]
    for (x, a), (y, b) in combinations(labels, 2):
        if a.overlaps(b):
            raise ValueError(f"{key} has overlapping labels {x!r} and {y!r}")
    for legend in fig.legends + [a.get_legend() for a in fig.axes if a.get_legend()]:
        if any(legend.get_window_extent(renderer).overlaps(a.bbox) for a in fig.axes if a.axison):
            raise ValueError(f"{key} needs more space for its legend")


def validate(root, key):
    """Check local SVG references, presentation attributes, and accessibility metadata."""
    if not root.get("viewBox") or not root.get("aria-label") or root.get("role") != "img":
        raise ValueError(f"Missing image description for {key}")
    ids = [node.get("id") for node in root.iter() if "id" in node.attrib]
    if len(set(ids)) != len(ids) or any(not i.startswith(key + "-") for i in ids):
        raise ValueError(f"Duplicate or unscoped id in {key}")
    allowed = {"svg", "defs", "g", "path", "clipPath", "rect", "use", "image"}
    for node in root.iter():
        if node.tag.split("}")[-1] not in allowed:
            raise ValueError(f"Unexpected SVG element {node.tag} in {key}")
        for name, v in node.attrib.items():
            name = name.split("}")[-1].lower()
            if name in ("style", "src") or name.startswith("on"):
                raise ValueError(f"Unsafe attribute {name} in {key}")
            if name == "href" and not (v.startswith("#") and v[1:] in ids
                                      or re.fullmatch(r"data:image/png;base64,iVBORw0KGgo[A-Za-z0-9+/=]+", v)):
                raise ValueError(f"Invalid image reference in {key}")
            if "url(" in v and not (v.startswith("url(#") and v.endswith(")") and v[5:-1] in ids):
                raise ValueError(f"Invalid paint reference in {key}")


def save(fig, key, description):
    check_layout(fig, key)
    stream = io.BytesIO()
    fig.savefig(stream, format="svg", dpi=240, transparent=True, bbox_inches="tight", pad_inches=0.07)
    plt.close(fig)
    ns = "http://www.w3.org/2000/svg"
    ET.register_namespace("", ns)
    ET.register_namespace("xlink", "http://www.w3.org/1999/xlink")
    root = ET.fromstring(stream.getvalue())
    root.attrib = {
        "viewBox": root.get("viewBox"),
        "role": "img",
        "aria-label": description,
        "stroke-linejoin": "round",
        "stroke-linecap": "butt",
    }
    for group in list(root.iter()):
        for el in list(group):
            if el.tag in (f"{{{ns}}}metadata", f"{{{ns}}}style"):
                group.remove(el)
        for item in group.attrib.pop("style", "").split(";"):
            if ":" in item:
                name, value = item.split(":", 1)
                group.set(name.strip(), value.strip())
        if "id" in group.attrib:
            group.set("id", key + "-" + group.get("id"))
        for k, v in group.attrib.items():
            if k.endswith("}href"):
                group.set(k, "#" + key + "-" + v[1:] if v.startswith("#") else "".join(v.split()))
            elif "url(#" in v:
                group.set(k, v.replace("url(#", "url(#" + key + "-"))
    for path in root.findall(f".//{{{ns}}}defs/{{{ns}}}path"):
        if path.get("id", "").startswith(key + "-m"):
            path.attrib.pop("stroke", None)
    validate(root, key)
    folder = DOCS / "figures"
    folder.mkdir(exist_ok=True)
    target = folder / (key + ".svg")
    svg = "<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->\n"
    svg += "".join(line.rstrip() + "\n" for line in ET.tostring(root, encoding="unicode").splitlines())
    if not target.exists() or target.read_text(encoding="utf-8") != svg:
        target.write_text(svg, encoding="utf-8")
