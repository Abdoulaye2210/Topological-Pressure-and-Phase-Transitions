"""Look of the figures: letters of the papers, light natural colours on a white page, thin gray axes."""

import matplotlib
import matplotlib.ticker
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

SKY, CORAL, LEAF, SAND, LILAC, AQUA = "#56B4E9", "#F28C6A", "#7CC47F", "#F2BE5C", "#B79AD6", "#6CC5B9"
GRAY, LIGHT, INK = "#9BA3A8", "#D5DADD", "#3A3F44"
DASH = (0, (5, 2.6))
# a light colour map, from sand over green to sky blue
LIGHTMAP = LinearSegmentedColormap.from_list("light", ["#FFF6D6", "#FBE6A2", "#CFE6A5", "#98D5B0", "#6DC2D3", "#5AA7DE"])

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True,
    "font.size": 11.5, "axes.labelsize": 12.5, "axes.titlesize": 12.5, "legend.fontsize": 11,
    "xtick.labelsize": 11, "ytick.labelsize": 11, "lines.linewidth": 1.9, "lines.solid_capstyle": "round",
    "axes.linewidth": 0.7, "axes.edgecolor": "#8A9095", "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": "#8A9095", "ytick.color": "#8A9095", "xtick.labelcolor": INK, "ytick.labelcolor": INK,
    "xtick.direction": "out", "ytick.direction": "out", "xtick.top": False, "ytick.right": False,
    "xtick.minor.visible": False, "ytick.minor.visible": False, "xtick.major.size": 4, "ytick.major.size": 4,
    "xtick.minor.size": 2, "ytick.minor.size": 2, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "xtick.major.pad": 4, "ytick.major.pad": 4, "axes.titlepad": 8,
    "axes.grid": True, "axes.grid.which": "major", "grid.color": "#E9ECEE", "grid.linewidth": 0.7, "axes.axisbelow": True,
    "legend.frameon": False, "savefig.dpi": 200, "savefig.facecolor": "white", "figure.facecolor": "white"})


def axes(fig, left, bottom, width, height, **options):
    """Axes at a place given in inches from the lower left corner of the figure."""
    w, h = fig.get_size_inches()
    return fig.add_axes([left / w, bottom / h, width / w, height / h], **options)


def key(fig, handles, ncols, x, y, **options):
    """Legend outside the axes; x, y is the middle of its upper side, in inches."""
    options = dict(handlelength=2.0, columnspacing=1.8, handletextpad=0.6, labelspacing=0.45) | options
    w, h = fig.get_size_inches()
    return fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(x / w, y / h), ncols=ncols, borderaxespad=0, **options)


def line(color, label, width=1.9, style="-", **options):
    return Line2D([], [], color=color, lw=width, ls=style, label=label, **options)


def dots(color, label, size=6, marker="o", **options):
    return Line2D([], [], color=color, lw=0, marker=marker, ms=size, mew=options.pop("mew", 0), label=label, **options)


def area(color, label, **options):
    return Patch(facecolor=color, edgecolor=options.pop("edgecolor", "none"), label=label, **options)


def slope(ax, x, y, factor, power, text, below=True, color=GRAY):
    """Triangle on logarithmic axes which shows the slope `power` from the point (x, y) to (factor x, .)."""
    x2, y2 = x * factor, y * factor**power
    corner = (x, y2) if below else (x2, y)
    ax.plot([x, x2, corner[0], x], [y, y2, corner[1], y], color=color, lw=1.0, zorder=4)
    ax.annotate(text, (x2, y2) if below else corner, xytext=(5, 0), textcoords="offset points", va="center", fontsize=11)


def space(ax, ratio, zoom, view, ticks, labels, pads=(6, 6, 6)):
    """Axes in space: white sides, light grid at the main ticks."""
    ax.view_init(*view)
    ax.set_box_aspect(ratio, zoom=zoom)
    for axis, t, text, pad in zip((ax.xaxis, ax.yaxis, ax.zaxis), ticks, labels, pads):
        axis.set_ticks(t)
        axis.set_label_text(text)
        axis.labelpad = pad
        axis.set_pane_color((1, 1, 1, 0))
        axis.line.set_color("#8A9095")
        axis.line.set_linewidth(0.7)
        axis._axinfo["grid"].update(color="#E4E7E9", linewidth=0.7)
        axis._axinfo["tick"].update(inward_factor=0.0, outward_factor=0.25)
    ax.zaxis.set_rotate_label(False)
    ax.zaxis.label.set_rotation(90)
    ax.tick_params(pad=1)


def lit(color, X, Y, Z, light=(0.50, -0.60, 0.62), dark=0.74):
    """Colours of a surface in soft light, one for each cell of the mesh; `color` is one colour or an array of them."""
    step = [np.stack([np.gradient(A, axis=k) / max(np.ptp(A[np.isfinite(A)]), 1e-12) for A in (X, Y, Z)]) for k in (0, 1)]
    n = np.cross(step[0], step[1], axis=0)
    n = n * np.sign(np.where(n[2] == 0, 1, n[2])) / np.maximum(np.sqrt((n**2).sum(0)), 1e-12)
    c = np.clip(np.nan_to_num(np.tensordot(np.array(light) / np.linalg.norm(light), n, 1), nan=0.0), 0, 1)
    base = np.array(to_rgb(color)) if isinstance(color, str) else np.asarray(color)[..., :3]
    return np.clip((dark + (1.06 - dark) * c)[..., None] * base, 0, 1)


def color_bar(fig, place, cmap, low, high, name, ticks=None):
    """Colour bar with its name above it; `place` is (left, bottom, width, height) in inches."""
    ax = axes(fig, *place)
    bar = fig.colorbar(plt.cm.ScalarMappable(plt.Normalize(low, high), cmap), cax=ax, ticks=ticks)
    bar.outline.set_linewidth(0.6)
    bar.outline.set_edgecolor("#8A9095")
    ax.set_title(name, fontsize=12, pad=8)
    ax.grid(False)
    return ax
