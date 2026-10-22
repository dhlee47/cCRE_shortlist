"""Shared chart style for the Glp1r deck.

Palette parameters follow the dataviz reference instance: one-hue blue ramp
for magnitude, blue/red diverging with a neutral gray midpoint for log2FC
(which has a meaningful zero), and reserved status red for marking the two
chosen candidates. Identity is never carried by colour alone: every
highlight also gets an outline and a direct label.
"""
import matplotlib as mpl
from matplotlib.colors import LinearSegmentedColormap

SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK2 = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"

SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100",
          "#e87ba4", "#008300", "#6250d6", "#e34948"]
CRITICAL = "#d03b3b"
GOOD = "#0ca30c"

# one-hue blue, light -> dark (sequential magnitude)
BLUE_STEPS = ["#fcfcfb", "#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5",
              "#256abf", "#184f95", "#0d366b"]
SEQ = LinearSegmentedColormap.from_list("seq_blue", BLUE_STEPS)

# second sequential context takes the next categorical hue (orange)
ORANGE_STEPS = ["#fcfcfb", "#fbdcc9", "#f7b894", "#f28f5e", "#eb6834",
                "#c9501f", "#9c3c16", "#6d2810"]
SEQ2 = LinearSegmentedColormap.from_list("seq_orange", ORANGE_STEPS)

# diverging: red <-> neutral gray <-> blue
DIV = LinearSegmentedColormap.from_list(
    "div_rb", ["#8c1f1f", "#d03b3b", "#e8a0a0", "#f0efec",
               "#9ec5f4", "#2a78d6", "#0d366b"])


def apply():
    mpl.rcParams.update({
        "figure.facecolor": SURFACE,
        "axes.facecolor": SURFACE,
        "savefig.facecolor": SURFACE,
        "font.family": "sans-serif",
        "font.sans-serif": ["Segoe UI", "DejaVu Sans", "Arial"],
        "text.color": INK,
        "axes.labelcolor": INK2,
        "axes.edgecolor": AXIS,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "axes.linewidth": 0.8,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "grid.color": GRID,
        "grid.linewidth": 0.6,
        "axes.grid": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": False,
        "figure.dpi": 200,
        "savefig.dpi": 200,
        "savefig.bbox": "tight",
    })
