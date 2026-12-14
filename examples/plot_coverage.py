"""Draw what a rule does to a record: readings, covered time and uncovered time.

Run as a script, this file writes the two-panel figure of the software article (one made-up
cuff record of 40 minutes under ``RESEARCH_15`` and ``SPEC_5``). The coverage and the numbers
in the figure are computed by iohbounds, not drawn by hand. Needs matplotlib, which the
package itself does not use::

    pip install matplotlib
    python examples/plot_coverage.py            # writes coverage_two_rules.pdf and .png here
    python examples/plot_coverage.py out_dir --tif

To draw your own record, change ``tmin``, ``vals``, the window and ``panels`` below.
"""
import logging
import sys

import matplotlib
matplotlib.use("Agg")
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)   # font fallbacks are fine
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle
from matplotlib.lines import Line2D

from iohbounds import RESEARCH_15, SPEC_5, coverage, exposure, make_readings

args = [a for a in sys.argv[1:] if not a.startswith("--")]
out = args[0] if args else "."
name = "Figure2" if "--article-names" in sys.argv else "coverage_two_rules"
plt.rcParams.update({"font.family": ["Liberation Sans", "Arial", "DejaVu Sans"], "pdf.fonttype": 42, "ps.fonttype": 42,
                     "font.size": 7.5, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
                     "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                     "hatch.linewidth": 0.45})
MONO = ["Liberation Mono", "Courier New", "DejaVu Sans Mono"]
INK, INK2, GRID = "#1a1a1a", "#555555", "#d9d9d9"
LOW, HIGH = "#257de0", "#8a8a8a"       # covered below 65 mmHg / covered at 65 mmHg or above
UNC_FC, UNC_EC = "#f3f3f3", "#c9c9c9"  # uncovered: light band with a 45-degree texture

M = 60.0
tmin = [0, 3, 6, 30, 35]
vals = [60, 60, 60, 80, 80]
r = make_readings([t * M for t in tmin], vals, source="cuff")
ws, we = 0.0, 40 * M
panels = [("A", RESEARCH_15, "RESEARCH_15", "one source per case, each value counts for up to 15 min"),
          ("B", SPEC_5, "SPEC_5", "higher of two sources, each value counts for up to 5 min")]

W_MM, H_MM = 174.0, 92.0
fig = plt.figure(figsize=(W_MM / 25.4, H_MM / 25.4))
left, right_ax, right_txt = 0.075, 0.70, 0.725
axes = [fig.add_axes([left, 0.55, right_ax - left, 0.30]),
        fig.add_axes([left, 0.13, right_ax - left, 0.30])]

for ax, (tag, rule, rname, desc) in zip(axes, panels):
    seg = coverage(r, ws, we, rule)
    e = exposure(r, ws, we, rule)
    cls = e.classify()
    ax.set_xlim(0, 40)
    ax.set_ylim(48, 92)
    ax.set_yticks([50, 65, 80])
    ax.set_xticks(range(0, 41, 5))
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.spines["left"].set_color(INK2)
    ax.spines["bottom"].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=7)
    ax.set_ylabel("MAP (mmHg)", color=INK, fontsize=7.5)
    # uncovered time: everything in the window that no segment covers
    edges = [ws] + [x for pair in zip(seg.a, seg.b) for x in pair] + [we]
    for a, b in zip(edges[0::2], edges[1::2]):
        if b - a > 1e-9:
            ax.add_patch(Rectangle((a / M, 48), (b - a) / M, 44, facecolor=UNC_FC, edgecolor=UNC_EC,
                                   hatch="////", linewidth=0, zorder=0))
            ax.text((a + b) / 2 / M, 88.5, "uncovered", ha="center", va="center", fontsize=7, color=INK2)
    ax.axhline(65, color=INK2, lw=0.7, ls=(0, (4, 2)), zorder=1)
    ax.text(40.3, 65, "65", ha="left", va="center", fontsize=7, color=INK2)
    for a, b, v in zip(seg.a, seg.b, seg.v):
        ax.plot([a / M, b / M], [v, v], color=LOW if v < 65 else HIGH, lw=2.4,
                solid_capstyle="butt", zorder=2)
    ax.plot(tmin, vals, "o", ms=4.2, mfc=INK, mec="white", mew=0.8, zorder=3)
    ax.text(0, 1.12, f"{tag}", transform=ax.transAxes, ha="left", va="bottom", fontsize=8.5,
            fontweight="bold", color=INK)
    t_name = ax.text(0.035, 1.12, rname, transform=ax.transAxes, ha="left", va="bottom", fontsize=7.5,
                     family=MONO, color=INK)
    fig.canvas.draw()
    bb = t_name.get_window_extent(renderer=fig.canvas.get_renderer()).transformed(ax.transAxes.inverted())
    ax.text(bb.x1 + 0.012, 1.12, "–  " + desc, transform=ax.transAxes, ha="left",
            va="bottom", fontsize=7.5, color=INK2)
    # result, read from the exposure the package returns
    H, U = e.H, e.U
    if cls == "flagged":
        why = f"H > 15"
    elif cls == "not flagged":
        why = f"H + U ≤ 15"
    else:
        why = f"H ≤ 15 < H + U"
    fig.text(right_txt, ax.get_position().y0 + ax.get_position().height * 0.78,
             f"H = {H:g} min below 65 mmHg", fontsize=7.5, color=INK, ha="left", va="center")
    fig.text(right_txt, ax.get_position().y0 + ax.get_position().height * 0.56,
             f"U = {U:g} min uncovered", fontsize=7.5, color=INK, ha="left", va="center")
    fig.text(right_txt, ax.get_position().y0 + ax.get_position().height * 0.26,
             f"{cls}  ({why})", fontsize=7.8, color=INK, fontweight="bold", ha="left", va="center")

axes[1].set_xlabel("Time (min)", color=INK, fontsize=7.5)

handles = [Line2D([], [], ls="none", marker="o", ms=4.2, mfc=INK, mec="white", mew=0.8, label="Cuff reading"),
           Line2D([], [], color=LOW, lw=2.4, label="Value counted, below 65 mmHg"),
           Line2D([], [], color=HIGH, lw=2.4, label="Value counted, 65 mmHg or above"),
           Patch(facecolor=UNC_FC, edgecolor=UNC_EC, hatch="////", lw=0, label="Uncovered")]
fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(left - 0.01, 0.995), ncol=4,
           frameon=False, fontsize=7.2, handlelength=1.8, columnspacing=1.6, handletextpad=0.6)

formats = [("pdf", {}), ("png", {"dpi": 600})]
if "--tif" in sys.argv:
    formats.append(("tif", {"dpi": 1000, "pil_kwargs": {"compression": "tiff_lzw"}}))
for ext, kw in formats:
    fig.savefig(f"{out}/{name}.{ext}", **kw)
for _, rule, rname, _ in panels:
    e = exposure(r, ws, we, rule)
    print(f"{rname}: H = {e.H:g} min, U = {e.U:g} min, {e.classify()}")
