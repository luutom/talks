#!/usr/bin/env python3
"""Schematic (not to scale) of the three levels behind the measured shift, for the introduction slide:
Delta = Delta_ST + E_b.  The numerical version is level_scheme.py (results section).

    python3 level_scheme_schematic.py     # writes ../assets/trion-tube/level_scheme_schematic.png
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "assets", "trion-tube", "level_scheme_schematic.png")
BLUE, RED, GREY = "#1f4e8c", "#bb2244", "#52606d"
DST, EB = 1.0, 0.55                                   # schematic heights

fig, ax = plt.subplots(figsize=(4.8, 4.2))
for y, c in ((0, BLUE), (-DST, BLUE), (-DST - EB, RED)):
    ax.hlines(y, 0.0, 1.0, color=c, lw=3.5)
ax.text(0.5, 0.06, "bright exciton, $E_{11}$", ha="center", va="bottom", fontsize=13, color=BLUE)
ax.text(0.5, -DST + 0.06, "triplet exciton", ha="center", va="bottom", fontsize=13, color=BLUE)
ax.text(0.5, -DST - EB - 0.06, "trion X$^+$", ha="center", va="top", fontsize=13, color=RED)
arrow = lambda x, y0, y1, c: ax.annotate("", xy=(x, y1), xytext=(x, y0), arrowprops=dict(arrowstyle="<->", color=c, lw=1.7))  # noqa: E731
arrow(0.1, 0, -DST, GREY)
ax.text(0.14, -DST / 2, "$\\Delta_{\\rm ST}$", va="center", fontsize=15, color=GREY)
arrow(0.9, -DST, -DST - EB, RED)
ax.text(0.86, -DST - EB / 2, "$E_b$", va="center", ha="right", fontsize=15, color=RED)
ax.hlines(0, 1.0, 1.16, color=BLUE, lw=1.2)
ax.hlines(-DST - EB, 1.0, 1.16, color=RED, lw=1.2)
arrow(1.13, 0, -DST - EB, "black")
ax.text(1.18, -(DST + EB) / 2, "$\\Delta$", va="center", fontsize=16)
ax.set_xlim(-0.05, 1.4)
ax.set_ylim(-2.1, 0.55)
ax.axis("off")
fig.text(0.5, 0.02, "schematic, not to scale", ha="center", fontsize=10, color=GREY)
fig.tight_layout(rect=(0, 0.04, 1, 1))
fig.savefig(OUT, dpi=200, facecolor="white")
print("wrote", OUT)
