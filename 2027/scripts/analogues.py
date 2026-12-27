#!/usr/bin/env python3
"""Exciton <-> meson <-> positronium and trion <-> nucleon <-> Ps^- icons for trion-tube.qmd (style of the 2026 IAS seminar's nucleon.png).

Filled spheres are particles (electron, quark), open rings are antiparticles (hole, antiquark); arrows are spins.

    python3 analogues.py        # writes ../assets/trion-tube/analogues.png
"""
import os

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.patches import Circle, Polygon, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "assets", "trion-tube", "analogues.png")

INK = "#1f2933"
MUTED = "#52606d"
ELECTRON = "#33475b"
HOLE = "#c8553d"
QUARKS = {"r": "#e0592f", "g": "#8cc63f", "b": "#5b9bd5"}
BAG_QCD = ("#fdf8e1", "#f8e5d6")
BAG_TUBE = ("#f0f4f8", "#dce3ea")
BAG_ATOM = ("#eef7ee", "#d3e8d6")
POSITRON = "#2f855a"
R = 0.19            # constituent radius


def mix(c, w, t):
    return tuple((1 - t) * np.array(to_rgb(c)) + t * np.array(to_rgb(w)))


def disc(ax, x, y, r, top, bottom, z):
    clip = Circle((x, y), r, facecolor="none", edgecolor="none", zorder=z)
    ax.add_patch(clip)
    cmap = LinearSegmentedColormap.from_list("g", [top, bottom])
    im = ax.imshow(np.linspace(0, 1, 256)[:, None] * np.ones((1, 2)), cmap=cmap, origin="upper",
                   extent=(x - r, x + r, y - r, y + r), zorder=z, interpolation="bilinear")
    im.set_clip_path(clip)


def spin(ax, x, y, up, color, z):
    L, hl, hw, sw = 4.6 * R, 1.0 * R, 1.45 * R, 0.4 * R
    s = 1 if up else -1
    y0, y1 = y - s * L / 2, y + s * L / 2                  # tail, tip
    ax.add_patch(Rectangle((x - sw / 2, min(y0, y1 - s * hl)), sw, abs(y1 - s * hl - y0), color=color, zorder=z, lw=0))
    ax.add_patch(Polygon([(x - hw / 2, y1 - s * hl), (x + hw / 2, y1 - s * hl), (x, y1)], color=color, zorder=z, lw=0))


def particle(ax, x, y, color, up, anti=False, z=10):
    spin(ax, x, y, up, color, z)
    if anti:
        ax.add_patch(Circle((x, y), R, facecolor="white", edgecolor=color, lw=4, zorder=z + 1))
    else:
        disc(ax, x, y, R, mix(color, "white", 0.35), mix(color, "black", 0.15), z + 1)


def bag(ax, x, y, colors, members, title, sub):
    disc(ax, x, y, 1.0, colors[0], colors[1], 1)
    for dx, dy, color, up, anti in members:
        particle(ax, x + dx, y + dy, color, up, anti)
    ax.text(x, y - 1.18, title, ha="center", va="top", fontsize=17, color=INK)
    ax.text(x, y - 1.52, sub, ha="center", va="top", fontsize=13, color=MUTED)


def main():
    fig, ax = plt.subplots(figsize=(10.2, 7.1))
    xl, xr, xa, yt, yb = 0.0, 3.3, 6.6, 0.0, -3.5
    two = [(-0.4, 0.15), (0.4, -0.15)]
    three = [(-0.5, 0.15), (0.05, 0.36), (0.5, -0.3)]
    bag(ax, xl, yt, BAG_TUBE, [(*two[0], ELECTRON, True, False), (*two[1], HOLE, False, True)],
        "exciton", "electron + hole, spin 0 or 1")
    bag(ax, xr, yt, BAG_QCD, [(*two[0], QUARKS["b"], True, False), (*two[1], QUARKS["b"], False, True)],
        "meson", "quark + antiquark, spin 0 or 1")
    bag(ax, xl, yb, BAG_TUBE, [(*three[0], HOLE, True, True), (*three[1], ELECTRON, False, False),
                               (*three[2], HOLE, False, True)],
        "trion X$^+$", "electron + 2 holes, spin 1/2")
    bag(ax, xr, yb, BAG_QCD, [(*three[0], QUARKS["b"], True, False), (*three[1], QUARKS["r"], False, False),
                              (*three[2], QUARKS["g"], False, False)],
        "nucleon", "3 quarks, spin 1/2")
    bag(ax, xa, yt, BAG_ATOM, [(*two[0], ELECTRON, True, False), (*two[1], POSITRON, False, True)],
        "positronium Ps", "electron + positron, spin 0 or 1")
    bag(ax, xa, yb, BAG_ATOM, [(*three[0], ELECTRON, True, False), (*three[1], ELECTRON, False, False),
                               (*three[2], POSITRON, False, True)],
        "Ps$^-$", "2 electrons + positron, spin 1/2")
    for y in (yt, yb):
        for xm in ((xl + xr) / 2, (xr + xa) / 2):
            ax.text(xm, y, "↔", ha="center", va="center", fontsize=30, color=MUTED)
    ax.text(xl, 1.25, "carbon nanotube", ha="center", va="bottom", fontsize=17, color=INK, fontweight="bold")
    ax.text(xr, 1.25, "QCD", ha="center", va="bottom", fontsize=17, color=INK, fontweight="bold")
    ax.text(xa, 1.25, "atoms", ha="center", va="bottom", fontsize=17, color=INK, fontweight="bold")
    ax.set_xlim(-1.45, 8.4)
    ax.set_ylim(-5.4, 1.7)
    ax.set_aspect("equal")
    ax.axis("off")
    fig.subplots_adjust(left=0, right=1, top=1, bottom=0)
    fig.savefig(OUT, dpi=200, facecolor="white")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
