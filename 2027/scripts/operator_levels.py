#!/usr/bin/env python3
"""Single-particle levels of the (7,5) tube nearest the gap and the operators built from them (slide "Interpolating
operators"). Level energies are the hopping eigenvalues of the 3-cell tube (ppp_tube.Tube(7, 5, cells=3).bloch()):
HOMO-1, HOMO, LUMO, LUMO+1 = -0.1937, -0.1749, +0.1749, +0.1937 kappa, each a pair +-k (valleys K', K).
Level spacings are exaggerated (not to scale). Panels: (a) the levels and their labels; (b) a hole, (c) an exciton,
(d) a trion X+ as occupations of these orbitals.

    python3 operator_levels.py     # writes ../assets/trion-tube/operator_levels.png
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "assets", "trion-tube", "operator_levels.png")
BLUE, RED, GREY, INK = "#1f4e8c", "#bb2244", "#9aa5b1", "#1f2933"
LEVELS = [("LUMO+1", 1.15, "+0.194"), ("LUMO", 0.65, "+0.175"), ("HOMO", -0.65, "−0.175"), ("HOMO−1", -1.15, "−0.194")]
XK = {"-": 0.35, "+": 1.15}          # orbital centres: -k (valley K), +k (valley K')
HALF = 0.5                           # half-width of an orbital line
SLOT = 0.13                          # spin slot offset


def arrow(ax, x, y, up, color, lw=1.6, z=5):
    s = 1 if up else -1
    ax.annotate("", xy=(x, y + s * 0.16), xytext=(x, y - s * 0.16),
                arrowprops=dict(arrowstyle="-|>", color=color, lw=lw, mutation_scale=9), zorder=z)


def levels(ax, labels=False, energies=False, removed=()):
    for name, y, eps in LEVELS:
        for sgn, x in XK.items():
            ax.hlines(y, x - HALF / 2, x + HALF / 2, color=INK, lw=2.2)
            if y < 0:                                              # filled valence orbital in the vacuum
                if (sgn, name, True) not in removed:
                    arrow(ax, x - SLOT, y + 0.18, True, GREY, lw=1.2, z=3)
                if (sgn, name, False) not in removed:
                    arrow(ax, x + SLOT, y + 0.18, False, GREY, lw=1.2, z=3)
        if labels:
            ax.text(-0.15, y, name, ha="right", va="center", fontsize=12, color=INK)
            if energies:
                ax.text(1.95, y, f"{eps} $\\kappa$", ha="left", va="center", fontsize=11, color="#52606d")
    ax.text(XK["-"], 1.62, "$-k$ (K)" if labels else "", ha="center", fontsize=11, color="#52606d")
    ax.text(XK["+"], 1.62, "$+k$ (K′)" if labels else "", ha="center", fontsize=11, color="#52606d")
    ax.set_xlim(-1.0 if labels else -0.1, 3.7 if energies else 1.75)
    ax.set_ylim(-1.7, 1.9)
    ax.axis("off")


def hole(ax, sgn, name, up):
    y = dict((n, yy) for n, yy, _ in LEVELS)[name]
    x = XK[sgn] + (-SLOT if up else SLOT)
    ax.add_patch(Circle((x, y + 0.18), 0.1, facecolor="white", edgecolor=RED, lw=2, zorder=6))
    return x, y + 0.18


def electron(ax, sgn, name, up):
    y = dict((n, yy) for n, yy, _ in LEVELS)[name]
    x = XK[sgn] + (-SLOT if up else SLOT)
    s = 1 if up else -1
    ax.annotate("", xy=(x, y + 0.47), xytext=(x, y + 0.03), zorder=5,
                arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=2.2, mutation_scale=11))
    ax.add_patch(Circle((x, y + 0.21), 0.07, facecolor=BLUE, edgecolor=BLUE, zorder=6))


fig = plt.figure(figsize=(11.0, 4.6))
gs = fig.add_gridspec(1, 4, width_ratios=[2.1, 1, 1, 1], wspace=0.05)
axa, axb, axc, axd = (fig.add_subplot(gs[0, i]) for i in range(4))
levels(axa, labels=True, energies=True)
axa.annotate("", xy=(2.95, 0.65), xytext=(2.95, -0.65), arrowprops=dict(arrowstyle="<->", color=GREY, lw=1.3))
axa.text(3.05, 0.0, "gap\n0.35 $\\kappa$", ha="left", va="center", fontsize=10, color="#52606d")
axa.set_title("single-particle levels (free tube)", fontsize=12, color=INK)
for ax, title, rem in ((axb, "hole $h$", {("+", "HOMO", True)}), (axc, "exciton X", {("+", "HOMO", False)}),
                       (axd, "trion X$^+$", {("+", "HOMO", False), ("-", "HOMO−1", True)})):
    levels(ax, removed=rem)
    ax.set_title(title, fontsize=12, color=INK)
hole(axb, "+", "HOMO", True)
electron(axc, "-", "LUMO", True)
hole(axc, "+", "HOMO", False)
electron(axd, "-", "LUMO", True)
hole(axd, "+", "HOMO", False)
hole(axd, "-", "HOMO−1", True)
fig.text(0.5, 0.01, "levels: HOMO−1 … LUMO+1, each a pair $\\pm k$; spacings not to scale; blue: added electron, red ring: hole",
         ha="center", fontsize=10, color="#52606d")
fig.subplots_adjust(left=0.02, right=0.99, top=0.92, bottom=0.07)
fig.savefig(OUT, dpi=200, facecolor="white")
print("wrote", OUT)
