#!/usr/bin/env python3
"""Schematic (not to scale) for slide "Why half filling is sufficient": the chemical potential shifts every level of the
one-hole sector by the same amount, so omega_T = E_T - E_h and Delta = E11 - omega_T do not depend on it.

    python3 mu_cancellation.py     # writes ../assets/trion-tube/mu_cancellation.png
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "assets", "trion-tube", "mu_cancellation.png")
BLUE, RED, GREY, INK = "#1f4e8c", "#bb2244", "#52606d", "#1f2933"
EH, E11, WT, MU = 2.6, 4.5, 3.9, -3.3            # schematic heights (E_h, E11, omega_T, mu shift: mu < 0 for hole doping)

YL = -1.35
fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.9), sharey=True)
for ax, shift, title in zip(axes, (0.0, MU), ("simulation: $\\mu = 0$", "experiment: doped, $\\mu \\neq 0$")):
    # sector N (neutral): ground state and exciton
    x0, x1 = 1.9, 2.9
    ax.hlines(0, x0, x1, color=INK, lw=3)
    ax.hlines(E11, x0, x1, color=BLUE, lw=3)
    ax.annotate("", xy=(2.4, E11), xytext=(2.4, 0), arrowprops=dict(arrowstyle="<->", color=BLUE, lw=1.6))
    ax.text(2.44, E11 / 2, "$E_{11}$", color=BLUE, fontsize=15, va="center")
    ax.text(2.4, YL, "neutral", ha="center", va="top", fontsize=12, color=INK)
    ax.text(2.87, E11 + 0.15, "exciton X", ha="right", va="bottom", fontsize=11, color=BLUE)
    ax.text(2.87, -0.15, "ground state", ha="right", va="top", fontsize=11, color=INK)
    # sector N-1 (one hole)
    y0, y1 = 0.0, 1.0
    h, t = EH + shift, EH + WT + shift
    ax.hlines(h, y0, y1, color=GREY, lw=3)
    ax.hlines(t, y0, y1, color=RED, lw=3)
    ax.annotate("", xy=(0.5, t), xytext=(0.5, h), arrowprops=dict(arrowstyle="<->", color=RED, lw=1.6))
    ax.text(0.54, (h + t) / 2, "$\\omega_T$", color=RED, fontsize=15, va="center")
    ax.text(0.5, h - 0.15, "hole", ha="center", va="top", fontsize=11, color=GREY)
    ax.text(0.5, t + 0.15, "trion X$^+$", ha="center", va="bottom", fontsize=11, color=RED)
    ax.text(0.5, YL, "one extra hole", ha="center", va="top", fontsize=12, color=INK)
    if shift:
        ax.hlines([EH, EH + WT], y0, y1, color=GREY, lw=1.2, ls="--")
        ax.annotate("", xy=(0.12, h), xytext=(0.12, EH), arrowprops=dict(arrowstyle="->", color=INK, lw=1.6))
        ax.text(0.06, (h + EH) / 2, "$\\mu < 0$", ha="right", va="center", fontsize=14, color=INK)
        ax.hlines(0, 0.0, 2.9, color=INK, lw=0.8, ls=":")
    ax.set_title(title, fontsize=14)
    ax.set_xlim(-0.75, 3.1)
    ax.set_ylim(-2.3, 8.6)
    ax.axis("off")
fig.text(0.5, 0.02, "$\\mu$ shifts the whole one-hole sector: $\\omega_T = E_T - E_h$ and $\\Delta = E_{11} - \\omega_T$ do not change",
         ha="center", fontsize=12, color=INK)
fig.tight_layout(rect=(0, 0.06, 1, 1))
fig.savefig(OUT, dpi=200, facecolor="white")
print("wrote", OUT)
