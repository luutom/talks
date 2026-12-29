#!/usr/bin/env python3
"""Ohno potential of the production model (U = 6.57 eV, eps = 4.62 at kappa = 2.63 eV) for trion-tube.qmd, slide "Pariser-Parr-Pople model".

V(r) = U / sqrt(1 + (eps U r / e^2)^2) (NSL::PPP::offDiagonal, 'ohno'), shown in units of kappa against the distance,
with the unscreened e^2/r, the screened asymptote e^2/(eps r) and the Hubbard limit (U on site, nothing off site).
The formula is typeset on the slide, so the figure has no title.

    python3 potential.py        # writes ../assets/trion-tube/trion_potential_prod.png
"""
import os

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "assets", "trion-tube", "trion_potential_prod.png")

KAPPA, ACC = 2.63, 1.42                             # eV, Angstrom
U_EV, EPS = 6.74 * KAPPA / 2.7, 4.5 * 2.7 / KAPPA    # the runs fix U / kappa and U eps (6.74 eV and 4.5 at kappa = 2.7 eV)
E2 = 14.399645                                      # e^2/(4 pi eps0), eV Angstrom
BLUE, RED, GREY, INK, GOLD = "#1f6fd1", "#bb2244", "#52606d", "#1f2933", "#e8a317"

ohno = lambda r: U_EV / np.sqrt(1 + (EPS * U_EV * r / E2) ** 2) / KAPPA      # noqa: E731  (r in Angstrom, V / kappa)
shells = ACC * np.sqrt([1, 3, 4, 7, 9, 12, 13, 16, 19, 21, 25, 27, 28, 31, 36, 37, 39, 43, 48, 49])

fig, ax = plt.subplots(figsize=(6.4, 4.6))
r = np.linspace(0.05, 12, 600)
ax.plot(r / 10, E2 / r / KAPPA, color=GREY, lw=1.4, ls="--", label="unscreened $e^2/r$")
ax.plot(r / 10, E2 / (EPS * r) / KAPPA, color=GREY, lw=1.4, ls=":", label=r"screened $e^2/(\varepsilon r)$")
ax.plot(np.r_[0, r] / 10, ohno(np.r_[0, r]), color=BLUE, lw=2.4, label="Ohno, production model")
rs = np.r_[0, shells[shells <= 12]]
ax.plot(rs / 10, ohno(rs), "o", color=BLUE, ms=5.5)
ax.plot([0], [U_EV / KAPPA], "*", ms=15, color=GOLD, mec=INK, mew=0.6, zorder=5,
        label=r"Hubbard limit $\varepsilon\to\infty$: $U$ on site only")
ax.set_ylim(0, 2.75)
ax.set_xlim(-0.03, 1.2)
ax.set_xlabel("r / nm  (points: graphene neighbour shells)", fontsize=12)
ax.set_ylabel(r"V(r) / $\kappa$", fontsize=12)
ax.tick_params(labelsize=11)
ax.grid(alpha=0.25)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.legend(fontsize=11, loc="upper right", frameon=False)
fig.tight_layout()
fig.savefig(OUT, dpi=200, facecolor="white")
print("wrote", OUT)
