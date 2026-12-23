"""Preliminary level scheme of the trion measurement (slide 5): energies relative to the bright exciton E11, in meV.
Values from the lattice results (N_t = 96, three cells; Systematic-checks slide); experiment from Matsunaga et al."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# tube: (Delta_ST, err, binding, err, Delta, err, measured Delta label, measured Delta (low, high), free threshold, err)
# free threshold: hole + free electron-hole pair, 2 E_h - E11 above E11 (E_h = 0.2628(8), 0.2414(8) kappa;
# E11 = 0.450(3), 0.418(2) kappa; kappa = 2700 meV; scan/prod_results.md)
tubes = {
    "(7,5)": (115, 8, 12, 1, 127, 8, "measured ≈ 180", (180, 180), 204, 9),
    "(7,6)": (103, 7, 17, 1, 119, 7, "measured 155–160", (155, 160), 175, 9),
}
BLUE, RED, GREY = "#1f4e8c", "#bb2244", "#52606d"

fig, axes = plt.subplots(1, 2, figsize=(5.6, 5.0), sharey=True)
for ax, (name, (dst, edst, b, eb, d, ed, mlab, (m0, m1), thr, ethr)) in zip(axes, tubes.items()):
    levels = [(0, "bright exciton X (singlet)", BLUE), (-dst, "lowest triplet", BLUE), (-d, "trion X⁺", RED)]
    for y, lab, c in levels:
        ax.hlines(y, 0.0, 1.0, color=c, lw=3)
    ax.text(0.68, 6, "bright exciton, $E_{11}$", ha="center", va="bottom", fontsize=11, color=BLUE)
    ax.text(0.68, -dst + 6, "triplet", ha="center", va="bottom", fontsize=11, color=BLUE)
    ax.text(0.55, -d - 6, f"trion X$^+$, binding {b}({eb})", ha="center", va="top", fontsize=9.5,
            color=RED)
    # singlet-triplet splitting
    ax.annotate("", xy=(0.12, -dst), xytext=(0.12, 0), arrowprops=dict(arrowstyle="<->", color=GREY, lw=1.5))
    ax.text(0.16, -dst / 2, f"$\\Delta_{{\\rm ST}}$\n{dst}({edst})", va="center", ha="left", fontsize=11, color=GREY)
    # total shift: thin extension lines of the two levels it connects
    ax.hlines(0, 1.0, 1.11, color=BLUE, lw=1.2)
    ax.hlines(-d, 1.0, 1.11, color=RED, lw=1.2)
    ax.annotate("", xy=(1.08, -d), xytext=(1.08, 0), arrowprops=dict(arrowstyle="<->", color="black", lw=1.5))
    ax.text(1.12, -d / 2, f"$\\Delta$\n{d}({ed})", va="center", ha="left", fontsize=11)
    # experiment
    if m1 > m0:
        ax.axhspan(-m1, -m0, xmin=0.04, xmax=0.66, color=GREY, alpha=0.35, lw=0)
    ax.hlines(-m0, 0.0, 1.0, color=GREY, lw=2, ls="--")
    # free threshold: hole + unbound electron-hole pair
    ax.hlines(thr, 0.0, 1.0, color=GREY, lw=3, ls=":")
    ax.text(0.5, thr + 6, "hole + free e–h pair", ha="center", va="bottom", fontsize=9.5, color=GREY)
    ax.annotate("", xy=(0.12, thr), xytext=(0.12, 0), arrowprops=dict(arrowstyle="<->", color=GREY, lw=1.5))
    ax.text(0.16, thr / 2, f"{thr}({ethr})", va="center", ha="left", fontsize=11, color=GREY)
    ax.text(0.5, -max(m0, m1) - 6, mlab, ha="center", va="top", fontsize=10, color=GREY)
    ax.set_title(name, fontsize=14)
    ax.set_xlim(-0.05, 1.5)
    ax.set_xticks([])
    for s in ("top", "right", "bottom"):
        ax.spines[s].set_visible(False)
axes[0].set_ylabel("energy relative to $E_{11}$ (meV)", fontsize=12)
axes[0].set_ylim(-220, 245)
axes[1].tick_params(left=False)
axes[1].spines["left"].set_visible(False)
fig.text(0.5, 0.01, "lattice results, preliminary ($N_t = 96$, three cells); brackets: statistical error", ha="center",
         fontsize=9, color=GREY)
fig.tight_layout(rect=(0, 0.04, 1, 1))
fig.savefig("../assets/trion-tube/level_scheme.png", dpi=200)
