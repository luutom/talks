#!/usr/bin/env python3
"""Figures of the slides "The trion is bound in both tubes" (18), "Systematic checks: time step" (19) and "tube length" (20).

    python3 results_wide.py [--out ../assets/trion-tube]      -> trion_tubes_wide.png, trion_nt_wide.png, trion_cells_talk.png (10 s)
                                                                 and, on stdout, the values in meV quoted on slides 18 to 21 and 25
    python3 results_wide.py --kappa 2.7                       -> the same with the kappa of the notes

Same data, fits and content as trion_tubes.png, trion_nt_compare.png and trion_cells.png (trion_tubes.py, trion_nt.py,
trion_cells.py in NSL-notes/scripts/trion/scan); only the format differs: one inch is 100 px on the slide, 10 pt are 14 px.
trion_cells_talk.png shows the left panel of trion_cells.png only.
The runs fix U / kappa = 2.496, U eps and beta kappa = 24. Energies in units of kappa therefore do not depend on kappa when
U scales with it and eps with its inverse. The talk uses kappa = 2.63 eV (U = 6.57 eV, eps = 4.62), which puts E11 of both
tubes on the measured values; the notes use 2.7 eV (6.74 eV, 4.5). In the figures only the experimental values and the
literature curves move with kappa.
"""
import argparse
import os
import sys

import numpy as np
from matplotlib.ticker import MaxNLocator
from matplotlib.transforms import ScaledTranslation

SCAN = os.path.expanduser("~/Research/GitHub/NSL-notes/scripts/trion/scan")
sys.path.insert(0, SCAN)
import trion_cells as tc  # noqa: E402
import trion_fit as tf  # noqa: E402
import trion_nt as tn  # noqa: E402
import trion_tubes as tt  # noqa: E402

plt, WIDTH, KAPPA = tf.plt, 10.5, 2.63                              # kappa of the talk in eV
HERE = os.path.dirname(os.path.abspath(__file__))
POINTS = ["c2_U6.74_eps4.5", "c3_U6.74_eps4.5"] + tn.produced("7-5")      # (7,5) in the time-step figure
NAMES = {"binding": "trion binding", "Delta": r"trion shift $\Delta = E_{11} - \omega_T$", "E11_fb": r"bright singlet $E_{11}$",
         "dST": r"$\Delta_{\rm ST} = E_{11} - E_{\rm triplet}$", "E_h": r"hole $E_h$", "E_T": r"trion level $E_T$",
         "omega_T": r"trion emission $\omega_T = E_T - E_h$", "T": r"lowest triplet $E_{\rm triplet}$"}


def dress(ax, title, nbins):
    ax.set_title(title, loc="left", fontsize=11, pad=4)
    ax.tick_params(labelsize=9.5, length=3)
    ax.yaxis.set_major_locator(MaxNLocator(nbins, steps=[1, 2, 5, 10]))


def fig_tubes(Q, out, kappa=KAPPA):
    MEV = 1e-3 / kappa                                                       # 1 meV in units of kappa
    fig, axes = plt.subplots(1, 4, figsize=(WIDTH, 3.55))
    fig.subplots_adjust(left=.068, right=.997, top=.925, bottom=.285, wspace=.33)
    dd = np.linspace(0.79, 0.92, 100)
    for ax, (k, _) in zip(axes, tt.PANELS):
        for i, v in enumerate(tt.TUBES.values()):
            lab, d = (lambda s: s if i == 0 else None), v["d"]
            m, e = tn.fits(v["c3"], Q, k)["const"]
            if k in v:                                                       # experiment
                lo, hi = v[k][0] * MEV, v[k][1] * MEV
                ax.plot([d - 0.004] * 2, [lo, hi] if hi > lo else [lo - 0.0004, hi + 0.0004], color=tf.ORANGE, lw=5.5,
                        solid_capstyle="butt", zorder=2, label=lab("experiment"))
            ax.errorbar([d], [m], [e], fmt="o", ms=7.5, color=tf.BLUE, elinewidth=2, mew=0, zorder=4,
                        label=lab("QMC, 3 cells, mean over $N_t$"))
            for j, p in enumerate(v["c3"]):
                ax.errorbar([d + 0.009 + 0.006 * j], [Q[p][k][0]], [Q[p][k][1]], fmt="o", ms=4.5, color=tf.BLUE, mfc="white",
                            mew=1.2, elinewidth=1.0, zorder=3, label=lab("$N_t$ = 96, 144, 192, 288 (left to right)") if j == 0 else None)
            q = Q[v["c2"]][k]
            ax.errorbar([d - 0.012], [q[0]], [q[1]], fmt="D", ms=5.5, color=tf.BLUE, mfc="white", mew=1.4, elinewidth=1.2, zorder=3,
                        label=lab("2 cells, $N_t$ = 96"))
        dress(ax, NAMES[k], 6)
        if k == "Delta":
            ax.plot(dd, (60 / dd + 70 / dd ** 2) * MEV, color=tf.ORANGE, lw=1.3, ls="--", zorder=1)
            ax.text(0.918, 0.0655, "60/d + 70/d² meV\n(Matsunaga)", fontsize=9, color=tf.INK2, ha="right")
        if k == "dST":
            for a, ls in ((70, "--"), (32, ":")):
                ax.plot(dd, a / dd ** 2 * MEV, color=tf.INK2, lw=1.3, ls=ls)
            ax.text(0.793, 0.0458, "70/d² meV\n(brightened triplets)", fontsize=9, color=tf.INK2)
            ax.text(0.793, 0.0208, "32/d² meV (ODMR)", fontsize=9, color=tf.INK2)
            ax.set_ylim(0.010, 0.056)
        if k == "binding":
            ax.axhline(0, color=tf.AXIS, lw=1)
            ax.set_ylim(-0.0005, 0.0115)
        ax.set_xlim(0.79, 0.92)
        ax.set_xticks([v["d"] for v in tt.TUBES.values()])
        ax.set_xticklabels([f"{t}\n{v['d']:.3f}" for t, v in tt.TUBES.items()], fontsize=9.5)
        ax.set_xlabel("tube diameter d (nm)", fontsize=10.5, labelpad=1)
    axes[0].set_ylabel("E / κ", fontsize=11)
    fig.legend(*axes[1].get_legend_handles_labels(), fontsize=10, ncol=4, loc="lower center", bbox_to_anchor=(0.5, 0.035),
               columnspacing=1.6, handletextpad=.5, borderpad=0)
    fig.text(0.5, 0.012, f"U = {6.74 * kappa / 2.7:.2f} eV, ε = {4.5 * 2.7 / kappa:.3g}, βκ = 24 (κ = {kappa:g} eV); 1 meV = {10 / kappa:.1f}·10⁻⁴ κ", ha="center", color=tf.INK2, fontsize=9)
    fig.savefig(os.path.join(out, "trion_tubes_wide.png"), dpi=220, facecolor="white")
    plt.close(fig)


def fig_nt(Q, out, height=3.72):
    fig, axes = plt.subplots(2, 4, figsize=(WIDTH, height), sharex=True)
    fig.subplots_adjust(left=.068, right=.997, top=.935, bottom=.205, wspace=.33, hspace=.30)
    x = {nt: (tn.BETA / nt) ** 2 for nt in tn.NT_ALL}
    main, ref = [p for p in POINTS if p.startswith("c3")], POINTS[0]
    keys, span = ["binding", "Delta", "dST", "E11_fb", "E_h", "E_T", "omega_T", "T"], 0.016
    drawn = {k: [Q[p][k][0] for p in POINTS] + [tn.fits(POINTS, Q, k)["lin"][0]] for k in keys}
    span = max([span] + [1.25 * (max(v) - min(v)) for v in drawn.values()])
    for ax, k in zip(axes.flat, keys):
        f, xl = tn.fits(POINTS, Q, k), np.linspace(0, max(x.values()), 50)
        ax.plot(xl, f["lin"][0] + f["slope"] * xl, color=tf.BLUE, lw=1.0, ls="--", alpha=0.6, zorder=1)
        ax.errorbar([x[tn.nt_of(p)] for p in main], [Q[p][k][0] for p in main], [Q[p][k][1] for p in main], fmt="o", ms=5, color=tf.BLUE,
                    elinewidth=1.6, mew=0, zorder=3, label="(7,5), 3 cells")
        ax.errorbar([0.0015], [f["lin"][0]], [f["lin"][1]], fmt="s", ms=5.5, mfc="white", color=tf.BLUE, elinewidth=1.6, mew=1.5, zorder=3,
                    label="δ → 0, linear in δ² (dashed)")
        ax.errorbar([x[96] + 0.003], [Q[ref][k][0]], [Q[ref][k][1]], fmt="o", ms=5.5, mfc="white", color=tf.INK2, elinewidth=1.2, zorder=2,
                    label="2 cells")
        mid = 0.5 * (min(drawn[k]) + max(drawn[k]))
        dress(ax, NAMES[k], 5)
        ax.set_ylim(mid - span / 2, mid + span / 2)
        ax.set_xlim(0, 0.072)
        ax.set_xticks([x[nt] for nt in tn.NT_ALL])
        for t, nt in zip(ax.set_xticklabels([str(nt) for nt in tn.NT_ALL], fontsize=9.5), tn.NT_ALL):   # 192 and 288 a little apart
            t.set_transform(t.get_transform() + ScaledTranslation({288: -4, 192: 2}.get(nt, 0) / 72, 0, fig.dpi_scale_trans))
    for ax in axes[1]:
        ax.set_xlabel(r"$N_t$, drawn at $(\beta\kappa/N_t)^2$", fontsize=10.5, labelpad=1)
    for ax in axes[:, 0]:
        ax.set_ylabel("E / κ", fontsize=11)
    h, l = axes.flat[0].get_legend_handles_labels()
    fig.legend(h, l, fontsize=10, ncol=3, loc="lower left", bbox_to_anchor=(0.06, 0.0), columnspacing=1.6, handletextpad=.5, borderpad=0)
    fig.text(0.997, 0.018, f"βκ = 24; same height ({span:.3f} κ) of every panel", ha="right", color=tf.INK2, fontsize=9)
    fig.savefig(os.path.join(out, "trion_nt_wide.png"), dpi=220, facecolor="white")
    plt.close(fig)


def fig_cells(Q, out, kappa=KAPPA):
    """trion binding against the tube length: QMC with 2, 3 and 4 cells (N_t = 96; 3 cells: mean over all N_t) and the length dependence of mean field through 3 cells"""
    fig, ax = plt.subplots(figsize=(6.8, 4.7))
    fig.subplots_adjust(left=.095, right=.985, top=.985, bottom=.115)
    for (t, (p, cell, c)), up in zip(tc.TUBES.items(), (1, -1)):
        n = np.array(sorted(tc.MEAN_FIELD[t]))
        n = n[n * cell < 34]
        m = 1e3 * np.array([tc.predicted(t, k) for k in n])
        ax.plot(n * cell, m[:, 0], color=c, lw=1.8, ls=(0, (4, 2)), zorder=2)
        ax.fill_between(n * cell, m[:, 0] - m[:, 1], m[:, 0] + m[:, 1], color=c, alpha=.18, lw=0, zorder=1)
        b = 1e3 * np.array([tc.THREE[t] if k == 3 else Q[p.format(k)]["binding"] for k in (2, 3, 4)])
        ax.errorbar(cell * np.arange(2, 5), b[:, 0], b[:, 1], fmt="o", ms=9, color=c, mec="white", mew=1.2, elinewidth=2.2, zorder=4, label=f"{t}: QMC with 2, 3 and 4 cells")
        v = kappa * np.array(tc.predicted(t, 8)) * 1e3
        ax.text(33.6, m[-1, 0] + up * .38, f"{t}, long tube: {v[0]:.1f}({10 * v[1]:.0f}) meV", ha="right", va="bottom" if up > 0 else "top", fontsize=11.5, color=tf.INK)
    ax.plot([], [], color=tf.INK2, lw=1.8, ls=(0, (4, 2)), label="length dependence of mean field, fixed at 3 cells")
    ax.set(xlim=(7.5, 34.2), ylim=(0, 13.4))
    ax.set_xlabel("tube length (nm)", fontsize=12, labelpad=2)
    ax.set_ylabel("trion binding  [10⁻³ κ]", fontsize=12, labelpad=2)
    ax.tick_params(labelsize=11, length=3)
    ax.set_axisbelow(True)
    ax.legend(fontsize=11.5, loc="upper right", borderpad=0, labelspacing=.5, handletextpad=.6)
    fig.savefig(os.path.join(out, "trion_cells_talk.png"), dpi=220, facecolor="white")
    plt.close(fig)


def values(Q, kappa):
    f = 1e3 * kappa
    print(f"kappa = {kappa} eV, U = {6.74 * kappa / 2.7:.2f} eV, eps = {4.5 * 2.7 / kappa:.2f}; meV")
    for t, v in tt.TUBES.items():
        c = {k: f * np.array(tn.fits(v["c3"], Q, k)["const"]) for k in ("binding", "Delta", "dST", "E11_fb", "E_h")}
        show = [f"{k} {a:.1f}({b:.1f})" for k, (a, b) in c.items()]
        free = 2 * c["E_h"][0] - c["E11_fb"][0], np.hypot(2 * c["E_h"][1], c["E11_fb"][1])
        print(f"{t}: {', '.join(show)}; free threshold {free[0]:.1f}({free[1]:.1f}); dST d^2 {c['dST'][0] * v['d'] ** 2:.1f}({c['dST'][1] * v['d'] ** 2:.1f}); binding by N_t "
              + ", ".join(f"{f * Q[p]['binding'][0]:.1f}({f * Q[p]['binding'][1]:.1f})" for p in v["c3"]) + "; " + ", ".join(
                  f"{n} cells {f * b[0]:.1f}({f * b[1]:.1f})" for n, b in ((n, Q[tc.TUBES[t][0].format(n)]["binding"]) for n in (2, 4)))
              + "; expected from 3 cells: " + ", ".join(f"{n} cells {f * b[0]:.1f}({f * b[1]:.1f})" for n, b in ((n, tc.predicted(t, n)) for n in (4, 8))))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=os.path.join(HERE, "..", "assets", "trion-tube"))
    ap.add_argument("--kappa", type=float, default=KAPPA, help="hopping in eV")
    a = ap.parse_args()
    out = a.out
    pts = [p for v in tt.TUBES.values() for p in [v["c2"]] + v["c3"]] + [v[0].format(4) for v in tc.TUBES.values()]
    tc.THREE.update({t: tc.three(t) for t in tc.TUBES})
    Q = tn.collect_all(pts + [p for p in POINTS if p not in pts])[1]
    fig_tubes(Q, out, a.kappa)
    fig_nt(Q, out)
    fig_cells(Q, out, a.kappa)
    values(Q, a.kappa)


if __name__ == "__main__":
    main()
