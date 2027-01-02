#!/usr/bin/env python3
"""Figures of the slides on the interaction V(r): "Can another interaction explain the shift?" (22), "The excitons determine the
trion binding" (23) and "One interaction for the excitons and the trion line" (24).

    python3 fitted_potential.py [--out ../assets/trion-tube]   -> vr_fit.png, vr_plane.png, vr_levels.png (10 s)
                                                                  and, on stdout, the values in meV quoted on the slides

Data and fit: NSL-notes/scripts/trion/learned_potential/step3.py, last round (2027-01-02: 13 QMC ensembles, 10 potentials), files in
~/Research/trion/learned_potential/step3; text: NSL-notes/plans/trion_learned_potential.md. After a further QMC run: a new round there, then
run this script again. kappa is a parameter of that fit, so each potential has its own; V(r) is shown as V / kappa like on slide 10.
Ohno potential: the three-cell values of slide 21 (kappa = 2.63 eV), computed as in results_wide.py.

Colours: blue the Ohno potential, green the potentials that reproduce the excitons, dark green the fitted V(r) (V03 in the notes),
orange the experiment; in vr_levels.png the colours of slide 21. The two tests in vr_fit.png are the runs V03 and V05 of the notes.
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.expanduser("~/Research/GitHub/NSL-notes/scripts/trion/learned_potential")]
import results_wide as rw  # noqa: E402
import step3 as s3  # noqa: E402

tf, tn, tt, plt = rw.tf, rw.tn, rw.tt, rw.plt
DARK, NAME, TUBES = "#00664f", "V03", ("(7,5)", "(7,6)")
TESTS = ((1, "V03", DARK, "QMC, first test"), (2, "V05", "white", "second test"))             # round of the prediction, run, filling of the symbol
D = [tf.TUBES[t]["d"] for t in ("7-5", "7-6")]                       # diameters in nm
SPLIT = {"Matsunaga et al.": (70, 60), "Santos et al.": (48, 85)}    # Delta = a / d^2 + b / d (meV), slide 5
PUBLISHED = (32, 70)                                                 # published Delta_ST d^2 (meV nm^2): phosphorescence, brightened triplets (slide 18)
MEASURED = [dict(E11=1180, free=390, Delta=(180, 180)), dict(E11=1090, free=350, Delta=(155, 160))]   # meV; free: Dukovic et al. 2005


def fitted():
    """the fit to the excitons, the one that includes Delta, and the number of the fitted V(r) among the sampled potentials"""
    rows = s3.rows_of()
    t = s3.Training(rows)
    f, g = s3.Fit(rows, training=t), s3.Fit(rows, use=s3.USES[1], training=t)
    i = int(np.argmin(np.abs(f.V4 * s3.mf.EV - s3.potential(NAME)(s3.R4)).max(1)))
    return f, g, i


def ohno():
    """QMC with the Ohno potential on three cells, mean over N_t (slide 21), meV: [{quantity: (value, error)}] of both tubes"""
    Q, k, out = tn.collect_all([p for v in tt.TUBES.values() for p in v["c3"]])[1], 1e3 * rw.KAPPA, []
    for v in tt.TUBES.values():
        c = {n: k * np.array(tn.fits(v["c3"], Q, n)["const"]) for n in ("binding", "Delta", "dST", "E11_fb", "E_h")}
        c["free"] = np.array([2 * c["E_h"][0] - c["E11_fb"][0], np.hypot(2 * c["E_h"][1], c["E11_fb"][1])])
        out.append(c)
    return out


def brackets(v, e):
    return f"{v:.0f}({e:.0f})"


def fig_fit(f, out):
    """left: V(r) / kappa; right: energies of two potentials, the fitted V(r) and another one, predicted before the simulation, and the QMC results"""
    fig = plt.figure(figsize=(rw.WIDTH, 3.65))
    ax, bx = fig.add_axes([.062, .135, .535, .785]), fig.add_axes([.735, .135, .26, .785])
    q = lambda V, p: np.array([s3.quantile(x, f.w, p) for x in V.T])                                  # noqa: E731
    r = np.linspace(1.42, 16, 120)
    V, V0 = f.form(f.P, r[None])[:, 0], f.form(f.P, np.zeros((1, 1)))[:, 0]
    ax.fill_between(r / 10, q(V, .16), q(V, .84), color=tf.GREEN, alpha=.30, lw=0, zorder=2, label=r"potentials that reproduce $E_{11}$ and the exciton binding (68 %)")
    ax.fill_between([-.022, .022], *(q(V0, p).repeat(2) for p in (.16, .84)), color=tf.GREEN, alpha=.30, lw=0, zorder=2)
    fit, pro = (lambda x, n=n: s3.potential(n)(x) / s3.mf.EV for n in (NAME, "Ohno 6.74 4.5"))
    ax.plot(r / 10, fit(r), color=DARK, lw=2.4, zorder=4, label=r"fitted $V(r)$: also reproduces $\Delta$; simulated with QMC")
    ax.plot([-.022, .022], fit(np.zeros(1)).repeat(2), color=DARK, lw=3, solid_capstyle="butt", zorder=4)
    x = np.linspace(0, 16, 300)
    sh = 1.42 * np.sqrt([0, 1, 3, 4, 7, 9, 12, 13, 16, 19, 21, 25, 27, 28, 31, 36, 37, 39, 43, 48, 49])      # neighbour shells, as on slide 10
    ax.plot(x / 10, pro(x), color=tf.BLUE, lw=2.0, zorder=3)
    ax.plot(sh / 10, pro(sh), "o", ms=4.5, color=tf.BLUE, zorder=3)
    ax.plot([], [], "o-", ms=4.5, lw=2.0, color=tf.BLUE, label="Ohno, production model")
    ax.set_yscale("log")
    ax.set(xlim=(-.05, 1.6), ylim=(.065, 8.5))
    ax.set_yticks([.1, .2, .5, 1, 2, 4], ["0.1", "0.2", "0.5", "1", "2", "4"])
    ax.minorticks_off()
    ax.set_xlabel("r / nm", fontsize=11, labelpad=1)
    ax.set_ylabel(r"V(r) / $\kappa$", fontsize=11, labelpad=2)
    ax.legend(*(np.array(h, dtype=object)[[2, 0, 1]] for h in ax.get_legend_handles_labels()), fontsize=10.5, loc="upper right", borderpad=0, handlelength=1.8)
    ax.set_title("interaction between two electrons at the distance r", loc="left", fontsize=11, pad=4)

    rows = [("E11", r"$E_{11}$"), ("exciton binding", "exciton binding"), ("Δ_ST", r"$\Delta_{\rm ST}$"), ("trion binding", "trion binding"), ("Δ", r"$\Delta$")]
    for (n, run, fill, label), dy in zip(TESTS, (.19, -.19)):
        P, M = json.load(open(s3.predictions(n)))[run]["two_cells"], s3.measured(run)
        for y, (k, _) in zip(range(len(rows))[::-1], rows):
            (v, e), (p, pe) = M[k], P[k]
            first = k == "E11"
            bx.barh(y + dy, 200 * pe / p, .32, -100 * pe / p, color=tf.GREEN, alpha=.30, lw=0, zorder=2, label="prediction" if first and n == 1 else None)
            bx.errorbar(100 * (v / p - 1), y + dy, xerr=100 * e / p, fmt="s", ms=6.5, color=DARK, mfc=fill, mec="white" if fill == DARK else DARK, mew=.8 if fill == DARK else 1.6,
                        elinewidth=2, zorder=4, label=label if first else None)
        print(f"test {n}, {run} (QMC - prediction) / error: " + ", ".join(f"{k} {(M[k][0] - P[k][0]) / np.hypot(M[k][1], P[k][1]):+.1f}" for k, _ in rows))
    bx.axvline(0, color=tf.AXIS, lw=1.2, zorder=1)
    bx.set_yticks(range(len(rows))[::-1], [n for _, n in rows], fontsize=11)
    bx.set(xlim=(-32, 27), ylim=(-1.45, len(rows) - .5))
    bx.set_xticks([-20, 0, 20])
    bx.set_xlabel("deviation from the prediction (%)", fontsize=11, labelpad=1)
    bx.grid(axis="y", visible=False)
    bx.legend(fontsize=10.5, loc="lower center", ncol=2, borderpad=0, borderaxespad=.2, columnspacing=.7, handlelength=1.3, handletextpad=.4, labelspacing=.35)
    bx.set_title("two tests: (7,5), two cells", loc="left", fontsize=11, pad=4)
    for a in (ax, bx):
        a.tick_params(labelsize=10, length=3)
        a.set_axisbelow(True)
    fig.savefig(os.path.join(out, "vr_fit.png"), dpi=220, facecolor="white")
    plt.close(fig)


def fig_plane(f, g, i, O, out, tube=0):
    """Delta_ST and trion binding of a long tube: potentials that reproduce the excitons, the fitted V(r), Ohno, the experiment and its decompositions"""
    fig, ax = plt.subplots(figsize=(6.8, 4.9))
    fig.subplots_adjust(left=.095, right=.985, top=.985, bottom=.115)
    d, (lo, hi), R = D[tube], MEASURED[tube]["Delta"], 265
    lim = np.array([0., 400.])
    ax.axvspan(*(a / d ** 2 for a in PUBLISHED), color="#e9e6df", lw=0, zorder=0)
    ax.text(np.mean(PUBLISHED) / d ** 2, 2.2, r"published $\Delta_{\rm ST}$", ha="center", fontsize=11, color=tf.INK2)
    ax.fill_between(lim, .95 * lo - lim, 1.05 * hi - lim, color=tf.ORANGE, alpha=.20, lw=0, zorder=1)
    ax.plot(lim, (lo + hi) / 2 - lim, color=tf.ORANGE, lw=1.8, zorder=2)
    ax.text(154, 48, f"measured shift\n$\\Delta = \\Delta_{{\\rm ST}} + E_b$ = {(lo + hi) / 2:.0f} meV", fontsize=11, color=tf.INK, va="center")
    j = np.unique(np.random.default_rng(1).choice(len(f.w), 400, p=f.w))
    x, y = (1e3 * f.val[k, tube][0][j] for k in ("Δ_ST", "trion binding"))
    ax.plot(x, y, "o", ms=6, color=tf.GREEN, mec="white", mew=.6, zorder=3, label="potentials that reproduce $E_{11}$\nand the exciton binding")
    for (n, (a, b)), m, s in zip(SPLIT.items(), "*D", (16, 8.5)):
        ax.plot(a / d ** 2, b / d, m, ms=s, color=tf.ORANGE, mec=tf.INK, mew=.8, zorder=6, ls="none", label=f"experiment, decomposition of\n{n}")
    for (a, ae), (b, be), c, n, tx in ((O[tube]["dST"], O[tube]["binding"], tf.BLUE, "Ohno", 0),
                                       (val(g, "Δ_ST", tube, i), val(g, "trion binding", tube, i), DARK, "fitted $V(r)$", -14)):
        ax.errorbar(a, b, be, ae, fmt="s", ms=10, color=c, mec="white", mew=1, elinewidth=2.2, zorder=7)
        ax.text(a + tx, 10.5, n, ha="center", va="center", fontsize=12, color=tf.INK, zorder=8)
    ax.text(R - 2, 2.2, f"{np.sum(x > R)} more at larger $\\Delta_{{\\rm ST}}$", ha="right", fontsize=10, color=tf.INK2)
    ax.set(xlim=(0, R), ylim=(0, 128))
    ax.set_xlabel(r"singlet–triplet splitting $\Delta_{\rm ST}$ (meV)", fontsize=12, labelpad=2)
    ax.set_ylabel(r"trion binding $E_b$ (meV)", fontsize=12, labelpad=2)
    ax.tick_params(labelsize=11, length=3)
    ax.set_axisbelow(True)
    ax.legend(fontsize=11, loc="upper right", borderpad=0, labelspacing=.6, handletextpad=.5)
    fig.savefig(os.path.join(out, "vr_plane.png"), dpi=220, facecolor="white")
    plt.close(fig)
    print(f"plane {TUBES[tube]}: {len(x)} potentials, {np.sum(x > R)} of them beyond the right edge, up to {x.max():.0f} meV")


def val(f, key, tube, i):
    v, e = f.val[key, tube]
    return 1e3 * v[i], 1e3 * v[i] * e[i]


def fig_levels(g, i, O, out):
    """energies relative to E11, as on slide 21: Ohno, fitted V(r), experiment; the names of the levels stand left of the first tube"""
    BLUE, RED, GREY, h, X0 = "#1f4e8c", "#bb2244", "#52606d", .36, -1.2
    fig, axes = plt.subplots(1, 2, figsize=(rw.WIDTH, 3.45), sharey=True, width_ratios=(2.5 - X0, 3.25))
    fig.subplots_adjust(left=.066, right=.997, top=.99, bottom=.068, wspace=.02)
    free, dash = (0, (1, 1)), dict(lw=.9, ls=(0, (4, 3)), zorder=1)
    for t, ax in enumerate(axes):
        def level(x, y, text, color, up, ls="-", tx=0):
            ax.plot([x - h, x + h], [y, y], color=color, lw=3, ls=ls, solid_capstyle="butt", zorder=3)
            ax.text(x + tx, y + 7 * up, text, ha="center", va="bottom" if up > 0 else "top", fontsize=10, color=color)
        m, o = MEASURED[t], O[t]
        V = [val(g, k, t, i) for k in ("E11", "exciton binding", "Δ_ST", "Δ")]
        lo, hi = m["Delta"]
        for x, (e, f_, T, X) in enumerate(((o["E11_fb"], o["free"], o["dST"], o["Delta"]), V)):
            level(x, f_[0], brackets(*f_), GREY, 1, free)
            level(x, 0, f"$E_{{11}}$ = {brackets(*e)}", BLUE, 1)
            level(x, -T[0], "−" + brackets(*T), BLUE, 1)
            level(x, -X[0], "−" + brackets(*X), RED, -1)
        level(2, m["free"], f"{m['free']}", GREY, 1, free)
        level(2, 0, f"$E_{{11}}$ = {m['E11']}", BLUE, 1)
        level(2, -(lo + hi) / 2, f"−{hi}" if hi == lo else f"−{lo} to −{hi}", RED, -1)
        a, b = (p / D[t] ** 2 for p in PUBLISHED)
        ax.fill_between([2 - h, 2 + h], -b, -a, color=BLUE, alpha=.18, lw=0, zorder=2)
        ax.text(2, -(a + b) / 2, f"published\n−{a:.0f} to −{b:.0f}", ha="center", va="center", fontsize=9.5, color=BLUE, linespacing=1.05)
        for color, y in ((GREY, [o["free"][0], V[1][0], m["free"]]), (BLUE, [0, 0, 0]), (BLUE, [-o["dST"][0], -V[2][0]]), (RED, [-o["Delta"][0], -V[3][0], -(lo + hi) / 2])):
            for x in range(len(y) - 1):
                ax.plot([x + h, x + 1 - h], y[x:x + 2], color=color, **dash)
        for x, n in enumerate(("Ohno $V(r)$", "fitted $V(r)$", "experiment")):
            ax.text(x, 478, n, ha="center", va="center", fontsize=11.5, color=tf.INK)
        if t == 0:
            for y, n, c in ((o["free"][0], "hole + free\ne–h pair", GREY), (0, "bright exciton", BLUE), (-o["dST"][0] + 9, "triplet", BLUE), (-o["Delta"][0] - 11, "trion X$^+$", RED)):
                ax.text(-h - .06, y, n, ha="right", va="center", fontsize=10.5, color=c, linespacing=1.05)
        ax.text(-h - .06, 478, TUBES[t], ha="right", va="center", fontsize=13, fontweight="bold", color=tf.INK)
        ax.set(xlim=(X0 if t == 0 else -.75, 2.5), ylim=(-222, 500))
        ax.set_xticks([])
        ax.grid(False)
        ax.spines["bottom"].set_visible(False)
        ax.set_yticks(range(-200, 401, 100))
        ax.tick_params(labelsize=10, length=3)
    axes[0].set_ylabel("energy relative to $E_{11}$ (meV)", fontsize=11, labelpad=1)
    axes[1].tick_params(left=False)
    axes[1].spines["left"].set_visible(False)
    fig.text(.53, .012, "Ohno: QMC, three cells, statistical errors;  fitted $V(r)$: long tubes, mean field with the correction from QMC, total errors", ha="center", fontsize=9, color=GREY)
    fig.savefig(os.path.join(out, "vr_levels.png"), dpi=220, facecolor="white")
    plt.close(fig)


def values(f, g, i, O):
    """what the slides quote (long tubes, meV)"""
    print(f"runs: {len(f.t.rows)} ensembles, {len({r[0] for r in f.t.rows})} potentials")
    for h, n in ((f, "excitons fitted"), (g, "excitons and Delta fitted")):
        ok = (h.chi < 6) & (h.w > 0)
        for t, name in enumerate(TUBES):
            s = ", ".join(f"{k} {1e3 * a:.0f}({1e3 * b:.0f})" for k, (a, b, _) in ((k, h.summary((k, t))) for k in ("exciton binding", "Δ", "Δ_ST", "trion binding")))
            v, e = h.val["trion binding", t]
            j = np.argmax(np.where(ok, v, 0))
            print(f"{n}, {name}: {s}; largest trion binding {1e3 * v[j]:.0f}({1e3 * v[j] * e[j]:.0f})")
    print(f"fitted V(r): kappa {g.kappa[0][i]:.2f}({g.kappa[0][i] * g.kappa[1][i]:.2f}) eV; " + "; ".join(
        f"{n}: " + ", ".join(f"{k} {brackets(*val(g, k, t, i))}" for k in ("E11", "exciton binding", "Δ", "Δ_ST", "trion binding")) for t, n in enumerate(TUBES)))
    print("Ohno, three cells: " + "; ".join(f"{n}: " + ", ".join(f"{k} {brackets(*o[k])}" for k in ("E11_fb", "free", "Delta", "dST", "binding")) for n, o in zip(TUBES, O)))
    print("published Delta_ST: " + ", ".join(f"{n} {PUBLISHED[0] / d ** 2:.0f} to {PUBLISHED[1] / d ** 2:.0f}" for n, d in zip(TUBES, D)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=os.path.join(HERE, "..", "assets", "trion-tube"))
    out = ap.parse_args().out
    (f, g, i), O = fitted(), ohno()
    fig_fit(f, out)
    fig_plane(f, g, i, O, out)
    fig_levels(g, i, O, out)
    values(f, g, i, O)


if __name__ == "__main__":
    main()
