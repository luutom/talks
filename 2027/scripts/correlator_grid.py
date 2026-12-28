#!/usr/bin/env python3
"""Slide "Correlators and energies" (16): left, a 4 x 4 part of the correlator matrix C_ab(tau) of the hole channel
(h_HOMO | T_1, T_2, T_3); right, the GEVP-projected correlators and their effective energies.

    python3 correlator_grid.py [--point c3_U6.74_eps4.5] [--out ../assets/trion-tube]
    -> correlator_grid.png, gevp_correlators.png

Default ensemble: (7,5), 3 cells, U = 6.74 eV, eps = 4.5, beta kappa = 24, N_t = 96. T_1, T_2, T_3 are the trion
operators with the largest overlap with the trion state (0.70, 0.44, 0.29):
  T_1 = T^0(LUMO, HOMO; HOMO), all in the valley of the channel; T_2 = T^0(LUMO, HOMO; HOMO) with the electron and one
  hole in the other valley; T_3 = T^1(LUMO+1, HOMO-1; HOMO).
All four create their state forward in tau. h_LUMO does not (there is no electron to remove from the LUMO): its
correlator is that of h_HOMO mirrored, C(beta - tau); it is left out of the grid and of the GEVP.
Left: |C_ab(tau)| as measured, in steps of tau kappa = 1, points above 3 sigma, from data/<point>/trion_matrix.npz
(NSL-notes/scripts/trion/scan/fetch_matrix.sh). Right: v_n^+ C(tau) v_n of the two lowest states of the GEVP
(trion_proj.npz), partners k and -k averaged, with the forward + backward fits of trion_fit.py; effective energies over
0.5/kappa, with T_1 alone for comparison.
Without trion_matrix.npz the off-diagonal panels hold only tau kappa = 0.5 and 1 (they follow from the GEVP vectors), and
the left figure is marked and written as correlator_grid_preview.png.
"""
import argparse
import os
import sys

import numpy as np

SCAN = os.path.expanduser("~/Research/GitHub/NSL-notes/scripts/trion/scan")
sys.path.insert(0, SCAN)
import trion_fit as tf  # noqa: E402

plt = tf.plt
HERE = os.path.dirname(os.path.abspath(__file__))
RED, GREY, PURPLE, INK, FRAME = "#bb2244", "#52606d", "#9c36b5", "#1f2933", "#b8c0c8"   # trion red, hole grey (slide 13)
OPS = [("h(5)", r"$h_{\rm HOMO}$"), ("T+0(6,5;5)", "$T_1$"), ("T+0(7,5;4)", "$T_2$"), ("T+1(9,3;5)", "$T_3$")]
NH = 1                                                 # the first NH operators are single-particle operators
PARTNER_T1 = "T+0(7,4;4)"                              # C2' partner of T_1, in the channel -k


def mean_err(C):
    """modulus of the mean and its error (of the component along the mean phase) from bins (nbins, ...)"""
    m = C.mean(axis=0)
    ph = np.where(np.abs(m) > 0, m / np.where(m == 0, 1, np.abs(m)), 1)
    return np.abs(m), np.real(C * np.conj(ph)).std(axis=0, ddof=1) / np.sqrt(len(C))


def grid(tau, mean, err, names, title, step, note=None, ylim=(2e-6, 3), xticks=(0, 10, 20)):
    """4 x 4 panels of |C_ab(tau)|; mean, err (Nt, 4, 4), nan where not available; blocks hole | trion"""
    fig = plt.figure(figsize=(5.7, 5.1))
    r = [1] * NH + [0.13] + [1] * (4 - NH)
    gs = fig.add_gridspec(5, 5, width_ratios=r, height_ratios=r, wspace=0.07, hspace=0.07, left=0.245, right=0.985,
                          bottom=0.1, top=0.875)
    pos = [i + (i >= NH) for i in range(4)]
    for a in range(4):
        for b in range(4):
            ax = fig.add_subplot(gs[pos[a], pos[b]])
            hole = (a < NH) + (b < NH)
            col, tint = {2: (GREY, "#f3f5f7"), 1: (PURPLE, "white"), 0: (RED, "#fdf4f6")}[hole]
            ax.set_facecolor(tint)
            y, e = mean[:, a, b], err[:, a, b]
            sparse = np.isfinite(y).sum() < 5                  # preview: only tau_0 and tau_d
            ok = np.isfinite(y) & (y > 0) & ~(e > y / 3)
            if not sparse:
                ok &= np.arange(len(y)) % step == 0
            ax.errorbar(tau[ok], y[ok], None if sparse else e[ok], fmt="o", ms=3.4 if sparse else 2.6, color=col,
                        mew=0, elinewidth=0.9)
            ax.set_yscale("log"); ax.set_ylim(*ylim); ax.set_xlim(-0.6, tau[-1] + tau[1] + 0.6)
            ax.set_xticks(xticks); ax.set_yticks([1, 1e-2, 1e-4]); ax.yaxis.set_minor_locator(plt.NullLocator())
            ax.grid(True, color="#e4e8ec", lw=0.6); ax.set_axisbelow(True)
            for sp in ax.spines.values():
                sp.set(visible=True, color=FRAME, linewidth=0.8)
            ax.tick_params(length=2.5, labelsize=10, labelbottom=a == 3, labelleft=b == 0, color=FRAME)
            if a == 0:
                ax.set_title(names[b], fontsize=14, color=INK, pad=5)
            if b == 0:
                ax.text(-0.5, 0.5, names[a], transform=ax.transAxes, ha="right", va="center", fontsize=14, color=INK)
    fig.text(0.615, 0.015, "τκ", ha="center", fontsize=13, color=INK)
    fig.text(0.245, 0.968, title, ha="left", va="center", fontsize=13, color=INK)
    if note:
        fig.text(0.02, 0.022, note, ha="left", va="center", fontsize=9, color=RED)
    return fig


def matrix(point):
    """(tau, |C_ab| (Nt, 4, 4), errors, complete?) of OPS in the channel that contains them"""
    d = np.load(os.path.join(SCAN, "data", point, "trion_proj.npz"))
    dl = float(d["delta"])
    want = [o for o, _ in OPS]
    s = next(str(x) for x in d["sectors"] if set(want) <= set(d[f"{x}__labels"].tolist()))
    ix = [d[f"{s}__labels"].tolist().index(o) for o in want]
    tau = np.arange(int(d["Nt"])) * dl
    if os.path.exists(os.path.join(SCAN, "data", point, "trion_matrix.npz")):
        lab, C = tf.load_matrix(point)[1][s]
        ix = [lab.index(o) for o in want]
        return tau, *mean_err(C[:, :, ix][..., ix]), True
    m, e = np.full((len(tau), 4, 4), np.nan), np.full((len(tau), 4, 4), np.nan)
    vi, P = np.linalg.inv(d[f"{s}__v"]), d[f"{s}__proj"].astype(float).mean(axis=0)
    for t in (round(float(d["t0"]) / dl), round(float(d["td"]) / dl)):
        m[t] = np.abs(vi.conj().T @ np.diag(P[t]) @ vi)[np.ix_(ix, ix)]
    dm, de = mean_err(d[f"{s}__diag"].astype(float))
    for a, i in enumerate(ix):
        m[:, a, a], e[:, a, a] = dm[:, i], de[:, i]
    return tau, m, e, False


def gevp(point):
    """the two projected correlators with their fits (top) and effective energies (bottom)"""
    D = tf.load(point)
    tau, beta, dl = D["tau"], D["beta"], D["delta"]
    hole = tf.fit_jk(D["P"][:, :, 0], tau, beta, tf.WIN, ("f", "bs"))
    Eh = (hole["E"], hole["Ej"])
    trion = tf.fit_jk(D["P"][:, :, 1], tau, beta, tf.WIN, ("f", "bs", "bp"), Eh)
    d = np.load(os.path.join(SCAN, "data", point, "trion_proj.npz"))
    T1 = np.mean([d[f"{s}__diag"][:, :, d[f"{s}__labels"].tolist().index(o)] for s in D["channel"].split("+")
                  for o in (OPS[NH][0], PARTNER_T1) if o in d[f"{s}__labels"]], axis=0).astype(float)
    m, step = round(0.5 / dl), max(1, round(0.5 / dl))
    fig, (a0, a1) = plt.subplots(2, 1, figsize=(4.9, 5.1), gridspec_kw=dict(hspace=0.46, left=0.13, right=0.965,
                                                                            bottom=0.105, top=0.95))
    fine = np.linspace(0, beta, 400)
    val = lambda x: f"{x['E']:.3f}({tf.jk_err(x['Ej']) * 1e3:.0f})"  # noqa: E731
    for r, X, col, mk, name, name1 in (
            (hole, D["P"][:, :, 0], GREY, "o", "hole (lowest state)", f"hole, $E$ = {val(hole)} κ"),
            (trion, D["P"][:, :, 1], RED, "s", "trion (next state)", f"trion, $E$ = {val(trion)} κ"),
            (None, T1, RED, "^", None, "$T_1$ alone, no GEVP")):
        J = tf.jackknife(X)
        with np.errstate(divide="ignore", invalid="ignore"):
            E = np.log(J[:, :-m] / J[:, m:]) / (m * dl)
        q = tau[:-m] + m * dl / 2
        w = (q <= 12.05) & (np.arange(len(q)) % max(1, step // 2) == 0)
        kw = dict(fmt=mk, ms=4 if r else 4.2, color=col, mfc=col if r else "white", mew=0 if r else 1, elinewidth=1)
        a1.errorbar(q[w], E.mean(axis=0)[w], tf.jk_err(E)[w], label=name1, **kw)
        if r:
            c, e = X.mean(axis=0), tf.jk_err(J)
            f = tf.model(r, fine, beta, None if r is hole else Eh[0]).sum(axis=1)
            a0.plot(fine, f, color=INK, lw=1, zorder=1, label="forward + backward fits" if r is trion else None)
            a0.errorbar(tau[::step], c[::step], e[::step], label=name, zorder=3, **kw)
            g = tf.model(r, tau, beta, None if r is hole else Eh[0]).sum(axis=1)
            a1.plot(q[q <= 12.05], (np.log(g[:-m] / g[m:]) / (m * dl))[q <= 12.05], color=INK, lw=1, zorder=1)
    a0.set_yscale("log"); a0.set_xlim(0, beta); a0.set_ylim(1e-6, 3); h, n = a0.get_legend_handles_labels()
    order = sorted(range(len(n)), key=lambda i: "fits" in n[i])                        # the longest entry last, clear of the data
    a0.legend([h[i] for i in order], [n[i] for i in order], fontsize=10.5, loc="lower left", labelspacing=0.3)
    a0.set_title("GEVP-projected correlators", loc="left", fontsize=13, color=INK); a0.set_xticks(range(0, 25, 4))
    a1.set_title("Effective energies E / κ", loc="left", fontsize=13, color=INK)
    a1.set_xlim(0, 12); a1.set_ylim(0, 1.2); a1.set_xlabel("τκ", color=INK); a1.legend(fontsize=10.5, loc="upper right", labelspacing=0.3, borderpad=0.1)
    for ax in (a0, a1):
        ax.tick_params(labelsize=11)
    one = tf.fit_jk(T1, tau, beta, tf.WIN, ("f", "bs", "bp"), Eh)              # the same fit for T_1 alone
    print(f"T_1 alone: E = {one['E']:.4f}({tf.jk_err(one['Ej']):.4f}), above the GEVP by {one['E'] - trion['E']:.4f}"
          f"({tf.jk_err(one['Ej'] - trion['Ej']):.4f}) kappa, chi2/dof {one['chi2dof']:.2f}")
    print(f"{point}: E_h = {hole['E']:.4f}({tf.jk_err(hole['Ej']):.4f}), E_T = {trion['E']:.4f}({tf.jk_err(trion['Ej']):.4f}) kappa,"
          f" chi2/dof {hole['chi2dof']:.2f}, {trion['chi2dof']:.2f}")
    return fig


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--point", default="c3_U6.74_eps4.5")
    p.add_argument("--out", default=os.path.join(HERE, "..", "assets", "trion-tube"))
    a = p.parse_args()
    tau, m, e, full = matrix(a.point)
    f = grid(tau, m, e, [n for _, n in OPS], r"Correlator matrix  $|C_{ab}(\tau)|$", max(1, round(1 / tau[1])),
             None if full else "preview: off-diagonals only at τκ = 0.5 and 1")
    for fig, name in ((f, "correlator_grid" + ("" if full else "_preview")), (gevp(a.point), "gevp_correlators")):
        out = os.path.join(a.out, name + ".png")
        fig.savefig(out, dpi=200, facecolor="white")
        print("wrote", os.path.normpath(out))


if __name__ == "__main__":
    main()
