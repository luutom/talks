#!/usr/bin/env python3
"""Slide "Correlators and energies" (16): left, the correlators C_ab(tau) of the hole operator h_HOMO and the trion
operator T_1 as measured; right, the GEVP-projected correlators and their effective energies.

    python3 correlator_grid.py [--point c3_U6.74_eps4.5] [--out ../assets/trion-tube]
    -> correlator_2x2.png, gevp_correlators.png (the figures of the slide)
    python3 correlator_grid.py --one-axis   -> correlator_2x2_one_axis.png: Re and Im of the 2 x 2 matrix on one axis
    python3 correlator_grid.py --parts      -> correlator_grid_parts.png: the same with T_1, T_2, T_3 (4 x 4)
    python3 correlator_grid.py --modulus    -> correlator_grid.png: |C_ab(tau)|, 4 x 4 (the figure of the slide until 12-29)

Default ensemble: (7,5), 3 cells, U = 6.74 eV, eps = 4.5, beta kappa = 24, N_t = 96. T_1, T_2, T_3 are the trion
operators with the largest overlap with the trion state (0.70, 0.44, 0.29):
  T_1 = T^0(LUMO, HOMO; HOMO), all in the valley of the channel; T_2 = T^0(LUMO, HOMO; HOMO) with the electron and one
  hole in the other valley; T_3 = T^1(LUMO+1, HOMO-1; HOMO).
All four create their state forward in tau. h_LUMO does not (there is no electron to remove from the LUMO): its
correlator is that of h_HOMO mirrored, C(beta - tau); it is left out of the grid and of the GEVP.

Left: as measured, no symmetry used, in steps of tau kappa = 1, every point with its error, from
data/<point>/trion_raw.npz (NSL-notes/scripts/trion/scan/trion_raw.py). Re C_ab on a logarithmic axis, Im C_ab / Re C_ab
below it on a linear one. --one-axis and --parts: Re and Im on one axis, linear between -1e-5 and 1e-5 (shaded) and
logarithmic outside; it stretches the noise around zero. In the exact theory the diagonal is real and positive; every other
element is real or imaginary to within 0.2 degrees at all tau: the twofold rotation of the tube times complex conjugation
maps each orbital onto itself up to a phase, so arg C_ab is constant in tau up to a sign; its value is a convention (the
phases of the orbitals). With i T_3 in place of T_3 the whole matrix is real. The analysis uses the Hermitian part of C.
--modulus: points above 3 sigma, from data/<point>/trion_matrix.npz (fetch_matrix.sh). Without that file the off-diagonal
panels hold only tau kappa = 0.5 and 1 (they follow from the GEVP vectors), and the figure is marked and written as
correlator_grid_preview.png.
Right: v_n^+ C(tau) v_n of the two lowest states of the GEVP with all 22 operators (trion_proj.npz), partners k and -k
averaged, with the forward + backward fits of trion_fit.py; effective energies over 0.5/kappa, with T_1 alone for
comparison.
"""
import argparse
import os
import sys
import warnings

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
RE, IM = "#2a6fbb", "#e07a1f"                          # real and imaginary part
LIN = 1e-5                                             # their vertical axis is linear between -LIN and LIN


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


def measured(tau, C, names, title, step, ylim, xticks=(0, 10, 20)):
    """n x n panels with the real and the imaginary part of C_ab(tau), every point with its error; C (nbins, Nt, n, n)"""
    n = C.shape[-1]
    two = n == 2
    fig = plt.figure(figsize=(5.7, 5.1))
    r = [1] * n if two else [1] * NH + [0.13] + [1] * (n - NH)
    gs = fig.add_gridspec(len(r), len(r), width_ratios=r, height_ratios=r, wspace=0.07, hspace=0.07, left=0.245,
                          right=0.985, bottom=0.1, top=0.875)
    pos = [i if two else i + (i >= NH) for i in range(n)]
    t, X = tau[::step], C[:, ::step]
    warnings.filterwarnings("ignore", message="All values for SymLogScale")      # the shaded band lies in the linear part
    for a in range(n):
        for b in range(n):
            ax = fig.add_subplot(gs[pos[a], pos[b]])
            ax.set_facecolor({2: "#f3f5f7", 1: "white", 0: "#fdf4f6"}[(a < NH) + (b < NH)])
            ax.set_yscale("symlog", linthresh=LIN, linscale=0.8); ax.set_ylim(*ylim)
            big = np.abs(X[..., a, b].real.mean(axis=0)).sum() > np.abs(X[..., a, b].imag.mean(axis=0)).sum()
            for Y, col, mk, name, top in ((X.real, RE, "o", "Re", big), (X.imag, IM, "s", "Im", not big)):
                y = Y[..., a, b]
                ax.errorbar(t, y.mean(axis=0), y.std(axis=0, ddof=1) / np.sqrt(len(y)), fmt=mk, ms=4 if two else 2.6, color=col,
                            mfc=col if mk == "o" else "white", mew=0 if mk == "o" else 0.9 if two else 0.7,
                            elinewidth=1 if two else 0.8, label=name, zorder=4 if top else 3)
            ax.axhspan(-LIN, LIN, color=GREY, alpha=0.13, lw=0, zorder=0); ax.axhline(0, color=GREY, lw=0.6, zorder=1)
            ax.set_xlim(-0.8, tau[-1] + tau[1] + 0.6)
            ax.set_xticks(xticks); ax.set_yticks([-1e-2, -1e-4, 0, 1e-4, 1e-2, 1]); ax.yaxis.set_minor_locator(plt.NullLocator())
            ax.grid(True, color="#e4e8ec", lw=0.6); ax.set_axisbelow(True)
            for sp in ax.spines.values():
                sp.set(visible=True, color=FRAME, linewidth=0.8)
            ax.tick_params(length=2.5, labelsize=11 if two else 9, labelbottom=a == n - 1, labelleft=b == 0, color=FRAME)
            if a == 0:
                ax.set_title(names[b], fontsize=16 if two else 14, color=INK, pad=6 if two else 5)
            if b == 0:
                ax.text(-0.3 if two else -0.56, 0.5, names[a], transform=ax.transAxes, ha="right", va="center",
                        fontsize=16 if two else 14, color=INK)
    fig.text(0.615, 0.015, "τκ", ha="center", fontsize=13, color=INK)
    fig.text(0.245, 0.968, title, ha="left", va="center", fontsize=13, color=INK)
    fig.legend(*ax.get_legend_handles_labels(), loc="center right", bbox_to_anchor=(0.995, 0.968), ncol=2, fontsize=13,
               frameon=False, handletextpad=0.1, columnspacing=0.8, markerscale=1.3 if two else 1.8, borderaxespad=0, labelcolor=INK)
    fig.text(0.02, 0.022, r"shaded: linear axis, $|C|<10^{-5}$", ha="left", va="center", fontsize=9, color=GREY)
    return fig


def strips(tau, C, names, title, step, ylim=(2e-6, 3), rlim=0.95, xticks=(0, 10, 20)):
    """2 x 2 as measured: Re C_ab(tau) on a logarithmic axis, below it Im C_ab / Re C_ab on a linear one (jackknife
    errors), every point with its error; C (nbins, Nt, 2, 2)"""
    fig = plt.figure(figsize=(5.7, 5.1))
    gs = fig.add_gridspec(5, 2, height_ratios=[1, 0.36, 0.13, 1, 0.36], wspace=0.07, hspace=0.05, left=0.245, right=0.985,
                          bottom=0.1, top=0.875)
    t, J = tau[::step], tf.jackknife(C[:, ::step])
    for a in range(2):
        for b in range(2):
            ax, ar = fig.add_subplot(gs[3 * a, b]), fig.add_subplot(gs[3 * a + 1, b])
            hole = (a < NH) + (b < NH)
            col, tint = {2: (GREY, "#f3f5f7"), 1: (PURPLE, "white"), 0: (RED, "#fdf4f6")}[hole]
            y, z = C[:, ::step, a, b].mean(axis=0), J[..., a, b]
            kw = dict(fmt="s" if hole == 0 else "o", ms=3.8, color=col, mew=0, elinewidth=1)
            ax.errorbar(t, y.real, tf.jk_err(z.real), **kw)
            ar.errorbar(t, y.imag / y.real, tf.jk_err(z.imag / z.real), **{**kw, "ms": 2.6, "elinewidth": 0.9})
            ar.axhline(0, color=INK, lw=0.7, zorder=1)
            ax.set_yscale("log", nonpositive="clip"); ax.set_ylim(*ylim); ax.set_yticks([1, 1e-2, 1e-4])
            ar.set_ylim(-rlim, rlim); ar.set_yticks([-0.5, 0, 0.5])
            ax.text(0.95, 0.92, "Re $C_{%s%s}$" % ("hT"[a], "hT"[b]), transform=ax.transAxes, ha="right", va="top", fontsize=13, color=INK)
            for x in (ax, ar):
                x.set_facecolor(tint); x.set_xlim(-0.8, tau[-1] + tau[1] + 0.6); x.set_xticks(xticks)
                x.yaxis.set_minor_locator(plt.NullLocator()); x.grid(True, color="#e4e8ec", lw=0.6); x.set_axisbelow(True)
                for sp in x.spines.values():
                    sp.set(visible=True, color=FRAME, linewidth=0.8)
                x.tick_params(length=2.5, labelsize=11 if x is ax else 9, labelbottom=x is ar and a == 1, labelleft=b == 0, color=FRAME)
            ar.tick_params(axis="x", labelsize=11)
            if a == 0:
                ax.set_title(names[b], fontsize=16, color=INK, pad=6)
            if b == 0:
                ax.text(-0.3, 0.5, names[a], transform=ax.transAxes, ha="right", va="center", fontsize=16, color=INK)
                ar.text(-0.3, 0.5, "Im / Re", transform=ar.transAxes, ha="right", va="center", fontsize=11, color=INK)
    fig.text(0.615, 0.015, "τκ", ha="center", fontsize=13, color=INK)
    fig.text(0.245, 0.968, title, ha="left", va="center", fontsize=13, color=INK)
    return fig


def raw(point):
    """(tau, C (nbins, Nt, 4, 4) complex) of OPS as measured, from trion_raw.npz"""
    d = np.load(os.path.join(SCAN, "data", point, "trion_raw.npz"))
    ix = [d["labels"].tolist().index(o) for o, _ in OPS]
    C = d["C"][:, :, ix][..., ix]
    return np.arange(C.shape[1]) * float(d["delta"]), C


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
    p.add_argument("--one-axis", action="store_true", help="only correlator_2x2_one_axis.png (2 x 2, Re and Im on one axis)")
    p.add_argument("--parts", action="store_true", help="only correlator_grid_parts.png (4 x 4, Re and Im on one axis)")
    p.add_argument("--modulus", action="store_true", help="only correlator_grid.png (4 x 4, |C_ab|)")
    a = p.parse_args()
    names = [n for _, n in OPS]
    if a.modulus:
        tau, m, e, full = matrix(a.point)
        figs = [(grid(tau, m, e, names, r"Correlator matrix  $|C_{ab}(\tau)|$", max(1, round(1 / tau[1])),
                      None if full else "preview: off-diagonals only at τκ = 0.5 and 1"), "correlator_grid" + ("" if full else "_preview"))]
    else:
        tau, C = raw(a.point)
        step, two = max(1, round(1 / tau[1])), C[..., :2, :2]
        if a.parts:
            figs = [(measured(tau, C, names, r"Correlators  $C_{ab}(\tau)$", step, (-8e-2, 3)), "correlator_grid_parts")]
        elif a.one_axis:
            figs = [(measured(tau, two, names[:2], r"Correlators  $C_{ab}(\tau)$", step, (-2.5e-2, 3)), "correlator_2x2_one_axis")]
        else:
            figs = [(strips(tau, two, names[:2], r"Correlators  $C_{ab}(\tau)$, as measured", step), "correlator_2x2"),
                    (gevp(a.point), "gevp_correlators")]
    for fig, name in figs:
        out = os.path.join(a.out, name + ".png")
        fig.savefig(out, dpi=200, facecolor="white")
        print("wrote", os.path.normpath(out))


if __name__ == "__main__":
    main()
