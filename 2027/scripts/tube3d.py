#!/usr/bin/env python3
"""3D images of the simulated nanotubes for trion-tube.qmd.

The geometry is NSL's own tube generator (ppp_tube.py: ideal rolled graphene, a_CC = 1.42 Angstrom), so the picture
shows exactly the lattice that is simulated. Rendering: perspective camera, painter's algorithm (bonds and atoms
drawn back to front in depth bins), depth shading. Bonds across the axial periodic boundary are not drawn.

    python3 tube3d.py                       # writes ../assets/trion-tube/tubes3d.png and tube_cell.png
    python3 tube3d.py --nsl-python PATH     # folder that holds ppp_tube.py
"""
import argparse
import math
import os
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import EllipseCollection, LineCollection
from matplotlib.colors import to_rgb

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "assets", "trion-tube")
NSL_PY = os.path.expanduser("~/Research/GitHub/NSL/.claude/worktrees/trion/Executables/PPP/python")

INK = "#1f2933"         # text
FRONT = "#33475b"       # atoms nearest the viewer
BACK = "#d5dbe1"        # atoms farthest away
ACCENT = "#c8553d"      # one translational cell


def camera(pos, yaw, pitch, dist):
    """world (x, y, z = axis) -> screen (u, v), depth w (larger = nearer), perspective scale s"""
    x, y, z = pos.T
    u, v, w = z, y, x                                   # axis horizontal, viewer on +x
    ca, sa = math.cos(yaw), math.sin(yaw)
    u, w = u * ca + w * sa, -u * sa + w * ca            # yaw about the vertical
    cp, sp = math.cos(pitch), math.sin(pitch)
    v, w = v * cp - w * sp, v * sp + w * cp             # pitch: look slightly from above
    s = dist / (dist - w)
    radial = x * ca * cp + y * sp                       # front/back of the cylinder, without the axial part
    return u * s, v * s, w, s, radial


def shade(c0, c1, t):
    c0, c1 = np.array(to_rgb(c0)), np.array(to_rgb(c1))
    return c0[None, :] * (1 - t[:, None]) + c1[None, :] * t[:, None]


def draw_tube(ax, tube, yaw, pitch, dist, atom_r=0.32, bond_w=1.6, nbins=80, accent_cell=None, axial_fade=0.25):
    pos = tube.positions - np.array([0.0, 0.0, tube.L / 2])          # centre the tube
    u, v, w, s, radial = camera(pos, yaw, pitch, dist)
    bonds = np.array([b for b in tube.bonds if abs(tube.z[b[0]] - tube.z[b[1]]) < 3.0])   # no wrap-around bonds
    depth_a = (w - w.min()) / (w.max() - w.min())                     # draw order: 0 far, 1 near
    wb = 0.5 * (w[bonds[:, 0]] + w[bonds[:, 1]])
    depth_b = (wb - w.min()) / (w.max() - w.min())
    zn = 1 - (pos[:, 2] - pos[:, 2].min()) / np.ptp(pos[:, 2])        # 1 at the near (left) end
    rn = (radial - radial.min()) / np.ptp(radial)                     # 1 on the front wall
    tone_a = (1 - axial_fade) * rn + axial_fade * zn                  # shading: mostly front/back
    tone_b = 0.5 * (tone_a[bonds[:, 0]] + tone_a[bonds[:, 1]])

    Lc = tube.L / tube.cells
    cell = np.minimum((tube.z // Lc).astype(int), tube.cells - 1)
    front = np.where(cell == accent_cell, 1, 0) if accent_cell is not None else np.zeros_like(cell)

    edges = np.linspace(0, 1, nbins + 1)
    for k in range(nbins):
        lo, hi = edges[k], edges[k + 1]
        sel = (depth_b >= lo) & ((depth_b < hi) | (k == nbins - 1))
        if sel.any():
            bb = bonds[sel]
            segs = np.stack([np.stack([u[bb[:, 0]], v[bb[:, 0]]], 1), np.stack([u[bb[:, 1]], v[bb[:, 1]]], 1)], 1)
            t = tone_b[sel]
            col = shade(BACK, FRONT, t ** 1.3)
            acc = front[bb[:, 0]] & front[bb[:, 1]]
            col[acc == 1] = shade("#f0d3cc", ACCENT, t[acc == 1] ** 1.3)
            lw = bond_w * 0.5 * (s[bb[:, 0]] + s[bb[:, 1]])
            ax.add_collection(LineCollection(segs, colors=col, linewidths=lw, capstyle="round", zorder=2 * k))
        sel = (depth_a >= lo) & ((depth_a < hi) | (k == nbins - 1))
        if sel.any():
            t = tone_a[sel]
            col = shade(BACK, FRONT, t ** 1.3)
            acc = front[sel] == 1
            col[acc] = shade("#f0d3cc", ACCENT, t[acc] ** 1.3)
            d = 2 * atom_r * s[sel]
            ax.add_collection(EllipseCollection(d, d, np.zeros_like(d), units="xy", offsets=np.stack([u[sel], v[sel]], 1),
                                                offset_transform=ax.transData, facecolors=col, edgecolors="white",
                                                linewidths=0.4, zorder=2 * k + 1))
    return u, v, s


def tubes_figure(Tube, path, cells=3):
    specs = [(7, 5), (7, 6)]
    fig, axes = plt.subplots(len(specs), 1, figsize=(13, 3.6))
    for ax, (n, m) in zip(axes, specs):
        tube = Tube(n, m, cells=cells)
        u, v, s = draw_tube(ax, tube, yaw=math.radians(9), pitch=math.radians(12), dist=260.0, accent_cell=1)
        ax.set_aspect("equal")
        ax.set_xlim(u.min() - 1.0, u.max() + 1.0)
        ax.set_ylim(v.min() - 1.0, v.max() + 1.0)
        ax.axis("off")
        d = 2 * tube.R / 10
        ax.text(-0.01, 0.5, f"({n},{m})", transform=ax.transAxes, ha="right", va="center", fontsize=20,
                color=INK, fontweight="bold")
        ax.text(1.01, 0.5, f"d = {d:.2f} nm\n{cells} cells, L = {tube.L / 10:.1f} nm\n{tube.Nx} atoms",
                transform=ax.transAxes, ha="left", va="center", fontsize=14, color=INK, linespacing=1.4)
    fig.subplots_adjust(left=0.07, right=0.83, top=0.98, bottom=0.02, hspace=0.15)
    fig.savefig(path, dpi=200, facecolor="white")
    plt.close(fig)


def cell_figure(Tube, path, n=7, m=5):
    tube = Tube(n, m, cells=1)
    fig, ax = plt.subplots(figsize=(8, 4.2))
    u, v, s = draw_tube(ax, tube, yaw=math.radians(32), pitch=math.radians(16), dist=70.0, atom_r=0.34, bond_w=2.4)
    ax.set_aspect("equal")
    ax.set_xlim(u.min() - 0.6, u.max() + 0.6)
    ax.set_ylim(v.min() - 0.6, v.max() + 0.6)
    ax.axis("off")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01)
    fig.savefig(path, dpi=200, facecolor="white")
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--nsl-python", default=NSL_PY, help="folder that holds ppp_tube.py")
    p.add_argument("--out", default=OUT)
    a = p.parse_args()
    sys.path.insert(0, a.nsl_python)
    from ppp_tube import Tube
    os.makedirs(a.out, exist_ok=True)
    tubes_figure(Tube, os.path.join(a.out, "tubes3d.png"))
    cell_figure(Tube, os.path.join(a.out, "tube_cell.png"))
    print("wrote", os.path.join(a.out, "tubes3d.png"), os.path.join(a.out, "tube_cell.png"))


if __name__ == "__main__":
    main()
