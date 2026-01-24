#!/usr/bin/env python3
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from ase import Atoms
from ase.io import read
from ase.neighborlist import neighbor_list, natural_cutoffs


FRAMEWORK_COLOR = "#b8860b"
ADSORBATE_COLOR = "#ff5c5c"
BOND_COLOR = "#8b5a2b"


def load_adsorbates(path):
    if not path:
        return Atoms()
    return read(path)


def plot_unit_cell(ax, cell):
    corners = np.array(
        [
            [0, 0, 0],
            [1, 0, 0],
            [1, 1, 0],
            [0, 1, 0],
            [0, 0, 1],
            [1, 0, 1],
            [1, 1, 1],
            [0, 1, 1],
        ]
    )
    cart = corners @ cell
    edges = [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 4),
        (0, 4),
        (1, 5),
        (2, 6),
        (3, 7),
    ]
    for i, j in edges:
        ax.plot(
            [cart[i, 0], cart[j, 0]],
            [cart[i, 1], cart[j, 1]],
            [cart[i, 2], cart[j, 2]],
            color="#d9777a",
            linewidth=1.0,
            alpha=0.8,
        )


def plot_framework(ax, framework):
    positions = framework.get_positions()
    ax.scatter(
        positions[:, 0],
        positions[:, 1],
        positions[:, 2],
        s=15,
        c=FRAMEWORK_COLOR,
        alpha=0.9,
    )

    cutoffs = natural_cutoffs(framework)
    i_list, j_list = neighbor_list("ij", framework, cutoffs)
    for i, j in zip(i_list, j_list):
        xi, yi, zi = positions[i]
        xj, yj, zj = positions[j]
        ax.plot(
            [xi, xj],
            [yi, yj],
            [zi, zj],
            color=BOND_COLOR,
            linewidth=0.6,
            alpha=0.5,
        )


def plot_adsorbates(ax, adsorbates):
    if len(adsorbates) == 0:
        return
    positions = adsorbates.get_positions()
    ax.scatter(
        positions[:, 0],
        positions[:, 1],
        positions[:, 2],
        s=6,
        c=ADSORBATE_COLOR,
        alpha=0.35,
    )


def main():
    parser = argparse.ArgumentParser(description="Render a GCMC snapshot image.")
    parser.add_argument("--structure", required=True)
    parser.add_argument("--adsorbates", default=None)
    parser.add_argument("--output", required=True)
    parser.add_argument("--title", default="MUM-1 GCMC Snapshot")
    args = parser.parse_args()

    framework = read(Path(args.structure))
    adsorbates = load_adsorbates(args.adsorbates)

    fig = plt.figure(figsize=(7, 6))
    ax = fig.add_subplot(111, projection="3d")

    plot_unit_cell(ax, framework.cell.array)
    plot_framework(ax, framework)
    plot_adsorbates(ax, adsorbates)

    ax.set_title(args.title)
    ax.set_axis_off()
    ax.view_init(elev=18, azim=45)
    ax.set_box_aspect([1, 1, 1])

    fig.tight_layout()
    fig.savefig(args.output, dpi=240)


if __name__ == "__main__":
    main()
