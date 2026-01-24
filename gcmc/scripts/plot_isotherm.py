#!/usr/bin/env python3
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description="Plot a GCMC isotherm.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--title", default="GCMC Isotherm")
    args = parser.parse_args()

    data = pd.read_csv(Path(args.input))
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(data["pressure_bar"], data["loading_molkg"], marker="o")
    ax.set_xlabel("Pressure [bar]")
    ax.set_ylabel("Loading [mol/kg framework]")
    ax.set_title(args.title)
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(args.output, dpi=200)


if __name__ == "__main__":
    main()
