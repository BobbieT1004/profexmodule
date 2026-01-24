#!/usr/bin/env python3
import argparse
from collections import Counter
from pathlib import Path

from ase.io import read, write


def main():
    parser = argparse.ArgumentParser(description="Validate and rewrite a CIF structure.")
    parser.add_argument("--structure", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    structure = read(Path(args.structure))
    counts = Counter(atom.symbol for atom in structure)

    cell = structure.cell
    lengths = cell.lengths()
    angles = cell.angles()

    print("Cell lengths (A):", ", ".join(f"{val:.3f}" for val in lengths))
    print("Cell angles (deg):", ", ".join(f"{val:.3f}" for val in angles))
    print("Atom counts:")
    for element, count in sorted(counts.items()):
        print(f"  {element}: {count}")

    write(Path(args.output), structure)


if __name__ == "__main__":
    main()
