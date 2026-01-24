#!/usr/bin/env python3
import argparse
import csv
import math
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import yaml
from ase.data import atomic_masses, atomic_numbers
from ase.io import read, write


BOLTZMANN_KJ = 0.008314462618  # kJ/mol/K


@dataclass
class LJParams:
    sigma: float
    epsilon_k: float


@dataclass
class MoveProbabilities:
    insert: float
    delete: float
    translate: float


@dataclass
class ForceField:
    cutoff: float
    framework_params: dict
    default_params: LJParams
    gas_params: LJParams
    mu_reference: float
    reference_pressure: float


def load_forcefield(config):
    ff = config["forcefield"]
    framework_params = {}
    for element, params in ff["framework_atom_parameters"].items():
        framework_params[element] = LJParams(
            sigma=params["sigma_angstrom"],
            epsilon_k=params["epsilon_k"],
        )
    default_params = LJParams(
        sigma=ff["default_atom_parameters"]["sigma_angstrom"],
        epsilon_k=ff["default_atom_parameters"]["epsilon_k"],
    )
    gas_params = LJParams(
        sigma=ff["gas_parameters"][config["gas"]]["sigma_angstrom"],
        epsilon_k=ff["gas_parameters"][config["gas"]]["epsilon_k"],
    )
    return ForceField(
        cutoff=ff["cutoff_angstrom"],
        framework_params=framework_params,
        default_params=default_params,
        gas_params=gas_params,
        mu_reference=ff["mu_reference_kjmol"],
        reference_pressure=ff["reference_pressure_bar"],
    )


def gas_display_symbol(gas_name):
    return {"CO2": "C", "CH4": "C", "N2": "N"}.get(gas_name, "X")


def framework_molar_mass(framework):
    counts = Counter(atom.symbol for atom in framework)
    total = 0.0
    for element, count in counts.items():
        mass = atomic_masses[atomic_numbers[element]]
        total += mass * count
    return total


def minimum_image(delta_frac):
    return delta_frac - np.round(delta_frac)


def compute_lj_energy(r, sigma, epsilon_k):
    if r <= 0:
        return 0.0
    sr6 = (sigma / r) ** 6
    sr12 = sr6 * sr6
    return 4.0 * epsilon_k * (sr12 - sr6)


def framework_energy(framework_frac, framework_elements, adsorbate_frac, cell, ff):
    delta_frac = minimum_image(framework_frac - adsorbate_frac)
    deltas = delta_frac @ cell
    distances = np.linalg.norm(deltas, axis=1)
    energy = 0.0
    for dist, element in zip(distances, framework_elements):
        if dist > ff.cutoff:
            continue
        params = ff.framework_params.get(element, ff.default_params)
        sigma = 0.5 * (params.sigma + ff.gas_params.sigma)
        epsilon = math.sqrt(params.epsilon_k * ff.gas_params.epsilon_k)
        energy += compute_lj_energy(dist, sigma, epsilon)
    return energy


def adsorbate_pair_energy(adsorbate_frac, new_frac, cell, ff):
    if len(adsorbate_frac) == 0:
        return 0.0
    delta_frac = minimum_image(adsorbate_frac - new_frac)
    deltas = delta_frac @ cell
    distances = np.linalg.norm(deltas, axis=1)
    energy = 0.0
    for dist in distances:
        if dist > ff.cutoff:
            continue
        energy += compute_lj_energy(dist, ff.gas_params.sigma, ff.gas_params.epsilon_k)
    return energy


def particle_energy(framework_frac, framework_elements, adsorbate_frac, new_frac, cell, ff):
    return framework_energy(framework_frac, framework_elements, new_frac, cell, ff) + adsorbate_pair_energy(
        adsorbate_frac, new_frac, cell, ff
    )


def sample_move(rand, move_probs):
    if rand < move_probs.insert:
        return "insert"
    if rand < move_probs.insert + move_probs.delete:
        return "delete"
    return "translate"


def acceptance_insert(beta, mu, volume, n_ads, delta_e):
    return min(1.0, (volume / (n_ads + 1)) * math.exp(beta * (mu - delta_e)))


def acceptance_delete(beta, mu, volume, n_ads, delta_e):
    return min(1.0, (n_ads / volume) * math.exp(beta * (-mu - delta_e)))


def chemical_potential_kjmol(ff, temperature_k, pressure_bar):
    if pressure_bar <= 0:
        return ff.mu_reference
    return ff.mu_reference + BOLTZMANN_KJ * temperature_k * math.log(
        pressure_bar / ff.reference_pressure
    )


def run_gcmc(framework, framework_elements, config, ff, output_dir, rng):
    sim = config["simulation"]
    temperature_k = sim["temperature_k"]
    beta = 1.0 / (BOLTZMANN_KJ * temperature_k)
    cell = framework.cell.array
    volume = abs(np.linalg.det(cell))

    move_probs = MoveProbabilities(
        insert=sim["moves"]["insert_probability"],
        delete=sim["moves"]["delete_probability"],
        translate=sim["moves"]["translate_probability"],
    )
    translate_max = sim["translate_max_angstrom"]

    pressures = sim["pressures_bar"]
    results = []

    framework_frac = np.linalg.solve(cell.T, framework.get_positions().T).T

    for pressure in pressures:
        mu = chemical_potential_kjmol(ff, temperature_k, pressure)
        adsorbate_frac = np.empty((0, 3))

        for _ in range(sim["cycles"]):
            move = sample_move(rng.random(), move_probs)
            n_ads = len(adsorbate_frac)

            if move == "insert":
                trial_frac = rng.random(3)
                delta_e = particle_energy(
                    framework_frac, framework_elements, adsorbate_frac, trial_frac, cell, ff
                )
                if rng.random() < acceptance_insert(beta, mu, volume, n_ads, delta_e):
                    adsorbate_frac = np.vstack([adsorbate_frac, trial_frac])
            elif move == "delete" and n_ads > 0:
                idx = rng.integers(n_ads)
                trial_frac = adsorbate_frac[idx]
                remaining = np.delete(adsorbate_frac, idx, axis=0)
                delta_e = -particle_energy(
                    framework_frac, framework_elements, remaining, trial_frac, cell, ff
                )
                if rng.random() < acceptance_delete(beta, mu, volume, n_ads, delta_e):
                    adsorbate_frac = remaining
            elif move == "translate" and n_ads > 0:
                idx = rng.integers(n_ads)
                old_frac = adsorbate_frac[idx]
                trial_cart = old_frac @ cell + rng.uniform(-translate_max, translate_max, size=3)
                trial_frac = (trial_cart @ np.linalg.inv(cell)) % 1.0
                remaining = np.delete(adsorbate_frac, idx, axis=0)
                delta_e_new = particle_energy(
                    framework_frac, framework_elements, remaining, trial_frac, cell, ff
                )
                delta_e_old = particle_energy(
                    framework_frac, framework_elements, remaining, old_frac, cell, ff
                )
                if rng.random() < min(1.0, math.exp(-beta * (delta_e_new - delta_e_old))):
                    adsorbate_frac[idx] = trial_frac

        output_dir.mkdir(parents=True, exist_ok=True)
        adsorbate_path = output_dir / "adsorbates.xyz"
        adsorbate_cart = adsorbate_frac @ cell
        if len(adsorbate_cart) > 0:
            symbol = gas_display_symbol(config["gas"])
            write(adsorbate_path, symbols=symbol, positions=adsorbate_cart, format="xyz")

        framework_mass = framework_molar_mass(framework)
        loading = (len(adsorbate_frac) * 1000.0) / framework_mass if framework_mass else 0.0

        results.append(
            {
                "pressure_bar": pressure,
                "loading_molkg": loading,
                "final_count": len(adsorbate_frac),
            }
        )

    return results


def main():
    parser = argparse.ArgumentParser(description="Run a native GCMC isotherm series.")
    parser.add_argument("--config", required=True)
    parser.add_argument("--structure", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    config = yaml.safe_load(Path(args.config).read_text())
    output_dir = Path(args.output)
    output_dir.mkdir(parents=True, exist_ok=True)

    framework = read(Path(args.structure))
    framework_elements = [atom.symbol for atom in framework]

    ff = load_forcefield(config)
    rng = np.random.default_rng(config["simulation"]["random_seed"])

    results = run_gcmc(framework, framework_elements, config, ff, output_dir, rng)

    csv_path = output_dir / "isotherm.csv"
    with csv_path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["pressure_bar", "loading_molkg", "final_count"],
        )
        writer.writeheader()
        writer.writerows(results)


if __name__ == "__main__":
    main()
