# MUM-1 GCMC workflow (native)

This folder provides a **native GCMC workflow** for running adsorption isotherm simulations
in the MUM-1 zeolite framework for CO2, CH4, or N2 **without RASPA**. It uses a lightweight
single-site Lennard-Jones model and a fixed framework from the MUM-1 paper (CIF).

> **Important:** The MUM-1 CIF from the paper is not bundled in this repo.
> Add the CIF from the publication to `gcmc/structure/mum-1.cif` before running.

## 1) Add the MUM-1 structure

1. Create `gcmc/structure/` and place the CIF from the paper as:
   ```
   gcmc/structure/mum-1.cif
   ```
2. (Optional) Normalize the structure and write out a CIF for VESTA:
   ```
   python gcmc/scripts/validate_structure.py \
     --structure gcmc/structure/mum-1.cif \
     --output gcmc/structure/mum-1_checked.cif
   ```
   This prints basic stats (cell parameters, atom counts) and writes a cleaned CIF.

## 2) Install requirements

```
pip install -r gcmc/requirements.txt
```

## 3) Configure the isotherm

Update `gcmc/config/isotherm.yaml` with:
- gas (CO2 / CH4 / N2)
- temperature and pressure list
- move probabilities and step sizes
- Lennard-Jones parameters

## 4) Run a native GCMC isotherm

```
python gcmc/scripts/run_isotherm.py \
  --config gcmc/config/isotherm.yaml \
  --structure gcmc/structure/mum-1.cif \
  --output gcmc/output/co2_isotherm
```

This runs a simple, native GCMC engine (no external solver) and aggregates the results
into a CSV.

## 5) Plot the isotherm

```
python gcmc/scripts/plot_isotherm.py \
  --input gcmc/output/co2_isotherm/isotherm.csv \
  --output gcmc/output/co2_isotherm/isotherm.png
```

## 6) Render a snapshot image (framework + adsorbates)

Use the GCMC snapshot positions for visualization:

```
python gcmc/scripts/render_snapshot.py \
  --structure gcmc/structure/mum-1.cif \
  --adsorbates gcmc/output/co2_isotherm/adsorbates.xyz \
  --output gcmc/output/co2_isotherm/snapshot.png
```

The output is a 3D image with a unit-cell box and dense adsorbate dots,
matching the style of the reference image.

## Notes

- The native engine is a lightweight model intended for exploratory runs, not a full
  reproduction of published GCMC force fields.
- If you need higher fidelity (e.g., multi-site molecules, Ewald charges), extend the
  force field definitions in the config and simulation code.
