# phonopy_aims_born

`aims_born.py` generates a Phonopy `BORN` file using finite-difference polarization calculations from FHI-aims. It has three stages: generate displaced primitive-cell geometries, run FHI-aims on those geometries, then collect the dielectric tensor and polarizations to calculate the Born effective charges (BECs). It handles stages 1 and 3, and you handle stage 2.

## Requirements

- Python 3.10 or newer.
- Python packages: NumPy, PyYAML, Phonopy, and `pyfhiaims`.
- FHI-aims installed and configured, including a usable `control.in` and the normal runtime resources for your calculations. The script does **not** run FHI-aims; you run the calculations yourself.
- A Phonopy YAML file that `phonopy.load()` can read and that contains the primitive cell (by default, `phonopy_disp.yaml`).

Install the Python dependencies in the environment you will use to run the script, for example:

```sh
python -m pip install numpy PyYAML phonopy pyfhiaims
```

## Workflow

Run commands from a working directory where you want the generated geometries and output files. Keep the generated `aims_nac.yaml` (or your chosen `--nac-filename`) unchanged between the two stages.

### 1. Generate geometries

```sh
python aims_born.py --create-displacements \
  --phonopy-filename phonopy_disp.yaml \
  --amplitude 0.01 \
  --nac-filename aims_nac.yaml
```

This reads the primitive cell from the Phonopy file and writes:

- `geometry.in-dielectric`: the undisplaced primitive cell, for the dielectric-tensor calculation.
- `geometry.in-001`, `geometry.in-002`, etc.: displaced geometries.
- `aims_nac.yaml`: records the primitive-cell volume and the displacement associated with each numbered geometry. Pass the same file to the second stage.

The default amplitude is 0.01 Å. For each symmetry-independent atom, the script makes six geometries in this order: +x, -x, +y, -y, +z, -z. The number of displacement geometries is therefore six times the number of symmetry-independent atoms.

### 2. Run FHI-aims

Run FHI-aims on `geometry.in-dielectric` and on every numbered displaced geometry. For each run, use that geometry as `geometry.in` in its calculation directory and save the FHI-aims output (commonly `aims.out`) under a unique filename. Use equivalent calculation settings for all runs. Calculate the high-frequency dielectric tensor using the `DFPT dielectric` keyword. An example `control.in` is shown here:

```
xc                 pbe
spin               none
relativistic       atomic_zora scalar

k_grid {ADD K-GRID}

sc_accuracy_rho 1d-6

dfpt_sc_accuracy_dm 1.0d-4
DFPT dielectric
```

Next, calculate the polarization values via the Berry-phase formalism along each reciprocal lattice vector using the `output polarization` keyword. Your sampling grids for this calculation should be denser than the general k-grid. For each sampling k-grid, the direction of measurement should also be sampled with a higher density than the other two. See the FHI-aims manual for more details. These sampling grids must be check for convergence with respect to the final Born Effective Charges. An example control.in is shown here:

```
  xc                 pbe
  spin               none
  relativistic       atomic_zora scalar
  vdw_correction_hirshfeld_alkali

  k_grid {ADD K-GRID}

sc_accuracy_rho 1d-6

output polarization 1 {ADD SAMPLING GRID 1}
output polarization 2 {ADD SAMPLING GRID 2}
output polarization 3 {ADD SAMPLING GRID 3}
```

**NOTE:** If polarization values are reported modulo a polarization quantum, check that they are on a consistent branch across all displaced calculations: this script differences the reported values directly and does not attempt to unwrap them (at present).

### 3. Create the BORN file

Provide the dielectric output and one polarization output for every generated displacement, in the same order as the numbered geometries (001, 002, ...):

```sh
python aims_born.py --create-born \
  --nac-filename aims_nac.yaml \
  --epsilon dielectric/aims.out \
  --born-filename BORN \
  --polarizations displaced-*/aims.out  # (assuming they are labelled displaced-001, displaced-002, etc.)
```

Replace the example polarization paths with **all** the displaced-run output paths, in exact geometry-number order. The script checks that the number of polarization files matches the displacement log. It writes the Phonopy-format output to `BORN` unless `--born-filename` specifies another path. The file starts with the scale factor and dielectric tensor, followed by one flattened 3 x 3 BEC tensor per displaced symmetry-independent atom.

**Check the BEC count and atom ordering before using the result:** the current implementation calculates tensors for the symmetry-independent atoms only; it does not expand them to all atoms in the primitive cell using symmetry. This follows Phonopy's BORN file convention.

## Command-line options

| Option | Meaning | Default |
| --- | --- | --- |
| `-d`, `--create-displacements` | Generate geometries and the displacement log. | — |
| `-c`, `--create-born` | Read FHI-aims outputs and write the BORN file. | — |
| `-a`, `--amplitude` | Displacement magnitude in Angstrom. | `0.01` |
| `-f`, `--phonopy-filename` | Phonopy YAML input used to load the primitive cell. | `phonopy_disp.yaml` |
| `-e`, `--epsilon` | FHI-aims output for the undisplaced primitive-cell dielectric tensor. | Required with `-c` |
| `-p`, `--polarizations` | FHI-aims outputs for displaced cells, in geometry-number order. | Required with `-c` |
| `-n`, `--nac-filename` | Displacement-log YAML path, read or written depending on the stage. | `aims_nac.yaml` |
| `-o`, `--born-filename` | BORN output path. | `BORN` |

Use exactly one stage flag (`-d` or `-c`) per invocation. The dielectric and polarization calculations must be complete before running `-c`.
