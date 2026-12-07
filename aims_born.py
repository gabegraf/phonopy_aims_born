#!/usr/bin/env python
"""
Construction of the BORN file via finite-difference polarization
calculations using FHI-aims.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass, field
import re

import numpy as np
import yaml
import phonopy
from phonopy.structure.atoms import PhonopyAtoms
from phonopy.structure.symmetry import Symmetry
from phonopy.interface.aims import write_aims
from pyfhiaims import AimsStdout


DISPLACEMENT_DTYPE = np.dtype([("atom", "i4"), ("disp", "f8", (3,))])

DEFAULT_DIRECTIONS = np.array(
    [
        [1, 0, 0],
        [-1, 0, 0],
        [0, 1, 0],
        [0, -1, 0],
        [0, 0, 1],
        [0, 0, -1],
    ],
    dtype=float,
)


def get_options() -> argparse.Namespace:
    """Parse command-line options."""
    parser = argparse.ArgumentParser(
        description=(
            "Construction of the BORN file via finite-difference "
            "polarization calculations using FHI-aims."
        )
    )
    parser.add_argument(
        "-d",
        "--create-displacements",
        action="store_true",
        help="Create the displaced structures for the finite-difference "
        "polarization calculations.",
    )
    parser.add_argument(
        "-c",
        "--create-born",
        action="store_true",
        help="Create the BORN file from the polarization calculations.",
    )
    parser.add_argument(
        "-a",
        "--amplitude",
        type=float,
        default=0.01,
        help="Amplitude of the displacements in Angstrom (default: 0.01).",
    )
    parser.add_argument(
        "-f",
        "--phonopy-filename",
        default="phonopy_disp.yaml",
        help="Phonopy file to read primitive cell from "
        "(default: phonopy_disp.yaml)",
    )
    parser.add_argument(
        "-e",
        "--epsilon",
        help="FHI-aims aims.out with the dielectric tensor, "
        "calculated in the primitive cell.",
    )
    parser.add_argument(
        "-p",
        "--polarizations",
        nargs="*",
        help="FHI-aims aims.out files with the polarization calculated "
        "in the displaced cells, in the same order as the displaced "
        "geometry.in file indices.",
    )
    parser.add_argument(
        "-n",
        "--nac-filename",
        default="aims_nac.yaml",
        help="Path to the displacement log file (default: aims_nac.yaml)",
    )
    parser.add_argument(
        "-o",
        "--born-filename",
        default="BORN",
        help="Output path for the BORN file (default: BORN)",
    )
    return parser.parse_args()


def load_primitive_cell(phonopy_filename: str) -> PhonopyAtoms:
    return phonopy.load(phonopy_filename).primitive

@dataclass
class DisplacementDataset:
    """
    Holds everything needed to go from a primitive cell to a BORN file:
    the displaced-structure bookkeeping, the resulting polarizations,
    and the dielectric tensor.
    """

    volume: float # m^3
    displacements: np.ndarray  # structured array, dtype=DISPLACEMENT_DTYPE
    dielectric_tensor: np.ndarray | None = None
    polarizations: np.ndarray | None = None  # shape (N, 3), filled in later

    def __len__(self) -> int:
        return len(self.displacements)

    # ---- construction -----------------------------------------------

    @classmethod
    def from_phonopy(
        cls,
        structure: PhonopyAtoms,
        amplitude: float = 0.01,
        directions: np.ndarray = DEFAULT_DIRECTIONS,
    ) -> "DisplacementDataset":
        """
        Build the dataset and write out geometry.in-dielectric plus one
        geometry.in-NNN per displaced structure, for the symmetry-unique
        atoms only.
        """
        symmetry = Symmetry(structure)
        unique_atom_indices = symmetry.get_independent_atoms()
        write_aims(filename="geometry.in-dielectric", atoms=structure)

        records = []

        i = 1
        for atom_idx in unique_atom_indices:
            for direction in directions:
                disp = direction * amplitude

                displaced = structure.copy()
                new_positions = displaced.positions.copy()
                new_positions[atom_idx] += disp
                displaced.positions = new_positions

                write_aims(filename=f"geometry.in-{i:03d}", atoms=displaced)
                records.append((int(atom_idx), disp))
                i += 1

        displacements = np.array(records, dtype=DISPLACEMENT_DTYPE)

        volume = structure.volume * 1e-30  # Angstrom^3 -> m^3

        return cls(volume=volume, displacements=displacements)

    # ---- serialization -------------------------------------------------

    def to_yaml(self, path: str = "aims_nac.yaml") -> None:
        data = {
            "volume": self.volume,
            "displacements": [
                {"atom": int(rec["atom"]), "displacement": rec["disp"].tolist()}
                for rec in self.displacements
            ],
        }
        with open(path, "w") as f:
            yaml.dump(data, f, sort_keys=False, default_flow_style=None)

    @classmethod
    def from_yaml(cls, path: str = "aims_nac.yaml") -> "DisplacementDataset":
        with open(path, "r") as f:
            data = yaml.safe_load(f)

        records = [
            (entry["atom"], entry["displacement"]) for entry in data["displacements"]
        ]
        displacements = np.array(records, dtype=DISPLACEMENT_DTYPE)
        return cls(volume=data["volume"], displacements=displacements)


    # ---- populating from FHI-aims output --------------------------------

    def add_polarizations_and_dielectric(
        self, dielectric_filename: str, polarization_filenames: list[str]
    ) -> None:
        try:
            self.dielectric_tensor = parse_dielectric_tensor(dielectric_filename)
            if not type(self.dielectric_tensor) is np.ndarray or self.dielectric_tensor.shape != (3, 3):
                raise ValueError("Dielectric tensor is not a 3x3 array.")
        except Exception as e:
            print(f"Warning: could not parse dielectric tensor. Skipping. Error: {e}")

        n_expected = len(self.displacements)
        n_received = len(polarization_filenames)
        assert n_received == n_expected, (
            f"Received {n_received} polarization files, "
            f"expected {n_expected}."
        )

        polarizations = np.empty((n_expected, 3), dtype=float)
        for i, path in enumerate(polarization_filenames):
            polarizations_dict = AimsStdout(stdout_file=path).results.get("polarization")
            polarizations[i] = np.array(list(polarizations_dict.values()))
        self.polarizations = polarizations

    # ---- physics ---------------------------------------------------------

    def calculate_BEC(self) -> np.ndarray:
        """
        Born effective charge tensor per atom, via central differences of
        the polarization with respect to atomic displacement:

            Z*_ij(atom) = (V / e) * dP_i / du_j

        Each unique atom must have been displaced by +/-amplitude along x, y, and z (6 rows in `displacements`), matching DEFAULT_DIRECTIONS.
        """
        if self.polarizations is None:
            raise ValueError(
                "No polarizations loaded — call add_polarizations_and_dielectric first."
            )

        ELEMENTARY_CHARGE = 1.602176634e-19 # C/m^2
        ANSTROM_TO_METER = 1e-10 # m

        atoms = self.displacements["atom"]
        unique_atoms = np.unique(atoms)

        bec = {}
        for atom in unique_atoms:
            mask = atoms == atom
            atom_disps = self.displacements["disp"][mask]
            atom_pols = self.polarizations[mask]

            Z = np.zeros((3, 3))
            for j in range(3):  # displacement direction (x, y, z)
                plus_mask = atom_disps[:, j] > 0
                minus_mask = atom_disps[:, j] < 0

                assert len(atom_disps[plus_mask]) == 1, (
                    f"Expected one positive displacement for atom {atom} along axis {j}, "
                    f"found {len(atom_disps[plus_mask])}."
                )
                assert len(atom_disps[minus_mask]) == 1, (
                    f"Expected one negative displacement for atom {atom} along axis {j}, "
                    f"found {len(atom_disps[minus_mask])}."
                )

                if not plus_mask.any() or not minus_mask.any():
                    continue  # this atom wasn't displaced along axis j

                du = (atom_disps[plus_mask, j][0] - atom_disps[minus_mask, j][0]) * ANSTROM_TO_METER  # convert Angstrom to meters
                dP = atom_pols[plus_mask][0] - atom_pols[minus_mask][0]  # (3,)

                Z[:, j] = (self.volume / ELEMENTARY_CHARGE) * dP / du

            bec[int(atom)] = Z

        return bec

    def write_born_file(self, path: str = "BORN") -> None:
        """Write a phonopy-format BORN file: scale factor, dielectric
        tensor, then one Born effective charge tensor per atom."""
        #if self.dielectric_tensor is None:
            #raise ValueError("Dielectric tensor not set.")

        bec = self.calculate_BEC()

        with open(path, "w") as f:
            f.write("14.399652\n")
            if self.dielectric_tensor is None:
                f.write("SKIPPED DIELECTRIC TENSOR\n")
            else:
                f.write(" ".join(f"{x:.8f}" for x in self.dielectric_tensor.flatten()))
                f.write("\n")
            for atom in sorted(bec):
                f.write(" ".join(f"{x:.8f}" for x in bec[atom].flatten()))
                f.write("\n")

def parse_dielectric_tensor(aims_out_file: str) -> np.ndarray:
        """
        Parse the dielectric tensor from an FHI-aims output file.

        Parameters
        ----------
        aims_out_file : str
            Path to the FHI-aims output file.

        Returns
        -------
        np.ndarray
            The dielectric tensor as a 3x3 numpy array.
        """
        with open(aims_out_file, 'r') as f:
            content = f.read()

        # Regular expression to find the dielectric tensor block
        pattern = r"DFPT for dielectric_constant:--->  # PARSE DFPT_dielectric_tensor"
        match = re.search(pattern, content)

        # If the pattern is found, extract the following lines for the tensor
        if match:
            # Next three lines after the match contain the tensor values
            start_index = match.end()
            tensor_lines = content[start_index:].strip().splitlines()[:3]

            # Extract the 3x3 tensor values
            tensor_values = []
            for line in tensor_lines:
                values = [float(x) for x in line.split()]
                tensor_values.append(values)

            # Convert to numpy array and return
            dielectric_tensor = np.array(tensor_values)
            return dielectric_tensor
        else:
            raise ValueError("Dielectric tensor not found in the output file.")


def main() -> None:
    args = get_options()

    if args.create_displacements:
        structure = load_primitive_cell(args.phonopy_filename)
        dataset = DisplacementDataset.from_phonopy(structure, amplitude=args.amplitude)
        dataset.to_yaml(args.nac_filename)
        print(f"Wrote {len(dataset)} displaced structures and {args.nac_filename}")

    elif args.create_born:
        if not args.epsilon or not args.polarizations:
            raise SystemExit("--create-born requires both --epsilon and --polarizations")

        dataset = DisplacementDataset.from_yaml(args.nac_filename)
        dataset.add_polarizations_and_dielectric(args.epsilon, args.polarizations)
        dataset.write_born_file(args.born_filename)
        print(f"Wrote {args.born_filename}")

    else:
        raise SystemExit("Specify either --create-displacements or --create-born")


if __name__ == "__main__":
    main()
