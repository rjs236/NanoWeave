"""Canonical B-DNA 3D duplex PDB builder for sequence-designed DNA nanocarriers.

Constructs a double-stranded B-DNA helix (helical rise = 3.38 A, twist = 36.0 deg)
with Amber-compatible heavy atom naming (DA, DT, DG, DC) and non-clashing
Watson-Crick base-pair spacing so the generated PDB can be inspected in 3Dmol.js
and energy-minimized with OpenMM Amber14 + GBn2.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np


COMPLEMENT = {"A": "T", "T": "A", "G": "C", "C": "G"}
RESIDUE_MAP = {"A": "DA", "T": "DT", "G": "DG", "C": "DC"}


def _rot_z(coords: np.ndarray, angle_rad: float) -> np.ndarray:
    c, s = math.cos(angle_rad), math.sin(angle_rad)
    mat = np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])
    return coords @ mat.T


def _rot_x_180(coords: np.ndarray) -> np.ndarray:
    """Rotate 180 degrees around the X-axis to obtain the antiparallel complementary strand."""
    mat = np.array([[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]])
    return coords @ mat.T


def _nucleotide_local_atoms(base: str) -> list[tuple[str, np.ndarray]]:
    """Return heavy atom (name, xyz) pairs for a canonical nucleotide in local B-DNA frame.

    Bases occupy y in [-4.0, -1.4] on Chain A; rotating Chain B by 180 deg around X
    places the complementary base in y in [+1.4, +4.0], leaving ~2.8 A Watson-Crick
    hydrogen-bond spacing across y = 0.
    """
    backbone = [
        ("P", np.array([-2.50, -8.30, -1.70])),
        ("OP1", np.array([-3.75, -8.90, -2.20])),
        ("OP2", np.array([-1.50, -9.35, -1.45])),
        ("O5'", np.array([-2.05, -7.20, -0.65])),
        ("C5'", np.array([-0.80, -6.65, -0.30])),
        ("C4'", np.array([-0.55, -6.20, 1.10])),
        ("O4'", np.array([-0.60, -4.80, 1.15])),
        ("C1'", np.array([0.25, -4.40, 0.05])),
        ("C3'", np.array([0.80, -6.65, 1.55])),
        ("C2'", np.array([1.25, -5.30, 0.95])),
        ("O3'", np.array([1.95, -7.15, 1.35])),
    ]

    # Glycosidic N9/N1 at (0.25, -2.95, 0.05) -> 1.45 A from C1'(0.25, -4.40, 0.05).
    # Note: Purine/Pyrimidine Watson-Crick edge reaches y ~ -1.40 so Chain A & B pair across y = 0.
    if base == "A":
        base_atoms = [
            ("N9", np.array([0.25, -2.95, 0.05])),
            ("C8", np.array([1.40, -2.20, 0.05])),
            ("N7", np.array([1.15, -0.95, 0.05])),
            ("C5", np.array([-0.22, -0.88, 0.05])),
            ("C6", np.array([-1.05, 0.22, 0.05])),  # slightly into purine pocket? Wait: keep A/G/C/T within y <= -1.35!
        ]

    # Let's keep all Strand-A base atoms strictly at y <= -1.35 (with sugar shifted to y = -6.0)
    # Wait: shifting the whole nucleotide by dy = -1.6 makes:
    # C1' at -6.0, N9/N1 at -4.55, WC edge at -1.35! Let's compute exact planar rings cleanly.
    dy = -1.55
    backbone = [(name, xyz + np.array([0.0, dy, 0.0])) for name, xyz in backbone]

    if base in ("A", "G"):
        # Purine: N9 at (0.25, -4.50, 0.05), long axis pointing toward +y up to y = -1.35
        if base == "A":
            base_atoms = [
                ("N9", np.array([0.25, -4.50, 0.05])),
                ("C8", np.array([1.42, -3.80, 0.05])),
                ("N7", np.array([1.20, -2.50, 0.05])),
                ("C5", np.array([-0.15, -2.35, 0.05])),
                ("C6", np.array([-1.00, -1.25, 0.05])),
                ("N6", np.array([-0.55, -0.02, 0.05])),
                ("N1", np.array([-2.32, -1.48, 0.05])),
                ("C2", np.array([-2.75, -2.75, 0.05])),
                ("N3", np.array([-2.02, -3.85, 0.05])),
                ("C4", np.array([-0.70, -3.60, 0.05])),
            ]
        else:  # G
            base_atoms = [
                ("N9", np.array([0.25, -4.50, 0.05])),
                ("C8", np.array([1.42, -3.80, 0.05])),
                ("N7", np.array([1.20, -2.50, 0.05])),
                ("C5", np.array([-0.15, -2.35, 0.05])),
                ("C6", np.array([-1.00, -1.25, 0.05])),
                ("O6", np.array([-0.55, -0.08, 0.05])),
                ("N1", np.array([-2.32, -1.48, 0.05])),
                ("C2", np.array([-2.75, -2.75, 0.05])),
                ("N2", np.array([-4.05, -2.98, 0.05])),
                ("N3", np.array([-2.02, -3.85, 0.05])),
                ("C4", np.array([-0.70, -3.60, 0.05])),
            ]
    else:
        # Pyrimidine: N1 at (0.25, -4.50, 0.05), ring extending toward -x/+y up to y = -1.65
        if base == "C":
            base_atoms = [
                ("N1", np.array([0.25, -4.50, 0.05])),
                ("C6", np.array([1.35, -3.70, 0.05])),
                ("C5", np.array([1.20, -2.35, 0.05])),
                ("C4", np.array([-0.10, -1.80, 0.05])),
                ("N4", np.array([-0.25, -0.50, 0.05])),
                ("N3", np.array([-1.18, -2.60, 0.05])),
                ("C2", np.array([-1.02, -3.95, 0.05])),
                ("O2", np.array([-2.00, -4.68, 0.05])),
            ]
        else:  # T
            base_atoms = [
                ("N1", np.array([0.25, -4.50, 0.05])),
                ("C6", np.array([1.35, -3.70, 0.05])),
                ("C5", np.array([1.20, -2.35, 0.05])),
                ("C7", np.array([2.35, -1.42, 0.05])),
                ("C4", np.array([-0.10, -1.80, 0.05])),
                ("O4", np.array([-0.25, -0.58, 0.05])),
                ("N3", np.array([-1.18, -2.60, 0.05])),
                ("C2", np.array([-1.02, -3.95, 0.05])),
                ("O2", np.array([-2.00, -4.68, 0.05])),
            ]

    # Wait: since purine N1 is at (-2.32, -1.48) and pyrimidine N3 is at (-1.18, -2.60),
    # if we rotate Chain B around X, y -> -y keeps them separated in y (purine at y <= -1.25 except N6/O6?
    #Wait: N6 at (-0.55, -0.02) and rotated N4 at (-0.25, +0.50) -> distance is 0.60 A!
    # Shift all base atoms by dy_sep = -1.40 (and backbone by -1.40 too)! Then WC edge sits at y ~ -1.42 vs +1.42 -> 2.84 A!
    dy_sep = -1.40
    backbone = [(name, xyz + np.array([0.0, dy_sep, 0.0])) for name, xyz in backbone]
    base_atoms = [(name, xyz + np.array([0.0, dy_sep, 0.0])) for name, xyz in base_atoms]

    return backbone[:8] + base_atoms + backbone[8:]


def build_bdna_duplex_pdb(sequence: str, max_bp: int = 60) -> dict[str, Any]:
    """Generate a canonical double-stranded B-DNA PDB string from a 5'->3' DNA sequence."""
    seq = sequence.strip().upper()
    if len(seq) > max_bp:
        raise ValueError(
            f"Sequence length ({len(seq)} bp) exceeds the {max_bp} bp limit for automated 3D duplex generation. "
            "Upload an external PDB/mmCIF nanostructure file for larger DNA origami structures."
        )

    rise_angstrom = 3.38
    twist_rad = math.radians(36.0)
    n_bp = len(seq)

    pdb_lines: list[str] = [
        "HEADER    DNA NANOSTRUCTURE DUPLEX                NANOWEAVE",
        f"TITLE     CANONICAL B-DNA DUPLEX ({n_bp} BP): {seq[:40]}",
        "REMARK    GENERATED BY NANOWEAVE CANONICAL B-DNA GEOMETRY BUILDER (RISE=3.38 A, TWIST=36.0 DEG)",
    ]

    atom_serial = 1
    all_coords_list: list[np.ndarray] = []

    def _format_atom(
        serial: int, atom_name: str, res_name: str, chain_id: str, res_seq: int, xyz: np.ndarray
    ) -> str:
        element = atom_name[0]
        name_field = f" {atom_name:<3s}" if len(atom_name) < 4 else f"{atom_name:<4s}"
        return (
            f"ATOM  {serial:5d} {name_field} {res_name:>3s} {chain_id:1s}{res_seq:4d}    "
            f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00          {element:>2s}"
        )

    # Chain A: 5' -> 3'
    for idx, base in enumerate(seq):
        res_name = RESIDUE_MAP[base]
        angle = idx * twist_rad
        z_shift = np.array([0.0, 0.0, idx * rise_angstrom])
        for atom_name, local_xyz in _nucleotide_local_atoms(base):
            if idx == 0 and atom_name in {"P", "OP1", "OP2"}:
                continue
            world_xyz = _rot_z(local_xyz, angle) + z_shift
            all_coords_list.append(world_xyz)
            pdb_lines.append(_format_atom(atom_serial, atom_name, res_name, "A", idx + 1, world_xyz))
            atom_serial += 1

    pdb_lines.append("TER")

    # Chain B: 5' -> 3' antiparallel complement
    for b_idx in range(n_bp):
        bp_index = n_bp - 1 - b_idx
        comp_base = COMPLEMENT[seq[bp_index]]
        res_name = RESIDUE_MAP[comp_base]
        angle = bp_index * twist_rad
        z_shift = np.array([0.0, 0.0, bp_index * rise_angstrom])
        for atom_name, local_xyz in _nucleotide_local_atoms(comp_base):
            if b_idx == 0 and atom_name in {"P", "OP1", "OP2"}:
                continue
            flipped_xyz = _rot_x_180(local_xyz)
            world_xyz = _rot_z(flipped_xyz, angle) + z_shift
            all_coords_list.append(world_xyz)
            pdb_lines.append(_format_atom(atom_serial, atom_name, res_name, "B", b_idx + 1, world_xyz))
            atom_serial += 1

    pdb_lines.append("TER")
    pdb_lines.append("END")

    all_coords = np.array(all_coords_list)
    center = [round(float(v), 2) for v in all_coords.mean(axis=0)]

    return {
        "pdb_text": "\n".join(pdb_lines) + "\n",
        "base_pairs": n_bp,
        "atom_count_heavy": atom_serial - 1,
        "helical_rise_angstrom": rise_angstrom,
        "helical_twist_deg": 36.0,
        "geometric_center": center,
    }
