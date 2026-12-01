"""Open Babel and Meeko adapters for protonation, format conversion, and PDBQT preparation."""

from __future__ import annotations

from typing import Any

import meeko
import openbabel
from openbabel import openbabel as ob


def get_versions() -> dict[str, str]:
    """Return installed Open Babel and Meeko versions."""
    return {
        "openbabel": getattr(openbabel, "__version__", "3.1.0"),
        "meeko": getattr(meeko, "__version__", "unknown"),
    }


def convert_format(text: str, input_format: str, output_format: str) -> str:
    """Convert molecular structure text between formats using Open Babel."""
    conv = ob.OBConversion()
    if not conv.SetInAndOutFormats(input_format.lower(), output_format.lower()):
        raise ValueError(f"Unsupported Open Babel conversion: {input_format} -> {output_format}")

    mol = ob.OBMol()
    if not conv.ReadString(mol, text):
        raise ValueError(f"Open Babel failed to parse input as '{input_format}'.")

    out = conv.WriteString(mol)
    if not out or not out.strip():
        raise ValueError(f"Open Babel produced empty output for '{output_format}'.")
    return out


def protonate_for_ph(sdf_text: str, ph: float = 7.4) -> dict[str, Any]:
    """Assign physiological pH hydrogens using Open Babel and return updated SDF + formal charge."""
    conv = ob.OBConversion()
    if not conv.SetInAndOutFormats("sdf", "sdf"):
        raise RuntimeError("Open Babel SDF format unavailable.")

    mol = ob.OBMol()
    if not conv.ReadString(mol, sdf_text):
        raise ValueError("Open Babel failed to read ligand SDF for pH protonation.")

    # Remove existing H then add H corrected for pH
    mol.DeleteHydrogens()
    mol.AddHydrogens(False, True, float(ph))

    protonated_sdf = conv.WriteString(mol)
    net_charge = int(mol.GetTotalCharge())
    atom_count = int(mol.NumAtoms())

    return {
        "sdf_text": protonated_sdf,
        "ph": ph,
        "net_charge_at_ph": net_charge,
        "atom_count_with_h": atom_count,
        "tool": "Open Babel",
        "tool_version": get_versions()["openbabel"],
    }


def prepare_ligand_pdbqt(rdkit_mol: Any) -> dict[str, Any]:
    """Prepare a docking-ready AutoDock PDBQT string from an RDKit 3D molecule using Meeko."""
    from meeko import MoleculePreparation, PDBQTWriterLegacy

    prep = MoleculePreparation()
    mol_setups = prep.prepare(rdkit_mol)
    if not mol_setups:
        raise ValueError("Meeko failed to prepare ligand setup.")

    pdbqt_str, is_ok, error_msg = PDBQTWriterLegacy.write_string(mol_setups[0])
    if not is_ok:
        raise ValueError(f"Meeko PDBQT export failed: {error_msg}")

    return {
        "pdbqt_text": pdbqt_str,
        "tool": "Meeko",
        "tool_version": get_versions()["meeko"],
    }


def prepare_receptor_pdbqt_openbabel(pdb_text: str) -> dict[str, Any]:
    """Convert a receptor PDB (e.g. DNA duplex) to rigid receptor PDBQT via Open Babel."""
    conv = ob.OBConversion()
    if not conv.SetInAndOutFormats("pdb", "pdbqt"):
        raise RuntimeError("Open Babel PDB->PDBQT conversion unavailable.")
    conv.AddOption("r", ob.OBConversion.OUTOPTIONS)  # rigid receptor (no torsions)

    mol = ob.OBMol()
    if not conv.ReadString(mol, pdb_text):
        raise ValueError("Open Babel failed to parse receptor PDB.")

    mol.AddHydrogens(False, True, 7.4)
    pdbqt_text = conv.WriteString(mol)
    if not pdbqt_text.strip():
        raise ValueError("Open Babel generated empty receptor PDBQT.")

    return {
        "pdbqt_text": pdbqt_text,
        "tool": "Open Babel",
        "tool_version": get_versions()["openbabel"],
    }
