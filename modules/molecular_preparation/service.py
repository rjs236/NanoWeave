"""Molecular preparation service for drugs and nanocarrier structures."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from config import Config
from integrations import openbabel_adapter, rdkit_adapter
from modules.nanocarrier_design.designer import sha256_text


def prepare_drug_structures(
    project_id: int,
    drug_id: int,
    drug_name: str,
    smiles: str | None = None,
    raw_sdf_text: str | None = None,
    ph: float = 7.4,
) -> dict[str, Any]:
    """Generate 3D conformer (ETKDGv3 + MMFF94), protonate at pH 7.4 (Open Babel), and export SDF/PDB/PDBQT."""
    Config.ensure_directories()
    out_dir = Config.RESULTS_FOLDER / f"project_{project_id}" / "prepared"
    out_dir.mkdir(parents=True, exist_ok=True)

    safe_name = "".join(c if c.isalnum() or c in ("-", "_") else "_" for c in drug_name)[:40]

    # Step 1: Parse & generate 3D conformer with RDKit
    mol = rdkit_adapter.parse_molecule(smiles=smiles, sdf_text=raw_sdf_text)
    mol_3d, conf_meta = rdkit_adapter.generate_3d_conformer(mol, optimize=True)
    sdf_3d = rdkit_adapter.mol_to_sdf_text(mol_3d)

    # Step 2: Protonate at physiological pH via Open Babel
    ob_res = openbabel_adapter.protonate_for_ph(sdf_3d, ph=ph)
    protonated_sdf = ob_res["sdf_text"]

    # Re-parse protonated SDF with RDKit (or fallback to mol_3d if Open Babel valence differs)
    try:
        mol_ph = rdkit_adapter.parse_molecule(sdf_text=protonated_sdf)
        # Ensure 3D coordinates exist on newly added hydrogens
        mol_ph, _ = rdkit_adapter.generate_3d_conformer(mol_ph, optimize=True)
        final_sdf = rdkit_adapter.mol_to_sdf_text(mol_ph)
        final_pdb = rdkit_adapter.mol_to_pdb_text(mol_ph)
    except Exception:
        mol_ph = mol_3d
        final_sdf = sdf_3d
        final_pdb = rdkit_adapter.mol_to_pdb_text(mol_3d)

    # Step 3: Export PDBQT via Meeko for AutoDock Vina compatibility
    pdbqt_info = openbabel_adapter.prepare_ligand_pdbqt(mol_ph)

    sdf_path = out_dir / f"drug_{drug_id}_{safe_name}_prepared.sdf"
    pdb_path = out_dir / f"drug_{drug_id}_{safe_name}_prepared.pdb"
    pdbqt_path = out_dir / f"drug_{drug_id}_{safe_name}_prepared.pdbqt"

    sdf_path.write_text(final_sdf, encoding="utf-8")
    pdb_path.write_text(final_pdb, encoding="utf-8")
    pdbqt_path.write_text(pdbqt_info["pdbqt_text"], encoding="utf-8")

    return {
        "files": [
            {
                "format": "sdf",
                "path": str(sdf_path),
                "checksum": sha256_text(final_sdf),
                "tool": f"RDKit {rdkit_adapter.get_version()} + Open Babel {ob_res['tool_version']}",
            },
            {
                "format": "pdb",
                "path": str(pdb_path),
                "checksum": sha256_text(final_pdb),
                "tool": f"RDKit {rdkit_adapter.get_version()}",
            },
            {
                "format": "pdbqt",
                "path": str(pdbqt_path),
                "checksum": sha256_text(pdbqt_info["pdbqt_text"]),
                "tool": f"Meeko {pdbqt_info['tool_version']}",
            },
        ],
        "preparation_metadata": {
            "ph": ph,
            "net_charge_at_ph": ob_res["net_charge_at_ph"],
            "conformer": conf_meta,
            "versions": {
                "rdkit": rdkit_adapter.get_version(),
                **openbabel_adapter.get_versions(),
            },
        },
        "pdb_text": final_pdb,
        "sdf_text": final_sdf,
        "pdbqt_path": str(pdbqt_path),
    }


def prepare_dna_receptor_for_docking(
    project_id: int,
    nanocarrier_id: int,
    pdb_path: Path,
) -> dict[str, Any]:
    """Prepare a DNA receptor PDB into a rigid PDBQT file via Open Babel."""
    pdb_text = pdb_path.read_text(encoding="utf-8")
    res = openbabel_adapter.prepare_receptor_pdbqt_openbabel(pdb_text)
    pdbqt_path = pdb_path.with_suffix(".pdbqt")
    pdbqt_path.write_text(res["pdbqt_text"], encoding="utf-8")
    return {
        "pdbqt_path": str(pdbqt_path),
        "checksum": sha256_text(res["pdbqt_text"]),
        "tool": f"Open Babel {res['tool_version']}",
    }
