"""Drug selection service combining PubChem PUG REST lookup and local structure upload."""

from __future__ import annotations

from typing import Any

from integrations import rdkit_adapter
from integrations.pubchem import PubChemClient


def fetch_drug_from_pubchem(query: str) -> dict[str, Any]:
    """Query PubChem by name or CID, validate with RDKit, and compute descriptors + 2D SVG."""
    client = PubChemClient()
    pubchem_data = client.fetch_compound(query)

    mol = rdkit_adapter.parse_molecule(
        smiles=pubchem_data.get("smiles"),
        sdf_text=pubchem_data.get("sdf_text"),
    )
    rdkit_data = rdkit_adapter.compute_drug_descriptors(mol)
    svg_2d = rdkit_adapter.render_2d_svg(mol)

    return {
        "name": pubchem_data["name"],
        "pubchem_cid": pubchem_data["cid"],
        "iupac_name": pubchem_data.get("iupac_name"),
        "molecular_formula": rdkit_data["molecular_formula"] or pubchem_data.get("molecular_formula"),
        "smiles": pubchem_data.get("smiles") or rdkit_data["canonical_smiles"],
        "canonical_smiles": rdkit_data["canonical_smiles"],
        "inchikey": rdkit_data["inchikey"] or pubchem_data.get("inchikey"),
        "source_type": "pubchem",
        "raw_sdf_text": pubchem_data.get("sdf_text"),
        "sdf_dimension": pubchem_data.get("sdf_dimension"),
        "svg_2d": svg_2d,
        "properties": {
            "rdkit": rdkit_data["descriptors"],
            "pharmacophores": rdkit_data["pharmacophore_flags"],
            "pubchem": pubchem_data["pubchem_properties"],
            "source_url": pubchem_data["source_url"],
            "value_type": "calculated",
            "tool": f"PubChem PUG REST + RDKit {rdkit_data['tool_version']}",
        },
    }


def load_drug_from_structure_or_smiles(
    name: str,
    smiles: str | None = None,
    file_text: str | None = None,
    file_format: str | None = None,
) -> dict[str, Any]:
    """Validate and parse a user-supplied drug molecule from SMILES, SDF, MOL, or MOL2."""
    if not name or not name.strip():
        raise ValueError("Drug name is required.")

    fmt = (file_format or "").lower().lstrip(".")
    sdf_text = None
    mol_block = None

    if file_text:
        if fmt == "sdf":
            sdf_text = file_text
        elif fmt == "mol":
            mol_block = file_text
        elif fmt in {"smi", "smiles"}:
            first_token = file_text.strip().splitlines()[0].split()[0]
            smiles = first_token
        elif fmt in {"mol2", "pdb"}:
            from integrations import openbabel_adapter

            sdf_text = openbabel_adapter.convert_format(file_text, fmt, "sdf")
        else:
            raise ValueError(f"Unsupported drug file format '{file_format}'. Allowed: .sdf, .mol, .mol2, .pdb, .smi")

    mol = rdkit_adapter.parse_molecule(smiles=smiles, sdf_text=sdf_text, mol_block=mol_block)
    rdkit_data = rdkit_adapter.compute_drug_descriptors(mol)
    svg_2d = rdkit_adapter.render_2d_svg(mol)

    return {
        "name": name.strip(),
        "pubchem_cid": None,
        "iupac_name": None,
        "molecular_formula": rdkit_data["molecular_formula"],
        "smiles": smiles or rdkit_data["canonical_smiles"],
        "canonical_smiles": rdkit_data["canonical_smiles"],
        "inchikey": rdkit_data["inchikey"],
        "source_type": "upload" if file_text else "manual_smiles",
        "raw_sdf_text": sdf_text,
        "sdf_dimension": None,
        "svg_2d": svg_2d,
        "properties": {
            "rdkit": rdkit_data["descriptors"],
            "pharmacophores": rdkit_data["pharmacophore_flags"],
            "value_type": "calculated",
            "tool": f"RDKit {rdkit_data['tool_version']}",
        },
    }
