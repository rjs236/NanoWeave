"""RDKit adapter for molecular validation, physicochemical descriptors, 3D embedding, and 2D SVG rendering."""

from __future__ import annotations

from typing import Any

import rdkit
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, QED, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D


def get_version() -> str:
    """Return installed RDKit version."""
    return getattr(rdkit, "__version__", "unknown")


def parse_molecule(
    smiles: str | None = None,
    sdf_text: str | None = None,
    mol_block: str | None = None,
) -> Chem.Mol:
    """Parse an RDKit Mol from SMILES, SDF text, or MOL block."""
    mol = None
    if sdf_text:
        supplier = Chem.SDMolSupplier()
        supplier.SetData(sdf_text, sanitize=True, removeHs=False)
        for item in supplier:
            if item is not None:
                mol = item
                break
    elif mol_block:
        mol = Chem.MolFromMolBlock(mol_block, sanitize=True, removeHs=False)
    elif smiles:
        mol = Chem.MolFromSmiles(smiles.strip())

    if mol is None:
        raise ValueError("Unable to parse molecular structure with RDKit. Check SMILES/SDF/MOL validity.")
    return mol


def compute_drug_descriptors(mol: Chem.Mol) -> dict[str, Any]:
    """Compute validated RDKit physicochemical descriptors and nanocarrier interaction pharmacophores."""
    mol_no_h = Chem.RemoveHs(mol)
    canonical_smiles = Chem.MolToSmiles(mol_no_h, isomericSmiles=True)
    inchikey = Chem.MolToInchiKey(mol_no_h)
    formula = rdMolDescriptors.CalcMolFormula(mol_no_h)

    mw = round(float(Descriptors.MolWt(mol_no_h)), 2)
    clogp = round(float(Descriptors.MolLogP(mol_no_h)), 2)
    tpsa = round(float(rdMolDescriptors.CalcTPSA(mol_no_h)), 2)
    hbd = int(rdMolDescriptors.CalcNumHBD(mol_no_h))
    hba = int(rdMolDescriptors.CalcNumHBA(mol_no_h))
    rot_bonds = int(rdMolDescriptors.CalcNumRotatableBonds(mol_no_h))
    aromatic_rings = int(rdMolDescriptors.CalcNumAromaticRings(mol_no_h))
    aliphatic_rings = int(rdMolDescriptors.CalcNumAliphaticRings(mol_no_h))
    total_rings = int(rdMolDescriptors.CalcNumRings(mol_no_h))
    fsp3 = round(float(rdMolDescriptors.CalcFractionCSP3(mol_no_h)), 3)
    formal_charge = int(Chem.GetFormalCharge(mol_no_h))
    heavy_atoms = int(mol_no_h.GetNumHeavyAtoms())
    qed_score = round(float(QED.qed(mol_no_h)), 3)

    lipinski_violations = sum(
        [
            mw > 500.0,
            clogp > 5.0,
            hbd > 5,
            hba > 10,
        ]
    )

    # Structural motif checks (SMARTS) for mechanistic carrier compatibility
    anthraquinone_like = mol_no_h.HasSubstructMatch(Chem.MolFromSmarts("O=C1c2ccccc2C(=O)c2ccccc12"))
    fused_tricyclic_aromatic = _has_fused_aromatic_system(mol_no_h, min_rings=3)
    basic_amine = mol_no_h.HasSubstructMatch(Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$([N+])]"))
    thiol_group = mol_no_h.HasSubstructMatch(Chem.MolFromSmarts("[SX2H1]"))
    carboxyl_group = mol_no_h.HasSubstructMatch(Chem.MolFromSmarts("C(=O)[OX2H1,OX1-]"))

    return {
        "canonical_smiles": canonical_smiles,
        "inchikey": inchikey,
        "molecular_formula": formula,
        "descriptors": {
            "molecular_weight": mw,
            "clogp": clogp,
            "tpsa": tpsa,
            "hbd": hbd,
            "hba": hba,
            "rotatable_bonds": rot_bonds,
            "aromatic_rings": aromatic_rings,
            "aliphatic_rings": aliphatic_rings,
            "total_rings": total_rings,
            "fraction_csp3": fsp3,
            "formal_charge": formal_charge,
            "heavy_atom_count": heavy_atoms,
            "qed": qed_score,
            "lipinski_violations": lipinski_violations,
        },
        "pharmacophore_flags": {
            "anthraquinone_core": bool(anthraquinone_like),
            "planar_tricyclic_aromatic": bool(fused_tricyclic_aromatic),
            "protonatable_amine": bool(basic_amine),
            "thiol_anchoring_group": bool(thiol_group),
            "carboxylate_group": bool(carboxyl_group),
        },
        "value_type": "calculated",
        "tool": "RDKit",
        "tool_version": get_version(),
    }


def _has_fused_aromatic_system(mol: Chem.Mol, min_rings: int = 3) -> bool:
    """Check whether molecule contains at least `min_rings` fused aromatic rings."""
    ring_info = mol.GetRingInfo()
    atom_rings = ring_info.AtomRings()
    aromatic_rings = []
    for ring in atom_rings:
        if all(mol.GetAtomWithIdx(idx).GetIsAromatic() for idx in ring):
            aromatic_rings.append(set(ring))
    if len(aromatic_rings) < min_rings:
        return False

    # Build adjacency between aromatic rings sharing >= 2 atoms (fused)
    visited = set()
    for start in range(len(aromatic_rings)):
        if start in visited:
            continue
        stack = [start]
        component = set()
        while stack:
            cur = stack.pop()
            if cur in visited:
                continue
            visited.add(cur)
            component.add(cur)
            for nxt in range(len(aromatic_rings)):
                if nxt not in visited and len(aromatic_rings[cur] & aromatic_rings[nxt]) >= 2:
                    stack.append(nxt)
        if len(component) >= min_rings:
            return True
    return False


def generate_3d_conformer(mol: Chem.Mol, optimize: bool = True) -> tuple[Chem.Mol, dict[str, Any]]:
    """Generate 3D coordinates using ETKDGv3 and optionally optimize with MMFF94/UFF."""
    mol_3d = Chem.AddHs(Chem.Mol(mol), addCoords=False)
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    status = AllChem.EmbedMolecule(mol_3d, params)
    if status != 0:
        # Fallback to random coordinates if distance geometry fails for macrocycles
        params.useRandomCoords = True
        status = AllChem.EmbedMolecule(mol_3d, params)
        if status != 0:
            raise ValueError("RDKit ETKDGv3 3D conformer embedding failed for this molecule.")

    ff_used = "None"
    energy_kcal_mol = None
    if optimize:
        if AllChem.MMFFHasAllMoleculeParams(mol_3d):
            AllChem.MMFFOptimizeMolecule(mol_3d, maxIters=500)
            props = AllChem.MMFFGetMoleculeProperties(mol_3d)
            if props is not None:
                ff = AllChem.MMFFGetMoleculeForceField(mol_3d, props)
                if ff is not None:
                    energy_kcal_mol = round(float(ff.CalcEnergy()), 3)
            ff_used = "MMFF94"
        else:
            AllChem.UFFOptimizeMolecule(mol_3d, maxIters=500)
            ff = AllChem.UFFGetMoleculeForceField(mol_3d)
            if ff is not None:
                energy_kcal_mol = round(float(ff.CalcEnergy()), 3)
            ff_used = "UFF"

    return mol_3d, {
        "embedding_method": "RDKit ETKDGv3",
        "force_field": ff_used,
        "conformer_energy_kcal_mol": energy_kcal_mol,
        "atom_count_with_h": mol_3d.GetNumAtoms(),
    }


def mol_to_sdf_text(mol: Chem.Mol) -> str:
    """Serialize an RDKit molecule to SDF text."""
    return Chem.MolToMolBlock(mol) + "\n$$$$\n"


def mol_to_pdb_text(mol: Chem.Mol) -> str:
    """Serialize an RDKit molecule to PDB text."""
    return Chem.MolToPDBBlock(mol)


def render_2d_svg(mol: Chem.Mol, width: int = 380, height: int = 260) -> str:
    """Render a clean 2D chemical structure SVG using RDKit."""
    mol_2d = Chem.RemoveHs(Chem.Mol(mol))
    AllChem.Compute2DCoords(mol_2d)
    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    drawer.drawOptions().clearBackground = False
    drawer.DrawMolecule(mol_2d)
    drawer.FinishDrawing()
    return drawer.GetDrawingText()
