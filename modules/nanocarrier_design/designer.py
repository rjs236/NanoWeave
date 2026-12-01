"""Nanocarrier design, validation, and carrier-specific parameter computation."""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any

from config import Config
from integrations import biopython_adapter
from modules.nanocarrier_design.dna_structure_builder import build_bdna_duplex_pdb
from modules.sequence_analysis.dna_motifs import analyze_dna_binding_motifs


POLYMER_LIBRARY: dict[str, dict[str, Any]] = {
    "PLGA 50:50": {
        "polarity": "moderately_hydrophobic",
        "ideal_logp_range": [1.0, 4.5],
        "degradation_weeks_ref": "3-6 weeks (literature reference range)",
        "description": "Poly(lactic-co-glycolic acid) 50:50 amorphous biodegradable polyester.",
    },
    "PLGA 75:25": {
        "polarity": "hydrophobic",
        "ideal_logp_range": [1.5, 5.5],
        "degradation_weeks_ref": "8-16 weeks (literature reference range)",
        "description": "Lactide-rich PLGA with higher hydrophobicity and slower hydrolysis.",
    },
    "PLA": {
        "polarity": "hydrophobic",
        "ideal_logp_range": [2.0, 6.0],
        "degradation_weeks_ref": "12-24+ weeks (literature reference range)",
        "description": "Poly(lactic acid) hydrophobic polyester core.",
    },
    "PCL": {
        "polarity": "very_hydrophobic",
        "ideal_logp_range": [2.5, 6.5],
        "degradation_weeks_ref": "24-52+ weeks (literature reference range)",
        "description": "Poly(epsilon-caprolactone) semi-crystalline hydrophobic carrier.",
    },
    "PEG-PLGA": {
        "polarity": "amphiphilic_block",
        "ideal_logp_range": [0.5, 4.5],
        "degradation_weeks_ref": "4-10 weeks (literature reference range)",
        "description": "Amphiphilic diblock copolymer yielding stealth PEGylated shell + PLGA core.",
    },
    "Chitosan": {
        "polarity": "hydrophilic_cationic",
        "ideal_logp_range": [-2.5, 2.0],
        "degradation_weeks_ref": "Enzymatic/pH-responsive (literature reference range)",
        "description": "Cationic polysaccharide suitable for hydrophilic, anionic, or mucoadhesive payloads.",
    },
}

METALLIC_CORE_LIBRARY: dict[str, dict[str, Any]] = {
    "Au": {"name": "Gold (Au)", "density_g_cm3": 19.32, "molar_mass": 196.97},
    "Ag": {"name": "Silver (Ag)", "density_g_cm3": 10.49, "molar_mass": 107.87},
    "Fe3O4": {"name": "Iron Oxide (Fe3O4 / SPION)", "density_g_cm3": 5.17, "molar_mass": 231.53},
    "TiO2": {"name": "Titanium Dioxide (TiO2)", "density_g_cm3": 4.23, "molar_mass": 79.87},
}


def design_dna_nanocarrier(
    name: str,
    sequence_or_fasta: str | None = None,
    na_mm: float = 50.0,
    oligo_um: float = 0.25,
    double_stranded: bool = True,
    generate_3d: bool = True,
    uploaded_structure_path: str | None = None,
    uploaded_structure_format: str | None = None,
) -> dict[str, Any]:
    """Design and validate a DNA nanostructure from sequence/FASTA and/or structure upload."""
    if not name or not name.strip():
        raise ValueError("Nanocarrier name is required.")

    computed: dict[str, Any] = {}
    software_versions: dict[str, str] = {"biopython": biopython_adapter.get_version()}
    fasta_header = None
    cleaned_seq = None
    pdb_text = None
    structure_meta = None

    if sequence_or_fasta and sequence_or_fasta.strip():
        records = biopython_adapter.parse_fasta_text(sequence_or_fasta)
        fasta_header = records[0]["header"]
        seq_metrics = biopython_adapter.analyze_dna_sequence(
            records[0]["sequence"],
            na_mm=na_mm,
            oligo_um=oligo_um,
            double_stranded=double_stranded,
        )
        cleaned_seq = seq_metrics["sequence"]
        motifs = analyze_dna_binding_motifs(cleaned_seq)
        computed["sequence_metrics"] = seq_metrics
        computed["binding_motifs"] = motifs

        if generate_3d and not uploaded_structure_path:
            if len(cleaned_seq) <= 60:
                dna_3d = build_bdna_duplex_pdb(cleaned_seq, max_bp=60)
                pdb_text = dna_3d["pdb_text"]
                structure_meta = {
                    "source": "NanoWeave Canonical B-DNA Builder",
                    "base_pairs": dna_3d["base_pairs"],
                    "atom_count_heavy": dna_3d["atom_count_heavy"],
                    "helical_rise_angstrom": dna_3d["helical_rise_angstrom"],
                    "helical_twist_deg": dna_3d["helical_twist_deg"],
                    "geometric_center": dna_3d["geometric_center"],
                }
                computed["structure_3d_status"] = "generated_canonical_bdna"
            else:
                computed["structure_3d_status"] = "skipped_sequence_over_60bp"
                computed["structure_3d_note"] = (
                    "Sequence exceeds 60 bp limit for automated B-DNA builder; upload a PDB/mmCIF file for 3D analysis."
                )

    if uploaded_structure_path and uploaded_structure_format:
        inspected = biopython_adapter.inspect_structure_file(uploaded_structure_path, uploaded_structure_format)
        structure_meta = {"source": "User Upload", **inspected}
        computed["uploaded_structure_inspection"] = inspected
        computed["structure_3d_status"] = "uploaded_structure"

    if not cleaned_seq and not uploaded_structure_path:
        raise ValueError("Provide a DNA sequence/FASTA or upload a PDB/mmCIF structure file.")

    return {
        "name": name.strip(),
        "category": "dna_nanostructure",
        "design_mode": "structure_upload" if uploaded_structure_path and not cleaned_seq else "sequence",
        "sequence_raw": cleaned_seq,
        "fasta_header": fasta_header,
        "parameters": {
            "na_mm": na_mm,
            "oligo_um": oligo_um,
            "double_stranded": double_stranded,
            "generate_3d": generate_3d,
        },
        "computed_properties": computed,
        "software_versions": software_versions,
        "generated_pdb_text": pdb_text,
        "structure_meta": structure_meta,
    }


def design_liposome_nanocarrier(
    name: str,
    lipids: list[dict[str, Any]],
    target_diameter_nm: float = 100.0,
    buffer_ph: float = 7.4,
) -> dict[str, Any]:
    """Validate and compute biophysical parameters for a liposomal nanocarrier formulation."""
    if not name or not name.strip():
        raise ValueError("Liposome name is required.")
    if not lipids:
        raise ValueError("At least one lipid component is required.")
    if target_diameter_nm <= 10 or target_diameter_nm > 2000:
        raise ValueError("Target liposome diameter must be between 10 nm and 2000 nm.")

    total_mol = sum(float(item.get("mol_percent", 0.0)) for item in lipids)
    if abs(total_mol - 100.0) > 0.5:
        raise ValueError(f"Lipid molar percentages must sum to 100% (currently {total_mol:.2f}%).")

    weighted_mw = 0.0
    net_charge_per_mol = 0.0
    weighted_packing = 0.0
    chol_pct = 0.0
    peg_pct = 0.0

    for item in lipids:
        frac = float(item["mol_percent"]) / 100.0
        mw = float(item.get("mw", 750.0))
        charge = float(item.get("headgroup_charge", 0.0))
        packing = float(item.get("packing_parameter", 0.74))
        lname = str(item.get("name", "")).lower()
        weighted_mw += frac * mw
        net_charge_per_mol += frac * charge
        weighted_packing += frac * packing
        if "chol" in lname:
            chol_pct += float(item["mol_percent"])
        if "peg" in lname:
            peg_pct += float(item["mol_percent"])

    if weighted_packing < 0.5:
        geometry_class = "Micellar tendency (P < 0.50)"
    elif weighted_packing <= 1.0:
        geometry_class = "Bilayer vesicle-forming (0.50 <= P <= 1.00)"
    else:
        geometry_class = "Inverted hexagonal / non-lamellar risk (P > 1.00)"

    if net_charge_per_mol > 0.05:
        surface_charge_class = "Cationic"
    elif net_charge_per_mol < -0.05:
        surface_charge_class = "Anionic"
    else:
        surface_charge_class = "Near-neutral / Zwitterionic"

    return {
        "name": name.strip(),
        "category": "liposome",
        "design_mode": "formulation",
        "parameters": {
            "lipids": lipids,
            "target_diameter_nm": float(target_diameter_nm),
            "buffer_ph": float(buffer_ph),
        },
        "computed_properties": {
            "total_mol_percent": round(total_mol, 2),
            "weighted_mean_lipid_mw_da": round(weighted_mw, 2),
            "mean_headgroup_charge": round(net_charge_per_mol, 3),
            "surface_charge_class": surface_charge_class,
            "weighted_packing_parameter": round(weighted_packing, 3),
            "packing_geometry_class": geometry_class,
            "cholesterol_mol_pct": round(chol_pct, 2),
            "peg_lipid_mol_pct": round(peg_pct, 2),
            "cholesterol_rigidity_window_ok": 15.0 <= chol_pct <= 45.0,
            "value_type": "calculated",
            "note": "Packing parameter and charge are theoretical formulation estimates; cryogenic TEM and DLS are required experimentally.",
        },
        "software_versions": {"nanoweave_liposome_model": Config.APP_VERSION},
    }


def design_polymeric_nanocarrier(
    name: str,
    polymer_type: str,
    molecular_weight_kda: float = 45.0,
    drug_polymer_ratio: float = 0.15,
    formulation_method: str = "Nanoprecipitation",
    solvent: str = "Acetone/Water",
) -> dict[str, Any]:
    """Validate and compute polymeric nanoparticle formulation descriptors."""
    if not name or not name.strip():
        raise ValueError("Polymeric nanoparticle name is required.")
    if polymer_type not in POLYMER_LIBRARY:
        raise ValueError(f"Unsupported polymer type '{polymer_type}'. Supported: {', '.join(POLYMER_LIBRARY)}")
    if molecular_weight_kda <= 1.0 or molecular_weight_kda > 1000.0:
        raise ValueError("Polymer molecular weight must be between 1 and 1000 kDa.")
    if drug_polymer_ratio <= 0.0 or drug_polymer_ratio > 2.0:
        raise ValueError("Drug-to-polymer feed ratio must be between 0 and 2.0 (w/w).")

    spec = POLYMER_LIBRARY[polymer_type]
    theoretical_max_dl_pct = round((drug_polymer_ratio / (1.0 + drug_polymer_ratio)) * 100.0, 2)

    return {
        "name": name.strip(),
        "category": "polymeric_nanoparticle",
        "design_mode": "formulation",
        "parameters": {
            "polymer_type": polymer_type,
            "molecular_weight_kda": float(molecular_weight_kda),
            "drug_polymer_ratio": float(drug_polymer_ratio),
            "formulation_method": formulation_method,
            "solvent": solvent,
        },
        "computed_properties": {
            "polymer_polarity_class": spec["polarity"],
            "ideal_drug_logp_range": spec["ideal_logp_range"],
            "degradation_window_reference": spec["degradation_weeks_ref"],
            "theoretical_feed_drug_loading_pct": theoretical_max_dl_pct,
            "value_type": "calculated",
            "note": "Theoretical feed loading assumes 100% recovery; actual encapsulation efficiency requires HPLC/UV-Vis assay.",
        },
        "software_versions": {"nanoweave_polymer_model": Config.APP_VERSION},
    }


def design_metallic_nanocarrier(
    name: str,
    core_material: str,
    diameter_nm: float = 20.0,
    surface_coating: str = "Citrate",
) -> dict[str, Any]:
    """Validate and compute geometric/surface properties for a metallic nanoparticle."""
    if not name or not name.strip():
        raise ValueError("Metallic nanoparticle name is required.")
    if core_material not in METALLIC_CORE_LIBRARY:
        raise ValueError(f"Unsupported core material '{core_material}'. Supported: {', '.join(METALLIC_CORE_LIBRARY)}")
    if diameter_nm < 1.0 or diameter_nm > 500.0:
        raise ValueError("Core diameter must be between 1 nm and 500 nm.")

    core = METALLIC_CORE_LIBRARY[core_material]
    radius_cm = (diameter_nm / 2.0) * 1e-7
    volume_cm3 = (4.0 / 3.0) * 3.141592653589793 * (radius_cm**3)
    mass_g = volume_cm3 * core["density_g_cm3"]
    avogadro = 6.02214076e23
    est_formula_units = int((mass_g / core["molar_mass"]) * avogadro)
    sa_to_vol_per_nm = round(6.0 / diameter_nm, 4)

    return {
        "name": name.strip(),
        "category": "metallic_nanoparticle",
        "design_mode": "formulation",
        "parameters": {
            "core_material": core_material,
            "diameter_nm": float(diameter_nm),
            "surface_coating": surface_coating,
        },
        "computed_properties": {
            "core_name": core["name"],
            "bulk_density_g_cm3": core["density_g_cm3"],
            "surface_area_to_volume_nm_inv": sa_to_vol_per_nm,
            "estimated_core_formula_units": est_formula_units,
            "value_type": "calculated",
            "note": "Spherical bulk-density approximation; quantum-size/crystal facet effects are not modeled.",
        },
        "software_versions": {"nanoweave_metallic_model": Config.APP_VERSION},
    }


def sha256_text(text: str) -> str:
    """Compute SHA256 hex digest of UTF-8 text."""
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def save_structure_file(project_id: int, filename: str, content: str) -> Path:
    """Persist a structure file inside the results/uploads directory."""
    Config.ensure_directories()
    target_dir = Config.RESULTS_FOLDER / f"project_{project_id}"
    target_dir.mkdir(parents=True, exist_ok=True)
    target = target_dir / filename
    target.write_text(content, encoding="utf-8")
    return target
