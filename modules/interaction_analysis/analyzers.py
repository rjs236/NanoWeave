"""Carrier-specific computational interaction analysis workflows."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from config import Config
from integrations import biopython_adapter, docking_adapter, openmm_adapter, rdkit_adapter
from modules.molecular_preparation.service import prepare_dna_receptor_for_docking


def run_dna_drug_interaction_analysis(
    project_id: int,
    nanocarrier_id: int,
    nanocarrier_props: dict[str, Any],
    drug_props: dict[str, Any],
    drug_prep_meta: dict[str, Any],
    dna_pdb_path: Path | None,
    drug_pdbqt_path: Path | None,
    run_openmm_minimization: bool = True,
    run_vina_docking: bool = True,
    vina_exhaustiveness: int = 2,
    progress_cb: Any = None,
) -> list[dict[str, Any]]:
    """Execute validated DNA-small-molecule computational methods and report adapter status honestly."""
    results: list[dict[str, Any]] = []

    # 1. Biophysical Intercalation & Groove-Binding Compatibility (RDKit + Biopython Motif Scan)
    seq_metrics = nanocarrier_props.get("sequence_metrics", {})
    motifs = nanocarrier_props.get("binding_motifs", {})
    rdkit_desc = drug_props.get("rdkit", {})
    pharm = drug_props.get("pharmacophores", {})
    net_charge_ph = drug_prep_meta.get("net_charge_at_ph", rdkit_desc.get("formal_charge", 0))

    if seq_metrics and rdkit_desc:
        cg_density = motifs.get("intercalation_step_density_pct", 0.0)
        at_tracts = motifs.get("at_tract_count", 0)
        anthra_contexts = len(motifs.get("anthracycline_preferred_contexts", []))

        has_planar_core = bool(pharm.get("planar_tricyclic_aromatic") or pharm.get("anthraquinone_core"))
        aromatic_rings = rdkit_desc.get("aromatic_rings", 0)
        has_cationic = bool(net_charge_ph > 0 or pharm.get("protonatable_amine"))
        hbd = rdkit_desc.get("hbd", 0)
        hba = rdkit_desc.get("hba", 0)

        # Determine mechanistic binding mode classification (no fabricated kcal/mol!)
        if has_planar_core and cg_density > 0:
            predicted_mode = "Planar Intercalation (CpG/GpC pocket) + Electrostatic Phosphate Attraction" if has_cationic else "Planar Intercalation (CpG/GpC pocket)"
            mode_supported = True
        elif aromatic_rings >= 2 and has_cationic and at_tracts > 0:
            predicted_mode = "Minor-Groove / Electrostatic DNA Association"
            mode_supported = True
        elif has_cationic:
            predicted_mode = "Electrostatic Phosphate-Backbone Association (weak intercalation potential)"
            mode_supported = True
        else:
            predicted_mode = "Limited Non-Covalent DNA Affinity Motif"
            mode_supported = False

        results.append(
            {
                "method_name": "DNA-Drug Pharmacophore & Sequence Motif Compatibility",
                "tool_name": "RDKit + Biopython Motif Engine",
                "tool_version": f"RDKit {rdkit_adapter.get_version()} / Biopython {biopython_adapter.get_version()}",
                "compatibility_status": "supported",
                "value_type": "calculated",
                "metrics": {
                    "mechanistic_binding_mode": predicted_mode,
                    "mechanistic_compatibility_flag": mode_supported,
                    "dna_cpg_gpc_step_density_pct": cg_density,
                    "anthracycline_trinucleotide_sites": anthra_contexts,
                    "at_minor_groove_tracts": at_tracts,
                    "drug_planar_tricyclic_core": has_planar_core,
                    "drug_aromatic_rings": aromatic_rings,
                    "drug_net_charge_ph74": net_charge_ph,
                    "drug_hbd": hbd,
                    "drug_hba": hba,
                },
                "output_files": {},
                "limitations_text": (
                    "Rule-based structural and sequence-motif compatibility check. "
                    "Does NOT compute binding free energy (Delta G), encapsulation efficiency, or serum stability."
                ),
            }
        )

    # 2. OpenMM Amber14 DNA Structural Relaxation & Potential Energy (subprocess-isolated)
    minimized_pdb_path = dna_pdb_path
    if run_openmm_minimization and dna_pdb_path and dna_pdb_path.exists():
        if progress_cb:
            progress_cb(65, "Running OpenMM Amber14 DNA energy minimization")
        try:
            raw_pdb = dna_pdb_path.read_text(encoding="utf-8")
            omm_res = openmm_adapter.minimize_dna_pdb_subprocess(raw_pdb, max_iterations=25)
            min_path = dna_pdb_path.with_name(dna_pdb_path.stem + "_minimized.pdb")
            min_path.write_text(omm_res["minimized_pdb_text"], encoding="utf-8")
            minimized_pdb_path = min_path

            results.append(
                {
                    "method_name": "DNA Receptor Structural Energy Minimization (Amber14 DNA.OL15)",
                    "tool_name": "OpenMM",
                    "tool_version": omm_res["tool_version"],
                    "compatibility_status": "supported",
                    "value_type": "calculated",
                    "metrics": {
                        "initial_potential_energy_kj_mol": omm_res["initial_potential_energy_kj_mol"],
                        "final_potential_energy_kj_mol": omm_res["final_potential_energy_kj_mol"],
                        "energy_delta_kj_mol": omm_res["energy_delta_kj_mol"],
                        "atom_count_with_hydrogens": omm_res["atom_count_with_hydrogens"],
                        "force_field": omm_res["force_field"],
                        "platform": omm_res["platform"],
                    },
                    "output_files": {"minimized_dna_pdb": str(min_path)},
                    "limitations_text": (
                        "Implicit-solvent (GBn2) minimization of the standalone DNA duplex confirms steric validity; "
                        "explicit-solvent counterion MD is required for long-timescale conformational dynamics."
                    ),
                }
            )
        except Exception as exc:
            results.append(
                {
                    "method_name": "DNA Receptor Structural Energy Minimization (Amber14 + GBn2)",
                    "tool_name": "OpenMM",
                    "tool_version": openmm_adapter.get_version(),
                    "compatibility_status": "partial",
                    "value_type": "unavailable",
                    "metrics": {"error": str(exc)},
                    "output_files": {},
                    "limitations_text": (
                        "OpenMM Amber14 minimization could not parse non-standard residues or ligands in the uploaded PDB."
                    ),
                }
            )

    # 3. AutoDock Vina DNA-Drug Rigid Receptor Docking Adapter
    if run_vina_docking and minimized_pdb_path and minimized_pdb_path.exists() and drug_pdbqt_path and drug_pdbqt_path.exists():
        import gc

        gc.collect()
        if progress_cb:
            progress_cb(75, f"Running AutoDock Vina DNA docking (exhaustiveness={vina_exhaustiveness})")
        rec_prep = prepare_dna_receptor_for_docking(project_id, nanocarrier_id, minimized_pdb_path)
        inspected = biopython_adapter.inspect_structure_file(str(minimized_pdb_path), "pdb")
        center = tuple(inspected["bounding_box_angstrom"]["center"])
        docked_out = (
            Config.RESULTS_FOLDER
            / f"project_{project_id}"
            / f"vina_dna_{nanocarrier_id}_docked.pdbqt"
        )
        exhaustiveness = max(1, min(16, int(vina_exhaustiveness)))
        vina_res = docking_adapter.run_vina_docking(
            receptor_pdbqt_path=Path(rec_prep["pdbqt_path"]),
            ligand_pdbqt_path=drug_pdbqt_path,
            output_pdbqt_path=docked_out,
            center=(center[0], center[1], center[2]),
            box_size=(16.0, 16.0, 18.0),
            exhaustiveness=exhaustiveness,
        )
        out_files = {"prepared_receptor_pdbqt": rec_prep["pdbqt_path"]}
        if vina_res.get("executed") and Path(vina_res["output_pdbqt"]).exists():
            out_files["docked_poses_pdbqt"] = vina_res["output_pdbqt"]
            try:
                from integrations import openbabel_adapter

                docked_pdb_text = openbabel_adapter.convert_format(
                    Path(vina_res["output_pdbqt"]).read_text(encoding="utf-8"), "pdbqt", "pdb"
                )
                docked_pdb_path = docked_out.with_suffix(".pdb")
                docked_pdb_path.write_text(docked_pdb_text, encoding="utf-8")
                out_files["docked_poses_pdb"] = str(docked_pdb_path)

                # Build combined DNA receptor + top docked pose PDB for 3Dmol.js complex viewing
                rec_lines = [
                    ln for ln in minimized_pdb_path.read_text(encoding="utf-8").splitlines()
                    if not ln.startswith("END")
                ]
                pose_lines = []
                in_first_model = True
                for ln in docked_pdb_text.splitlines():
                    if ln.startswith("ENDMDL"):
                        in_first_model = False
                        break
                    if in_first_model and ln.startswith(("ATOM", "HETATM")):
                        pose_lines.append("HETATM" + ln[6:])
                complex_path = docked_out.with_name(docked_out.stem + "_complex.pdb")
                complex_path.write_text("\n".join(rec_lines + ["TER"] + pose_lines + ["END"]) + "\n", encoding="utf-8")
                out_files["docked_complex_pdb"] = str(complex_path)
            except Exception:
                pass

        results.append(
            {
                "method_name": "DNA-Drug Molecular Docking",
                "tool_name": vina_res["tool_name"],
                "tool_version": vina_res["tool_version"],
                "compatibility_status": vina_res["compatibility_status"],
                "value_type": vina_res["value_type"],
                "metrics": {
                    **vina_res.get("metrics", {}),
                    "status_message": vina_res.get("message"),
                    "setup_instructions": vina_res.get("setup_instructions"),
                    "prepared_receptor_pdbqt": rec_prep["pdbqt_path"],
                    "prepared_ligand_pdbqt": str(drug_pdbqt_path),
                },
                "output_files": out_files,
                "limitations_text": (
                    "AutoDock Vina uses rigid DNA receptor coordinates and empirical scoring; "
                    "intercalation cavity opening requires induced-fit / MD relaxation and does not prove loading efficiency."
                ),
            }
        )

    return results


def run_liposome_drug_analysis(
    nanocarrier_props: dict[str, Any],
    drug_props: dict[str, Any],
    drug_prep_meta: dict[str, Any],
) -> list[dict[str, Any]]:
    """Carrier-specific liposome-drug partitioning compatibility analysis (Phase 2)."""
    rdkit_desc = drug_props.get("rdkit", {})
    clogp = rdkit_desc.get("clogp")
    tpsa = rdkit_desc.get("tpsa")
    mw = rdkit_desc.get("molecular_weight")
    net_charge = drug_prep_meta.get("net_charge_at_ph", rdkit_desc.get("formal_charge", 0))
    surface_class = nanocarrier_props.get("surface_charge_class", "Unknown")

    if clogp is None:
        raise ValueError("Drug lipophilicity (cLogP) could not be computed.")

    if clogp >= 2.5:
        partition_site = "Lipid Bilayer Hydrophobic Acyl Core"
        loading_strategy = "Passive hydrophobic membrane partitioning"
    elif clogp >= 0.5:
        partition_site = "Lipid-Water Headgroup Interface / Amphiphilic Partitioning"
        loading_strategy = "pH-gradient active remote loading (if ionizable amine/acid) or thin-film hydration"
    else:
        partition_site = "Aqueous Liposomal Lumen"
        loading_strategy = "Passive aqueous encapsulation or active transmembrane gradient loading"

    electrostatic_note = "Neutral electrostatic interaction"
    if net_charge > 0 and surface_class == "Anionic":
        electrostatic_note = "Favorable cationic-drug / anionic-headgroup electrostatic attraction"
    elif net_charge > 0 and surface_class == "Cationic":
        electrostatic_note = "Potential electrostatic repulsion with cationic lipid headgroups"

    return [
        {
            "method_name": "Liposome-Drug Bilayer vs. Aqueous Partitioning Screen",
            "tool_name": "NanoWeave Liposome Partitioning Model (RDKit descriptors)",
            "tool_version": f"RDKit {rdkit_adapter.get_version()}",
            "compatibility_status": "supported",
            "value_type": "predicted",
            "metrics": {
                "predicted_compartment": partition_site,
                "recommended_loading_mechanism": loading_strategy,
                "electrostatic_compatibility": electrostatic_note,
                "drug_clogp": clogp,
                "drug_tpsa": tpsa,
                "drug_mw": mw,
                "drug_net_charge_ph74": net_charge,
                "liposome_packing_parameter": nanocarrier_props.get("weighted_packing_parameter"),
                "cholesterol_rigidity_window_ok": nanocarrier_props.get("cholesterol_rigidity_window_ok"),
            },
            "output_files": {},
            "limitations_text": (
                "Thermodynamic partitioning estimate derived from RDKit cLogP/TPSA and lipid composition; "
                "does not quantify encapsulation efficiency (%) or burst release rate."
            ),
        },
        {
            "method_name": "Rigid-Receptor Molecular Docking (AutoDock Vina)",
            "tool_name": "Compatibility Gate",
            "tool_version": Config.APP_VERSION,
            "compatibility_status": "unsupported",
            "value_type": "unavailable",
            "metrics": {
                "reason": "Composition-only liposome models lack an atomistic equilibrated lipid bilayer receptor; rigid docking is scientifically invalid for fluid bilayers."
            },
            "output_files": {},
            "limitations_text": "Use coarse-grained/atomistic MD (GROMACS/OpenMM with Martini or CHARMM36) for bilayer insertion simulations.",
        },
    ]


def run_polymer_drug_analysis(
    nanocarrier_params: dict[str, Any],
    nanocarrier_props: dict[str, Any],
    drug_props: dict[str, Any],
) -> list[dict[str, Any]]:
    """Carrier-specific polymer-drug matrix miscibility screen (Phase 2)."""
    rdkit_desc = drug_props.get("rdkit", {})
    clogp = rdkit_desc.get("clogp")
    tpsa = rdkit_desc.get("tpsa")
    ideal_low, ideal_high = nanocarrier_props.get("ideal_drug_logp_range", [1.0, 4.5])
    polymer_type = nanocarrier_params.get("polymer_type", "Unknown")

    in_range = clogp is not None and (ideal_low <= clogp <= ideal_high)
    if in_range:
        miscibility_class = f"Favorable hydrophobic/polarity match with {polymer_type} core"
    elif clogp is not None and clogp < ideal_low:
        miscibility_class = f"Lower affinity for {polymer_type} core (elevated aqueous burst-release risk)"
    else:
        miscibility_class = f"Highly lipophilic relative to {polymer_type} range (phase-separation / aggregation risk check advised)"

    return [
        {
            "method_name": "Polymer-Drug Matrix Polarity & Miscibility Screen",
            "tool_name": "NanoWeave Polymeric Compatibility Engine (RDKit descriptors)",
            "tool_version": f"RDKit {rdkit_adapter.get_version()}",
            "compatibility_status": "supported",
            "value_type": "predicted",
            "metrics": {
                "polymer_type": polymer_type,
                "polymer_polarity_class": nanocarrier_props.get("polymer_polarity_class"),
                "ideal_drug_logp_range": [ideal_low, ideal_high],
                "drug_clogp": clogp,
                "drug_tpsa": tpsa,
                "within_ideal_logp_window": in_range,
                "miscibility_assessment": miscibility_class,
                "theoretical_feed_loading_pct": nanocarrier_props.get("theoretical_feed_drug_loading_pct"),
            },
            "output_files": {},
            "limitations_text": (
                "Qualitative logP/polarity window comparison; quantitative Flory-Huggins chi parameters and Hansen solubility "
                "parameters require experimental calorimetry/solubility calibration."
            ),
        },
        {
            "method_name": "Single-Molecule Rigid Receptor Docking",
            "tool_name": "Compatibility Gate",
            "tool_version": Config.APP_VERSION,
            "compatibility_status": "unsupported",
            "value_type": "unavailable",
            "metrics": {
                "reason": "Amorphous polymeric nanoparticles encapsulate drugs inside an entangled polymer matrix rather than a single rigid binding pocket."
            },
            "output_files": {},
            "limitations_text": "Rigid docking is omitted to avoid scientifically invalid binding scores.",
        },
    ]


def run_metallic_drug_analysis(
    nanocarrier_params: dict[str, Any],
    nanocarrier_props: dict[str, Any],
    drug_props: dict[str, Any],
) -> list[dict[str, Any]]:
    """Phase 3 metallic nanoparticle surface-ligand coordination screening and honest method gating."""
    pharm = drug_props.get("pharmacophores", {})
    has_thiol = bool(pharm.get("thiol_anchoring_group"))
    has_amine = bool(pharm.get("protonatable_amine"))
    has_carboxyl = bool(pharm.get("carboxylate_group"))
    core_mat = nanocarrier_params.get("core_material", "Au")
    coating = nanocarrier_params.get("surface_coating", "Citrate")

    if has_thiol and core_mat in {"Au", "Ag"}:
        anchoring = f"Strong covalent-like M-S chemisorption motif (-SH) compatible with {core_mat} surface"
    elif has_amine or has_carboxyl:
        anchoring = f"Weak-to-moderate coordination/electrostatic functional groups (amine/carboxylate) for {coating}-capped {core_mat}"
    else:
        anchoring = f"No direct thiol/amine/carboxyl anchoring motif detected; relies on hydrophobic/steric shell partitioning in {coating}"

    return [
        {
            "method_name": "Metallic Surface-Ligand Coordination Motif Screen",
            "tool_name": "RDKit SMARTS Surface-Anchor Scanner",
            "tool_version": f"RDKit {rdkit_adapter.get_version()}",
            "compatibility_status": "supported",
            "value_type": "calculated",
            "metrics": {
                "core_material": core_mat,
                "surface_coating": coating,
                "surface_area_to_volume_nm_inv": nanocarrier_props.get("surface_area_to_volume_nm_inv"),
                "drug_has_thiol_anchor": has_thiol,
                "drug_has_amine_anchor": has_amine,
                "drug_has_carboxyl_anchor": has_carboxyl,
                "anchoring_assessment": anchoring,
            },
            "output_files": {},
            "limitations_text": (
                "SMARTS functional-group screening only; surface binding energetics require DFT or metal-parametrized MD."
            ),
        },
        {
            "method_name": "Classical Organic Force-Field Docking (AutoDock Vina)",
            "tool_name": "Compatibility Gate",
            "tool_version": Config.APP_VERSION,
            "compatibility_status": "unsupported",
            "value_type": "unavailable",
            "metrics": {
                "reason": "Standard AutoDock Vina scoring functions lack validated parameters for noble-metal/metal-oxide surface chemisorption and image-charge polarization."
            },
            "output_files": {},
            "limitations_text": "Use DFT (Quantum ESPRESSO / ORCA) or InterfaceFF/GolP force fields for metallic surface adsorption.",
        },
    ]
