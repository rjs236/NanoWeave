"""Transparent nanocarrier evaluation and comparative analysis engine.

Never combines incomparable physical units or disparate methodologies into an
arbitrary universal score. Distinguishes calculated, predicted, experimental,
and unavailable metrics, and ranks candidates only when scientifically justified.
"""

from __future__ import annotations

from typing import Any

from database.models import AnalysisResult, Drug, Nanocarrier


def evaluate_project_candidates(
    nanocarriers: list[Nanocarrier],
    drugs: list[Drug],
    results: list[AnalysisResult],
) -> list[dict[str, Any]]:
    """Build transparent per-candidate evaluations and scientifically justified comparisons."""
    if not nanocarriers:
        return []

    primary_drug = drugs[0] if drugs else None
    evaluations: list[dict[str, Any]] = []

    for nc in nanocarriers:
        nc_results = [r for r in results if r.nanocarrier_id == nc.id]
        if primary_drug:
            nc_drug_results = [r for r in nc_results if r.drug_id == primary_drug.id or r.drug_id is None]
        else:
            nc_drug_results = nc_results

        criteria: dict[str, Any] = {}
        strengths: list[str] = []
        limitations: list[str] = []
        missing_analyses: list[str] = []

        props = nc.computed_properties_json or {}
        params = nc.parameters_json or {}

        # Extract carrier-specific calculated criteria
        if nc.category == "dna_nanostructure":
            seq_m = props.get("sequence_metrics", {})
            motifs = props.get("binding_motifs", {})
            if seq_m:
                criteria["length_nt"] = {"value": seq_m.get("length_nt"), "unit": "nt", "value_type": "calculated"}
                criteria["gc_content_pct"] = {"value": seq_m.get("gc_content_pct"), "unit": "%", "value_type": "calculated"}
                criteria["tm_nearest_neighbor_c"] = {"value": seq_m.get("tm_nearest_neighbor_c"), "unit": "°C", "value_type": "calculated"}
                criteria["molecular_weight_ds_da"] = {"value": seq_m.get("molecular_weight_ds_da"), "unit": "Da", "value_type": "calculated"}
            if motifs:
                criteria["intercalation_step_density_pct"] = {
                    "value": motifs.get("intercalation_step_density_pct"),
                    "unit": "%",
                    "value_type": "calculated",
                }
                criteria["anthracycline_sites"] = {
                    "value": len(motifs.get("anthracycline_preferred_contexts", [])),
                    "unit": "sites",
                    "value_type": "calculated",
                }
                if motifs.get("intercalation_step_density_pct", 0) >= 20.0:
                    strengths.append(
                        f"High CpG/GpC intercalation step density ({motifs['intercalation_step_density_pct']}%)."
                    )
                if motifs.get("is_palindromic_duplex"):
                    limitations.append("Self-complementary sequence may compete with hairpin or homodimer folding.")
            if seq_m and seq_m.get("tm_nearest_neighbor_c", 0) >= 50.0:
                strengths.append(f"Thermally stable duplex under configured [Na+] (Tm = {seq_m['tm_nearest_neighbor_c']} °C).")
            elif seq_m and seq_m.get("tm_nearest_neighbor_c", 0) < 37.0:
                limitations.append(
                    f"Calculated duplex Tm ({seq_m['tm_nearest_neighbor_c']} °C) is below physiological 37 °C; risk of strand dissociation."
                )

        elif nc.category == "liposome":
            criteria["weighted_packing_parameter"] = {
                "value": props.get("weighted_packing_parameter"),
                "unit": "dimensionless",
                "value_type": "calculated",
            }
            criteria["surface_charge_class"] = {
                "value": props.get("surface_charge_class"),
                "unit": "",
                "value_type": "calculated",
            }
            criteria["cholesterol_mol_pct"] = {
                "value": props.get("cholesterol_mol_pct"),
                "unit": "mol%",
                "value_type": "calculated",
            }
            if props.get("cholesterol_rigidity_window_ok"):
                strengths.append("Cholesterol content falls in the 15-45 mol% bilayer-stabilizing window.")
            else:
                limitations.append("Cholesterol mol% is outside 15-45 mol%; verify membrane permeability experimentally.")
            limitations.append("Rigid-receptor molecular docking is unsupported for fluid lipid compositions without an equilibrated bilayer PDB.")

        elif nc.category == "polymeric_nanoparticle":
            criteria["polymer_type"] = {"value": params.get("polymer_type"), "unit": "", "value_type": "input"}
            criteria["theoretical_feed_loading_pct"] = {
                "value": props.get("theoretical_feed_drug_loading_pct"),
                "unit": "% w/w",
                "value_type": "calculated",
            }
            strengths.append(f"Defined {params.get('polymer_type')} matrix polarity profile ({props.get('polymer_polarity_class')}).")
            limitations.append("Single-molecule rigid docking is unsupported for amorphous polymeric matrices.")

        elif nc.category == "metallic_nanoparticle":
            criteria["core_material"] = {"value": params.get("core_material"), "unit": "", "value_type": "input"}
            criteria["diameter_nm"] = {"value": params.get("diameter_nm"), "unit": "nm", "value_type": "input"}
            criteria["surface_area_to_volume_nm_inv"] = {
                "value": props.get("surface_area_to_volume_nm_inv"),
                "unit": "nm^-1",
                "value_type": "calculated",
            }
            strengths.append(f"High surface-area-to-volume ratio ({props.get('surface_area_to_volume_nm_inv')} nm^-1) for surface functionalization.")
            limitations.append("Empirical organic force-field docking is unsupported on metallic/oxide surfaces without DFT or metal-specific potentials.")

        # Inspect attached computational analysis results
        if not nc_drug_results:
            missing_analyses.append("No interaction workflow executed yet for this nanocarrier.")
        for res in nc_drug_results:
            m = res.metrics_json or {}
            if res.compatibility_status == "external_tool_missing":
                missing_analyses.append(f"{res.method_name}: external tool ({res.tool_name}) not installed.")
                criteria["docking_affinity_kcal_mol"] = {
                    "value": "Unavailable (tool missing)",
                    "unit": "kcal/mol",
                    "value_type": "unavailable",
                }
            elif res.compatibility_status == "unsupported":
                missing_analyses.append(f"{res.method_name}: scientifically unsupported for {nc.category}.")
            elif res.compatibility_status == "partial":
                missing_analyses.append(f"{res.method_name}: partial/failed ({m.get('error', 'see log')}).")
            else:
                if "best_affinity_kcal_mol" in m and m["best_affinity_kcal_mol"] is not None:
                    criteria["docking_affinity_kcal_mol"] = {
                        "value": m["best_affinity_kcal_mol"],
                        "unit": "kcal/mol",
                        "value_type": res.value_type,
                    }
                    strengths.append(f"AutoDock Vina best affinity: {m['best_affinity_kcal_mol']} kcal/mol.")
                if "final_potential_energy_kj_mol" in m:
                    criteria["openmm_minimized_energy_kj_mol"] = {
                        "value": m["final_potential_energy_kj_mol"],
                        "unit": "kJ/mol",
                        "value_type": res.value_type,
                    }
                    strengths.append(
                        f"OpenMM Amber14+GBn2 relaxation converged ({m['final_potential_energy_kj_mol']} kJ/mol)."
                    )
                if "mechanistic_binding_mode" in m:
                    criteria["mechanistic_binding_mode"] = {
                        "value": m["mechanistic_binding_mode"],
                        "unit": "",
                        "value_type": res.value_type,
                    }
                if "predicted_compartment" in m:
                    criteria["predicted_compartment"] = {
                        "value": m["predicted_compartment"],
                        "unit": "",
                        "value_type": res.value_type,
                    }
                if "miscibility_assessment" in m:
                    criteria["miscibility_assessment"] = {
                        "value": m["miscibility_assessment"],
                        "unit": "",
                        "value_type": res.value_type,
                    }
                    if m.get("within_ideal_logp_window"):
                        strengths.append("Drug cLogP lies inside the target polymer polarity window.")
                    else:
                        limitations.append("Drug cLogP falls outside the ideal polarity window for this polymer.")
                if "anchoring_assessment" in m:
                    criteria["anchoring_assessment"] = {
                        "value": m["anchoring_assessment"],
                        "unit": "",
                        "value_type": res.value_type,
                    }

        # Universal scientific caveat
        limitations.append(
            "Computational compatibility and docking indicators do NOT establish experimental encapsulation efficiency, release kinetics, or therapeutic efficacy."
        )

        evaluations.append(
            {
                "nanocarrier_id": nc.id,
                "nanocarrier_name": nc.name,
                "category": nc.category,
                "drug_id": primary_drug.id if primary_drug else None,
                "drug_name": primary_drug.name if primary_drug else None,
                "criteria": criteria,
                "strengths": strengths,
                "limitations": limitations,
                "missing_analyses": missing_analyses,
                "comparative_rank": None,
                "ranking_justification": "",
            }
        )

    _assign_justified_ranks(evaluations)
    return evaluations


def _assign_justified_ranks(evaluations: list[dict[str, Any]]) -> None:
    """Rank candidates ONLY within the same nanocarrier category on a single comparable metric."""
    categories = {ev["category"] for ev in evaluations}
    if len(evaluations) < 2:
        for ev in evaluations:
            ev["comparative_rank"] = None
            ev["ranking_justification"] = "Single candidate evaluated; comparative ranking requires >= 2 comparable candidates."
        return

    if len(categories) > 1:
        for ev in evaluations:
            ev["comparative_rank"] = None
            ev["ranking_justification"] = (
                "Ranking withheld: project contains candidates across multiple nanocarrier categories "
                "with physically incomparable metrics."
            )
        return

    cat = next(iter(categories))
    if cat == "dna_nanostructure":
        # Prefer Vina affinity if ALL candidates have numeric Vina affinity
        vina_vals = [
            ev["criteria"].get("docking_affinity_kcal_mol", {}).get("value") for ev in evaluations
        ]
        if all(isinstance(v, (int, float)) for v in vina_vals):
            ordered = sorted(evaluations, key=lambda e: e["criteria"]["docking_affinity_kcal_mol"]["value"])
            for idx, ev in enumerate(ordered, start=1):
                ev["comparative_rank"] = idx
                ev["ranking_justification"] = (
                    f"Ranked #{idx} among DNA nanostructures solely by predicted AutoDock Vina affinity "
                    f"({ev['criteria']['docking_affinity_kcal_mol']['value']} kcal/mol)."
                )
            return

        # Otherwise compare by CpG/GpC intercalation step density + Tm if all candidates have sequence metrics
        dens_vals = [
            ev["criteria"].get("intercalation_step_density_pct", {}).get("value") for ev in evaluations
        ]
        if all(isinstance(v, (int, float)) for v in dens_vals):
            ordered = sorted(
                evaluations,
                key=lambda e: (
                    e["criteria"]["intercalation_step_density_pct"]["value"],
                    e["criteria"].get("tm_nearest_neighbor_c", {}).get("value") or 0.0,
                ),
                reverse=True,
            )
            for idx, ev in enumerate(ordered, start=1):
                ev["comparative_rank"] = idx
                ev["ranking_justification"] = (
                    f"Ranked #{idx} among DNA duplexes by calculated CpG/GpC intercalation step density "
                    f"({ev['criteria']['intercalation_step_density_pct']['value']}%, tie-broken by Tm °C). "
                    "Docking affinity not included (external Vina CLI unavailable)."
                )
            return

    for ev in evaluations:
        ev["comparative_rank"] = None
        ev["ranking_justification"] = (
            f"Ranking withheld for {cat}: quantitative head-to-head ranking is omitted where comparable "
            "free-energy or experimental assay metrics are unavailable."
        )
