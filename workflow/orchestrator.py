"""Central automated workflow orchestrator for NanoWeave."""

from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from database.db import db
from database.models import (
    AnalysisJob,
    AnalysisResult,
    Drug,
    EvaluationResult,
    MolecularStructure,
    Nanocarrier,
    Project,
)
from integrations import biopython_adapter, openbabel_adapter, openmm_adapter, rdkit_adapter
from modules.evaluation.evaluator import evaluate_project_candidates
from modules.interaction_analysis.analyzers import (
    run_dna_drug_interaction_analysis,
    run_liposome_drug_analysis,
    run_metallic_drug_analysis,
    run_polymer_drug_analysis,
)
from modules.molecular_preparation.service import prepare_drug_structures
from modules.nanocarrier_design.designer import sha256_text
from workflow.task_manager import task_manager
from workflow.workflow_registry import register_default_workflows, registry


def launch_interaction_workflow(
    project_id: int,
    nanocarrier_id: int,
    drug_id: int,
    parameters: dict[str, Any] | None = None,
    sync: bool = False,
) -> AnalysisJob:
    """Validate inputs, create a Pending AnalysisJob, and submit it for execution."""
    register_default_workflows()
    project = db.session.get(Project, project_id)
    if not project:
        raise ValueError(f"Project #{project_id} not found.")
    nc = db.session.get(Nanocarrier, nanocarrier_id)
    if not nc or nc.project_id != project_id:
        raise ValueError(f"Nanocarrier #{nanocarrier_id} does not belong to Project #{project_id}.")
    drug = db.session.get(Drug, drug_id)
    if not drug or drug.project_id != project_id:
        raise ValueError(f"Drug #{drug_id} does not belong to Project #{project_id}.")

    spec = registry.get_spec(nc.category)
    job = AnalysisJob(
        project_id=project_id,
        nanocarrier_id=nanocarrier_id,
        drug_id=drug_id,
        workflow_type=spec.category_id,
        status="Pending",
        progress_pct=0,
        current_step="Queued for execution",
        parameters_json=parameters or {},
        software_versions_json={
            "biopython": biopython_adapter.get_version(),
            "rdkit": rdkit_adapter.get_version(),
            "openmm": openmm_adapter.get_version(),
            **openbabel_adapter.get_versions(),
        },
        execution_log=f"[{_ts()}] Job created for {nc.name} ({nc.category}) + {drug.name}.",
    )
    db.session.add(job)
    project.status = "Running"
    db.session.commit()

    task_manager.submit_job(job.id, _execute_job, sync=sync)
    if sync:
        db.session.refresh(job)
    return job


def _execute_job(job_id: int) -> None:
    """Worker entrypoint executing the registered workflow for an AnalysisJob."""
    register_default_workflows()
    job = db.session.get(AnalysisJob, job_id)
    if not job:
        return

    job.status = "Running"
    job.started_at = datetime.now(timezone.utc)
    job.progress_pct = 15
    job.current_step = "Validating input structures"
    job.execution_log += f"\n[{_ts()}] Validating inputs for '{job.workflow_type}'."
    db.session.commit()

    nc = db.session.get(Nanocarrier, job.nanocarrier_id)
    drug = db.session.get(Drug, job.drug_id)
    project = db.session.get(Project, job.project_id)
    if not nc or not drug or not project:
        return

    # Ensure drug is prepared (3D conformer + pH 7.4 + PDBQT)
    job.progress_pct = 30
    job.current_step = "Preparing molecular structures"
    db.session.commit()
    drug_prep_meta = (drug.properties_json or {}).get("preparation_metadata", {})
    drug_pdbqt = MolecularStructure.query.filter_by(
        project_id=project.id, entity_type="drug", entity_id=drug.id, file_format="pdbqt"
    ).first()

    if drug.preparation_status != "prepared" or not drug_pdbqt:
        job.execution_log += f"\n[{_ts()}] Preparing drug '{drug.name}' (ETKDGv3 + OpenBabel pH 7.4 + Meeko PDBQT)..."
        db.session.commit()
        raw_sdf_rec = MolecularStructure.query.filter_by(
            project_id=project.id, entity_type="drug", entity_id=drug.id, file_format="sdf", is_prepared=False
        ).first()
        raw_sdf_text = Path(raw_sdf_rec.file_path).read_text(encoding="utf-8") if raw_sdf_rec and Path(raw_sdf_rec.file_path).exists() else None
        prep = prepare_drug_structures(
            project_id=project.id,
            drug_id=drug.id,
            drug_name=drug.name,
            smiles=drug.canonical_smiles or drug.smiles,
            raw_sdf_text=raw_sdf_text,
            ph=float((job.parameters_json or {}).get("ph", 7.4)),
        )
        for f in prep["files"]:
            db.session.add(
                MolecularStructure(
                    project_id=project.id,
                    entity_type="drug",
                    entity_id=drug.id,
                    label=f"{drug.name} (Prepared {f['format'].upper()})",
                    file_format=f["format"],
                    file_path=f["path"],
                    is_prepared=True,
                    preparation_tool=f["tool"],
                    checksum_sha256=f["checksum"],
                )
            )
        props = dict(drug.properties_json or {})
        props["preparation_metadata"] = prep["preparation_metadata"]
        drug.properties_json = props
        drug.preparation_status = "prepared"
        drug.preparation_notes = f"Prepared at pH {prep['preparation_metadata']['ph']} via RDKit/OpenBabel/Meeko."
        drug_prep_meta = prep["preparation_metadata"]
        db.session.commit()
        drug_pdbqt = MolecularStructure.query.filter_by(
            project_id=project.id, entity_type="drug", entity_id=drug.id, file_format="pdbqt"
        ).first()

    job.progress_pct = 45
    job.current_step = "Selecting compatible analysis methods"
    job.execution_log += f"\n[{_ts()}] Selecting compatible methods for '{nc.category}'."
    db.session.commit()

    job.progress_pct = 60
    job.current_step = "Running computational analysis"
    job.execution_log += f"\n[{_ts()}] Executing registered pipeline for '{nc.category}'."
    db.session.commit()

    handler = registry.get_handler(nc.category)
    raw_results = handler(job, nc, drug, drug_prep_meta, drug_pdbqt)

    # Guard in case the parent project was deleted mid-run
    db.session.expire_all()
    if not db.session.get(Project, project.id) or not db.session.get(AnalysisJob, job.id):
        return

    job.progress_pct = 80
    job.current_step = "Processing results"
    db.session.commit()

    # Clear prior results for same (nanocarrier, drug) before storing latest run
    AnalysisResult.query.filter_by(project_id=project.id, nanocarrier_id=nc.id, drug_id=drug.id).delete()
    for r in raw_results:
        db.session.add(
            AnalysisResult(
                job_id=job.id,
                project_id=project.id,
                nanocarrier_id=nc.id,
                drug_id=drug.id,
                method_name=r["method_name"],
                tool_name=r["tool_name"],
                tool_version=r["tool_version"],
                compatibility_status=r["compatibility_status"],
                value_type=r["value_type"],
                metrics_json=r["metrics"],
                output_files_json=r["output_files"],
                limitations_text=r["limitations_text"],
            )
        )
        # Register newly created PDB structures (OpenMM minimized DNA & Vina docked complex) without duplicating paths
        out_files = r.get("output_files") or {}
        for key, etype, label_suffix in (
            ("minimized_dna_pdb", "nanocarrier", f"{nc.name} (OpenMM Minimized PDB)"),
            ("docked_complex_pdb", "docked_pose", f"{nc.name} + {drug.name} (Docked Complex PDB)"),
        ):
            fpath = out_files.get(key)
            if fpath and Path(fpath).exists():
                existing = MolecularStructure.query.filter_by(project_id=project.id, file_path=fpath).first()
                if not existing:
                    db.session.add(
                        MolecularStructure(
                            project_id=project.id,
                            entity_type=etype,
                            entity_id=nc.id,
                            label=label_suffix,
                            file_format="pdb",
                            file_path=fpath,
                            is_prepared=True,
                            preparation_tool=f"{r['tool_name']} {r['tool_version']}",
                            checksum_sha256=sha256_text(Path(fpath).read_text(encoding="utf-8")),
                        )
                    )
    db.session.commit()

    # Refresh project-wide evaluations
    job.progress_pct = 85
    job.current_step = "Updating evaluation and comparison"
    db.session.commit()
    refresh_project_evaluations(project.id)

    job.progress_pct = 100
    job.status = "Completed"
    job.current_step = "Workflow completed"
    job.completed_at = datetime.now(timezone.utc)
    job.execution_log += f"\n[{_ts()}] Completed {len(raw_results)} analysis steps and updated evaluations."
    project.status = "Analyzed"
    db.session.commit()


def execute_dna_pipeline(
    job: AnalysisJob,
    nc: Nanocarrier,
    drug: Drug,
    drug_prep_meta: dict[str, Any],
    drug_pdbqt: MolecularStructure | None,
) -> list[dict[str, Any]]:
    """Phase 1 DNA-drug pipeline."""
    dna_pdb = MolecularStructure.query.filter_by(
        project_id=nc.project_id, entity_type="nanocarrier", entity_id=nc.id, file_format="pdb", is_prepared=False
    ).first()
    if not dna_pdb:
        dna_pdb = MolecularStructure.query.filter_by(
            project_id=nc.project_id, entity_type="nanocarrier", entity_id=nc.id, file_format="pdb"
        ).first()

    def _update_progress(pct: int, step_msg: str) -> None:
        j = db.session.get(AnalysisJob, job.id)
        if j:
            j.progress_pct = pct
            j.current_step = step_msg
            j.execution_log = (j.execution_log or "") + f"\n[{_ts()}] {step_msg}..."
            db.session.commit()

    return run_dna_drug_interaction_analysis(
        project_id=nc.project_id,
        nanocarrier_id=nc.id,
        nanocarrier_props=nc.computed_properties_json or {},
        drug_props=drug.properties_json or {},
        drug_prep_meta=drug_prep_meta,
        dna_pdb_path=Path(dna_pdb.file_path) if dna_pdb else None,
        drug_pdbqt_path=Path(drug_pdbqt.file_path) if drug_pdbqt else None,
        run_openmm_minimization=bool((job.parameters_json or {}).get("run_openmm", True)),
        run_vina_docking=bool((job.parameters_json or {}).get("run_vina", True)),
        vina_exhaustiveness=int((job.parameters_json or {}).get("vina_exhaustiveness", 2)),
        progress_cb=_update_progress,
    )


def execute_liposome_pipeline(
    job: AnalysisJob,
    nc: Nanocarrier,
    drug: Drug,
    drug_prep_meta: dict[str, Any],
    drug_pdbqt: MolecularStructure | None,
) -> list[dict[str, Any]]:
    """Phase 2 Liposome-drug pipeline."""
    return run_liposome_drug_analysis(
        nanocarrier_props=nc.computed_properties_json or {},
        drug_props=drug.properties_json or {},
        drug_prep_meta=drug_prep_meta,
    )


def execute_polymer_pipeline(
    job: AnalysisJob,
    nc: Nanocarrier,
    drug: Drug,
    drug_prep_meta: dict[str, Any],
    drug_pdbqt: MolecularStructure | None,
) -> list[dict[str, Any]]:
    """Phase 2 Polymeric nanoparticle-drug pipeline."""
    return run_polymer_drug_analysis(
        nanocarrier_params=nc.parameters_json or {},
        nanocarrier_props=nc.computed_properties_json or {},
        drug_props=drug.properties_json or {},
    )


def execute_metallic_pipeline(
    job: AnalysisJob,
    nc: Nanocarrier,
    drug: Drug,
    drug_prep_meta: dict[str, Any],
    drug_pdbqt: MolecularStructure | None,
) -> list[dict[str, Any]]:
    """Phase 3 Metallic nanoparticle-drug pipeline."""
    return run_metallic_drug_analysis(
        nanocarrier_params=nc.parameters_json or {},
        nanocarrier_props=nc.computed_properties_json or {},
        drug_props=drug.properties_json or {},
    )


def refresh_project_evaluations(project_id: int) -> list[EvaluationResult]:
    """Recompute and persist EvaluationResult rows for a project."""
    ncs = Nanocarrier.query.filter_by(project_id=project_id).order_by(Nanocarrier.id).all()
    drugs = Drug.query.filter_by(project_id=project_id).order_by(Drug.id).all()
    results = AnalysisResult.query.filter_by(project_id=project_id).order_by(AnalysisResult.id).all()

    evaluated = evaluate_project_candidates(ncs, drugs, results)
    EvaluationResult.query.filter_by(project_id=project_id).delete()
    saved: list[EvaluationResult] = []
    for item in evaluated:
        rec = EvaluationResult(
            project_id=project_id,
            nanocarrier_id=item["nanocarrier_id"],
            drug_id=item["drug_id"],
            criteria_json=item["criteria"],
            strengths_json=item["strengths"],
            limitations_json=item["limitations"],
            missing_analyses_json=item["missing_analyses"],
            comparative_rank=item["comparative_rank"],
            ranking_justification=item["ranking_justification"],
        )
        db.session.add(rec)
        saved.append(rec)
    db.session.commit()
    return saved


def _ts() -> str:
    return datetime.now(timezone.utc).strftime("%H:%M:%S")
