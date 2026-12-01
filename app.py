"""NanoWeave Flask application factory, page routes, and REST APIs."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from flask import Flask, Response, jsonify, render_template, request, send_file
from werkzeug.utils import secure_filename

from config import Config
from database.db import db, init_db
from database.models import (
    AnalysisJob,
    AnalysisResult,
    Drug,
    EvaluationResult,
    GeneratedReport,
    MolecularStructure,
    Nanocarrier,
    Project,
    User,
    ensure_default_user,
)
from integrations import (
    biopython_adapter,
    docking_adapter,
    openbabel_adapter,
    openmm_adapter,
    rdkit_adapter,
)
from integrations.pubchem import PubChemError, PubChemNotFoundError
from modules.drug_selection.service import (
    fetch_drug_from_pubchem,
    load_drug_from_structure_or_smiles,
)
from modules.molecular_preparation.service import prepare_drug_structures
from modules.nanocarrier_design.designer import (
    METALLIC_CORE_LIBRARY,
    POLYMER_LIBRARY,
    design_dna_nanocarrier,
    design_liposome_nanocarrier,
    design_metallic_nanocarrier,
    design_polymeric_nanocarrier,
    save_structure_file,
    sha256_text,
)
from modules.reporting.report_generator import generate_csv_report, generate_pdf_report
from modules.visualisation.charts import (
    build_candidate_comparison_chart,
    build_dna_profile_chart,
    build_drug_descriptor_chart,
)
from workflow.orchestrator import launch_interaction_workflow, refresh_project_evaluations
from workflow.task_manager import task_manager
from workflow.workflow_registry import register_default_workflows, registry


def create_app(test_config: dict[str, Any] | None = None) -> Flask:
    """Create and configure the NanoWeave Flask application."""
    app = Flask(
        __name__,
        template_folder=str(Config.BASE_DIR / "frontend" / "templates"),
        static_folder=str(Config.BASE_DIR / "frontend" / "static"),
    )
    app.config.from_object(Config)
    if test_config:
        app.config.update(test_config)

    Config.ensure_directories()
    init_db(app)
    task_manager.init_app(app)
    register_default_workflows()

    # ------------------------------------------------------------------
    # Helper: resolve active project id from query/body or latest project
    # ------------------------------------------------------------------
    def _resolve_active_project() -> Project | None:
        pid = request.args.get("project_id", type=int)
        if pid:
            return db.session.get(Project, pid)
        return Project.query.order_by(Project.updated_at.desc(), Project.id.desc()).first()

    # ------------------------------------------------------------------
    # Page Routes (13 research dashboard pages)
    # ------------------------------------------------------------------
    @app.route("/")
    def page_home() -> str:
        return render_template("home.html", active_page="home", specs=registry.list_specs())

    @app.route("/dashboard")
    def page_dashboard() -> str:
        projects = Project.query.order_by(Project.updated_at.desc(), Project.id.desc()).all()
        total_projects = len(projects)
        completed_jobs = AnalysisJob.query.filter_by(status="Completed").count()
        running_jobs = AnalysisJob.query.filter(AnalysisJob.status.in_(["Pending", "Running"])).count()
        saved_reports = GeneratedReport.query.count()
        recent_jobs = AnalysisJob.query.order_by(AnalysisJob.created_at.desc()).limit(5).all()
        recent_reports = GeneratedReport.query.order_by(GeneratedReport.created_at.desc()).limit(5).all()
        return render_template(
            "dashboard.html",
            active_page="dashboard",
            total_projects=total_projects,
            completed_jobs=completed_jobs,
            running_jobs=running_jobs,
            saved_reports=saved_reports,
            recent_projects=projects[:6],
            recent_jobs=recent_jobs,
            recent_reports=recent_reports,
            specs=registry.list_specs(),
            active_project=_resolve_active_project(),
        )

    @app.route("/projects/new")
    def page_create_project() -> str:
        return render_template(
            "create_project.html",
            active_page="create_project",
            specs=registry.list_specs(),
            active_project=_resolve_active_project(),
        )

    @app.route("/nanocarrier-selection")
    def page_nanocarrier_selection() -> str:
        projects = Project.query.order_by(Project.id.desc()).all()
        return render_template(
            "nanocarrier_selection.html",
            active_page="nanocarrier_selection",
            specs=registry.list_specs(),
            projects=projects,
            active_project=_resolve_active_project(),
        )

    @app.route("/nanocarrier-design")
    def page_nanocarrier_design() -> str:
        projects = Project.query.order_by(Project.id.desc()).all()
        return render_template(
            "nanocarrier_design.html",
            active_page="nanocarrier_design",
            projects=projects,
            active_project=_resolve_active_project(),
            polymer_library=POLYMER_LIBRARY,
            metallic_library=METALLIC_CORE_LIBRARY,
        )

    @app.route("/drug-selection")
    def page_drug_selection() -> str:
        projects = Project.query.order_by(Project.id.desc()).all()
        return render_template(
            "drug_selection.html",
            active_page="drug_selection",
            projects=projects,
            active_project=_resolve_active_project(),
        )

    @app.route("/molecular-preparation")
    def page_molecular_preparation() -> str:
        projects = Project.query.order_by(Project.id.desc()).all()
        return render_template(
            "molecular_preparation.html",
            active_page="molecular_preparation",
            projects=projects,
            active_project=_resolve_active_project(),
        )

    @app.route("/interaction-analysis")
    def page_interaction_analysis() -> str:
        projects = Project.query.order_by(Project.id.desc()).all()
        return render_template(
            "interaction_analysis.html",
            active_page="interaction_analysis",
            projects=projects,
            active_project=_resolve_active_project(),
            tool_status=docking_adapter.get_tool_availability(),
        )

    @app.route("/evaluation")
    def page_evaluation() -> str:
        projects = Project.query.order_by(Project.id.desc()).all()
        return render_template(
            "evaluation.html",
            active_page="evaluation",
            projects=projects,
            active_project=_resolve_active_project(),
        )

    @app.route("/visualisation")
    def page_visualisation() -> str:
        projects = Project.query.order_by(Project.id.desc()).all()
        return render_template(
            "visualisation.html",
            active_page="visualisation",
            projects=projects,
            active_project=_resolve_active_project(),
        )

    @app.route("/reports")
    def page_reports() -> str:
        projects = Project.query.order_by(Project.id.desc()).all()
        return render_template(
            "reports.html",
            active_page="reports",
            projects=projects,
            active_project=_resolve_active_project(),
        )

    @app.route("/history")
    def page_history() -> str:
        projects = Project.query.order_by(Project.created_at.desc()).all()
        jobs = AnalysisJob.query.order_by(AnalysisJob.created_at.desc()).limit(50).all()
        reports = GeneratedReport.query.order_by(GeneratedReport.created_at.desc()).limit(30).all()
        return render_template(
            "history.html",
            active_page="history",
            projects=projects,
            jobs=jobs,
            reports=reports,
            active_project=_resolve_active_project(),
        )

    @app.route("/settings")
    def page_settings() -> str:
        user = ensure_default_user()
        versions = {
            "app_version": Config.APP_VERSION,
            "biopython": biopython_adapter.get_version(),
            "rdkit": rdkit_adapter.get_version(),
            "openmm": openmm_adapter.get_version(),
            **openbabel_adapter.get_versions(),
        }
        return render_template(
            "settings.html",
            active_page="settings",
            user=user,
            versions=versions,
            tool_status=docking_adapter.get_tool_availability(),
            task_backend=task_manager.backend_mode,
            active_project=_resolve_active_project(),
        )

    # ------------------------------------------------------------------
    # REST API Routes
    # ------------------------------------------------------------------
    @app.get("/api/health")
    def api_health() -> Response:
        return jsonify({"status": "ok", "app": Config.APP_NAME, "version": Config.APP_VERSION})

    @app.get("/api/workflows/registry")
    def api_workflow_registry() -> Response:
        return jsonify({"categories": registry.list_specs()})

    @app.get("/api/projects")
    def api_list_projects() -> Response:
        projects = Project.query.order_by(Project.updated_at.desc(), Project.id.desc()).all()
        return jsonify({"projects": [p.to_dict() for p in projects]})

    @app.post("/api/projects")
    def api_create_project() -> tuple[Response, int]:
        data = request.get_json(silent=True) or {}
        name = (data.get("name") or "").strip()
        category = (data.get("nanocarrier_category") or "").strip()
        if not name:
            return jsonify({"error": "Project name is required."}), 400
        try:
            registry.get_spec(category)
        except ValueError as exc:
            return jsonify({"error": str(exc)}), 400

        user = ensure_default_user()
        proj = Project(
            user_id=user.id,
            name=name,
            description=(data.get("description") or "").strip(),
            objective=(data.get("objective") or "").strip(),
            nanocarrier_category=category,
            status="Active",
        )
        db.session.add(proj)
        db.session.commit()
        return jsonify({"project": proj.to_dict()}), 201

    @app.patch("/api/projects/<int:project_id>")
    def api_update_project(project_id: int) -> tuple[Response, int]:
        proj = db.session.get(Project, project_id)
        if not proj:
            return jsonify({"error": "Project not found."}), 404
        data = request.get_json(silent=True) or {}
        if "nanocarrier_category" in data:
            try:
                registry.get_spec(data["nanocarrier_category"])
            except ValueError as exc:
                return jsonify({"error": str(exc)}), 400
            proj.nanocarrier_category = data["nanocarrier_category"]
        if "name" in data and str(data["name"]).strip():
            proj.name = str(data["name"]).strip()
        if "description" in data:
            proj.description = str(data["description"])
        if "objective" in data:
            proj.objective = str(data["objective"])
        db.session.commit()
        return jsonify({"project": proj.to_dict()}), 200

    @app.delete("/api/projects/<int:project_id>")
    def api_delete_project(project_id: int) -> tuple[Response, int]:
        proj = db.session.get(Project, project_id)
        if not proj:
            return jsonify({"error": "Project not found."}), 404
        db.session.delete(proj)
        db.session.commit()
        return jsonify({"deleted": project_id}), 200

    @app.get("/api/projects/<int:project_id>/overview")
    def api_project_overview(project_id: int) -> tuple[Response, int]:
        proj = db.session.get(Project, project_id)
        if not proj:
            return jsonify({"error": "Project not found."}), 404

        ncs = [n.to_dict() for n in Nanocarrier.query.filter_by(project_id=project_id).order_by(Nanocarrier.id).all()]
        drugs = [d.to_dict() for d in Drug.query.filter_by(project_id=project_id).order_by(Drug.id).all()]
        structures = [
            s.to_dict() for s in MolecularStructure.query.filter_by(project_id=project_id).order_by(MolecularStructure.id).all()
        ]
        jobs = [j.to_dict() for j in AnalysisJob.query.filter_by(project_id=project_id).order_by(AnalysisJob.id.desc()).all()]
        results = [r.to_dict() for r in AnalysisResult.query.filter_by(project_id=project_id).order_by(AnalysisResult.id).all()]
        evals = [e.to_dict() for e in EvaluationResult.query.filter_by(project_id=project_id).order_by(EvaluationResult.id).all()]
        reports = [rep.to_dict() for rep in GeneratedReport.query.filter_by(project_id=project_id).order_by(GeneratedReport.id.desc()).all()]

        return jsonify({
            "project": proj.to_dict(),
            "nanocarriers": ncs,
            "drugs": drugs,
            "structures": structures,
            "jobs": jobs,
            "results": results,
            "evaluations": evals,
            "reports": reports,
        }), 200

    # ------------------------------------------------------------------
    # Nanocarrier Design APIs
    # ------------------------------------------------------------------
    @app.post("/api/projects/<int:project_id>/nanocarriers")
    def api_create_nanocarrier(project_id: int) -> tuple[Response, int]:
        proj = db.session.get(Project, project_id)
        if not proj:
            return jsonify({"error": "Project not found."}), 404

        # Support either JSON body or multipart form upload
        if request.content_type and "multipart/form-data" in request.content_type:
            form = request.form
            category = (form.get("category") or proj.nanocarrier_category).strip()
            name = (form.get("name") or "").strip()
            seq_text = form.get("sequence", "")
            na_mm = float(form.get("na_mm") or Config.DEFAULT_DNA_NA_MM)
            oligo_um = float(form.get("oligo_um") or Config.DEFAULT_DNA_OLIGO_UM)
            double_stranded = form.get("double_stranded", "true").lower() != "false"
            generate_3d = form.get("generate_3d", "true").lower() != "false"

            if "fasta_file" in request.files and request.files["fasta_file"].filename:
                fasta_file = request.files["fasta_file"]
                ext = Path(fasta_file.filename).suffix.lower()
                if ext not in Config.ALLOWED_SEQUENCE_EXTENSIONS:
                    return jsonify({"error": f"Invalid FASTA extension '{ext}'."}), 400
                seq_text = fasta_file.read().decode("utf-8", errors="replace")

            uploaded_struct_path = None
            uploaded_struct_fmt = None
            if "structure_file" in request.files and request.files["structure_file"].filename:
                sfile = request.files["structure_file"]
                ext = Path(sfile.filename).suffix.lower()
                if ext not in {".pdb", ".cif", ".mmcif"}:
                    return jsonify({"error": "Nanocarrier structure upload supports .pdb, .cif, or .mmcif."}), 400
                Config.ensure_directories()
                pdir = Config.UPLOAD_FOLDER / f"project_{project_id}"
                pdir.mkdir(parents=True, exist_ok=True)
                dest = pdir / secure_filename(sfile.filename)
                sfile.save(dest)
                uploaded_struct_path = str(dest)
                uploaded_struct_fmt = ext.lstrip(".")
            payload_data = {"lipids_json": form.get("lipids_json")}
        else:
            data = request.get_json(silent=True) or {}
            category = (data.get("category") or proj.nanocarrier_category).strip()
            name = (data.get("name") or "").strip()
            seq_text = data.get("sequence", "")
            na_mm = float(data.get("na_mm", Config.DEFAULT_DNA_NA_MM))
            oligo_um = float(data.get("oligo_um", Config.DEFAULT_DNA_OLIGO_UM))
            double_stranded = bool(data.get("double_stranded", True))
            generate_3d = bool(data.get("generate_3d", True))
            uploaded_struct_path = None
            uploaded_struct_fmt = None
            payload_data = data

        try:
            if category == "dna_nanostructure":
                res = design_dna_nanocarrier(
                    name=name,
                    sequence_or_fasta=seq_text,
                    na_mm=na_mm,
                    oligo_um=oligo_um,
                    double_stranded=double_stranded,
                    generate_3d=generate_3d,
                    uploaded_structure_path=uploaded_struct_path,
                    uploaded_structure_format=uploaded_struct_fmt,
                )
            elif category == "liposome":
                lipids = payload_data.get("lipids")
                if not lipids and payload_data.get("lipids_json"):
                    lipids = json.loads(payload_data["lipids_json"])
                res = design_liposome_nanocarrier(
                    name=name,
                    lipids=lipids or [],
                    target_diameter_nm=float(payload_data.get("target_diameter_nm", 100.0)),
                    buffer_ph=float(payload_data.get("buffer_ph", 7.4)),
                )
            elif category == "polymeric_nanoparticle":
                res = design_polymeric_nanocarrier(
                    name=name,
                    polymer_type=payload_data.get("polymer_type", "PLGA 50:50"),
                    molecular_weight_kda=float(payload_data.get("molecular_weight_kda", 45.0)),
                    drug_polymer_ratio=float(payload_data.get("drug_polymer_ratio", 0.15)),
                    formulation_method=payload_data.get("formulation_method", "Nanoprecipitation"),
                    solvent=payload_data.get("solvent", "Acetone/Water"),
                )
            elif category == "metallic_nanoparticle":
                res = design_metallic_nanocarrier(
                    name=name,
                    core_material=payload_data.get("core_material", "Au"),
                    diameter_nm=float(payload_data.get("diameter_nm", 20.0)),
                    surface_coating=payload_data.get("surface_coating", "Citrate"),
                )
            else:
                return jsonify({"error": f"Unsupported nanocarrier category '{category}'."}), 400
        except (ValueError, json.JSONDecodeError) as exc:
            return jsonify({"error": str(exc)}), 400

        nc = Nanocarrier(
            project_id=project_id,
            name=res["name"],
            category=res["category"],
            design_mode=res["design_mode"],
            sequence_raw=res.get("sequence_raw"),
            fasta_header=res.get("fasta_header"),
            parameters_json=res["parameters"],
            computed_properties_json=res["computed_properties"],
            software_versions_json=res["software_versions"],
            validation_status="valid",
            validation_notes="Validated via NanoWeave carrier design service.",
        )
        db.session.add(nc)
        db.session.flush()

        # Persist generated or uploaded 3D structure record
        if res.get("generated_pdb_text"):
            pdb_path = save_structure_file(project_id, f"dna_{nc.id}_canonical_bdna.pdb", res["generated_pdb_text"])
            db.session.add(
                MolecularStructure(
                    project_id=project_id,
                    entity_type="nanocarrier",
                    entity_id=nc.id,
                    label=f"{nc.name} (Canonical B-DNA PDB)",
                    file_format="pdb",
                    file_path=str(pdb_path),
                    is_prepared=False,
                    preparation_tool="NanoWeave Canonical B-DNA Builder",
                    checksum_sha256=sha256_text(res["generated_pdb_text"]),
                    metadata_json=res.get("structure_meta") or {},
                )
            )
        elif uploaded_struct_path:
            raw_content = Path(uploaded_struct_path).read_text(encoding="utf-8", errors="replace")
            db.session.add(
                MolecularStructure(
                    project_id=project_id,
                    entity_type="nanocarrier",
                    entity_id=nc.id,
                    label=f"{nc.name} (Uploaded {uploaded_struct_fmt.upper()})",
                    file_format=uploaded_struct_fmt,
                    file_path=uploaded_struct_path,
                    is_prepared=False,
                    preparation_tool="User Upload",
                    checksum_sha256=sha256_text(raw_content),
                    metadata_json=res.get("structure_meta") or {},
                )
            )

        db.session.commit()
        refresh_project_evaluations(project_id)
        return jsonify({"nanocarrier": nc.to_dict()}), 201

    @app.delete("/api/nanocarriers/<int:nanocarrier_id>")
    def api_delete_nanocarrier(nanocarrier_id: int) -> tuple[Response, int]:
        nc = db.session.get(Nanocarrier, nanocarrier_id)
        if not nc:
            return jsonify({"error": "Nanocarrier not found."}), 404
        pid = nc.project_id
        db.session.delete(nc)
        db.session.commit()
        refresh_project_evaluations(pid)
        return jsonify({"deleted": nanocarrier_id}), 200

    # ------------------------------------------------------------------
    # Drug Selection & Preparation APIs
    # ------------------------------------------------------------------
    @app.post("/api/projects/<int:project_id>/drugs/pubchem")
    def api_add_drug_pubchem(project_id: int) -> tuple[Response, int]:
        proj = db.session.get(Project, project_id)
        if not proj:
            return jsonify({"error": "Project not found."}), 404
        data = request.get_json(silent=True) or {}
        query = (data.get("query") or "").strip()
        if not query:
            return jsonify({"error": "Drug name or PubChem CID is required."}), 400

        try:
            ddata = fetch_drug_from_pubchem(query)
        except PubChemNotFoundError as exc:
            return jsonify({"error": str(exc)}), 404
        except PubChemError as exc:
            return jsonify({"error": str(exc)}), getattr(exc, "status_code", 502)
        except ValueError as exc:
            return jsonify({"error": str(exc)}), 400

        drug = Drug(
            project_id=project_id,
            name=ddata["name"],
            pubchem_cid=ddata["pubchem_cid"],
            iupac_name=ddata.get("iupac_name"),
            molecular_formula=ddata.get("molecular_formula"),
            smiles=ddata.get("smiles"),
            canonical_smiles=ddata.get("canonical_smiles"),
            inchikey=ddata.get("inchikey"),
            source_type="pubchem",
            properties_json=ddata["properties"],
            preparation_status="pending",
        )
        db.session.add(drug)
        db.session.flush()

        if ddata.get("raw_sdf_text"):
            sdf_path = save_structure_file(project_id, f"drug_{drug.id}_pubchem.sdf", ddata["raw_sdf_text"])
            db.session.add(
                MolecularStructure(
                    project_id=project_id,
                    entity_type="drug",
                    entity_id=drug.id,
                    label=f"{drug.name} (PubChem {ddata.get('sdf_dimension') or 'SDF'})",
                    file_format="sdf",
                    file_path=str(sdf_path),
                    is_prepared=False,
                    preparation_tool="PubChem PUG REST",
                    checksum_sha256=sha256_text(ddata["raw_sdf_text"]),
                )
            )

        db.session.commit()
        return jsonify({"drug": drug.to_dict(), "svg_2d": ddata["svg_2d"]}), 201

    @app.post("/api/projects/<int:project_id>/drugs/upload")
    def api_upload_drug(project_id: int) -> tuple[Response, int]:
        proj = db.session.get(Project, project_id)
        if not proj:
            return jsonify({"error": "Project not found."}), 404

        if request.content_type and "multipart/form-data" in request.content_type:
            name = (request.form.get("name") or "").strip()
            smiles = (request.form.get("smiles") or "").strip() or None
            file_text = None
            file_format = None
            if "drug_file" in request.files and request.files["drug_file"].filename:
                dfile = request.files["drug_file"]
                file_format = Path(dfile.filename).suffix.lower().lstrip(".")
                file_text = dfile.read().decode("utf-8", errors="replace")
                if not name:
                    name = Path(dfile.filename).stem
        else:
            data = request.get_json(silent=True) or {}
            name = (data.get("name") or "").strip()
            smiles = (data.get("smiles") or "").strip() or None
            file_text = data.get("file_text")
            file_format = data.get("file_format")

        try:
            ddata = load_drug_from_structure_or_smiles(
                name=name, smiles=smiles, file_text=file_text, file_format=file_format
            )
        except ValueError as exc:
            return jsonify({"error": str(exc)}), 400

        drug = Drug(
            project_id=project_id,
            name=ddata["name"],
            molecular_formula=ddata.get("molecular_formula"),
            smiles=ddata.get("smiles"),
            canonical_smiles=ddata.get("canonical_smiles"),
            inchikey=ddata.get("inchikey"),
            source_type=ddata["source_type"],
            properties_json=ddata["properties"],
            preparation_status="pending",
        )
        db.session.add(drug)
        db.session.flush()

        if ddata.get("raw_sdf_text"):
            sdf_path = save_structure_file(project_id, f"drug_{drug.id}_uploaded.sdf", ddata["raw_sdf_text"])
            db.session.add(
                MolecularStructure(
                    project_id=project_id,
                    entity_type="drug",
                    entity_id=drug.id,
                    label=f"{drug.name} (Uploaded SDF)",
                    file_format="sdf",
                    file_path=str(sdf_path),
                    is_prepared=False,
                    preparation_tool="User Upload",
                    checksum_sha256=sha256_text(ddata["raw_sdf_text"]),
                )
            )
        db.session.commit()
        return jsonify({"drug": drug.to_dict(), "svg_2d": ddata["svg_2d"]}), 201

    @app.get("/api/drugs/<int:drug_id>/svg")
    def api_drug_svg(drug_id: int) -> Response:
        drug = db.session.get(Drug, drug_id)
        if not drug:
            return Response("Not found", status=404)
        mol = rdkit_adapter.parse_molecule(smiles=drug.canonical_smiles or drug.smiles)
        svg = rdkit_adapter.render_2d_svg(mol)
        return Response(svg, mimetype="image/svg+xml")

    @app.post("/api/drugs/<int:drug_id>/prepare")
    def api_prepare_drug(drug_id: int) -> tuple[Response, int]:
        drug = db.session.get(Drug, drug_id)
        if not drug:
            return jsonify({"error": "Drug not found."}), 404
        data = request.get_json(silent=True) or {}
        ph = float(data.get("ph", Config.DEFAULT_PH))

        raw_sdf_rec = MolecularStructure.query.filter_by(
            project_id=drug.project_id, entity_type="drug", entity_id=drug.id, file_format="sdf", is_prepared=False
        ).first()
        raw_sdf_text = (
            Path(raw_sdf_rec.file_path).read_text(encoding="utf-8")
            if raw_sdf_rec and Path(raw_sdf_rec.file_path).exists()
            else None
        )

        try:
            prep = prepare_drug_structures(
                project_id=drug.project_id,
                drug_id=drug.id,
                drug_name=drug.name,
                smiles=drug.canonical_smiles or drug.smiles,
                raw_sdf_text=raw_sdf_text,
                ph=ph,
            )
        except Exception as exc:
            drug.preparation_status = "failed"
            drug.preparation_notes = str(exc)
            db.session.commit()
            return jsonify({"error": str(exc)}), 400

        # Replace prior prepared records for this drug
        MolecularStructure.query.filter_by(
            project_id=drug.project_id, entity_type="drug", entity_id=drug.id, is_prepared=True
        ).delete()
        created_structs = []
        for f in prep["files"]:
            ms = MolecularStructure(
                project_id=drug.project_id,
                entity_type="drug",
                entity_id=drug.id,
                label=f"{drug.name} (Prepared {f['format'].upper()})",
                file_format=f["format"],
                file_path=f["path"],
                is_prepared=True,
                preparation_tool=f["tool"],
                checksum_sha256=f["checksum"],
            )
            db.session.add(ms)
            created_structs.append(ms)

        props = dict(drug.properties_json or {})
        props["preparation_metadata"] = prep["preparation_metadata"]
        drug.properties_json = props
        drug.preparation_status = "prepared"
        drug.preparation_notes = f"Prepared at pH {ph} via RDKit ETKDGv3, Open Babel, and Meeko."
        db.session.commit()

        return jsonify({
            "drug": drug.to_dict(),
            "structures": [s.to_dict() for s in created_structs],
            "preparation_metadata": prep["preparation_metadata"],
        }), 200

    # ------------------------------------------------------------------
    # Workflow Execution & Job Tracking APIs
    # ------------------------------------------------------------------
    @app.post("/api/projects/<int:project_id>/jobs")
    def api_launch_job(project_id: int) -> tuple[Response, int]:
        data = request.get_json(silent=True) or {}
        nanocarrier_id = data.get("nanocarrier_id")
        drug_id = data.get("drug_id")
        sync = bool(data.get("sync", False))
        params = data.get("parameters") or {}

        if not nanocarrier_id or not drug_id:
            return jsonify({"error": "Both nanocarrier_id and drug_id are required."}), 400

        try:
            job = launch_interaction_workflow(
                project_id=project_id,
                nanocarrier_id=int(nanocarrier_id),
                drug_id=int(drug_id),
                parameters=params,
                sync=sync,
            )
        except ValueError as exc:
            return jsonify({"error": str(exc)}), 400

        return jsonify({"job": job.to_dict()}), 202

    @app.get("/api/jobs/<int:job_id>")
    def api_get_job(job_id: int) -> tuple[Response, int]:
        job = db.session.get(AnalysisJob, job_id)
        if not job:
            return jsonify({"error": "Job not found."}), 404
        results = [r.to_dict() for r in AnalysisResult.query.filter_by(job_id=job_id).all()]
        return jsonify({"job": job.to_dict(), "results": results}), 200

    @app.delete("/api/jobs/<int:job_id>")
    def api_delete_job(job_id: int) -> tuple[Response, int]:
        job = db.session.get(AnalysisJob, job_id)
        if not job:
            return jsonify({"error": "Job not found."}), 404
        pid = job.project_id
        db.session.delete(job)
        db.session.commit()
        proj = db.session.get(Project, pid)
        if proj:
            remaining_done = AnalysisJob.query.filter_by(project_id=pid, status="Completed").count()
            proj.status = "Analyzed" if remaining_done > 0 else "Active"
            db.session.commit()
            refresh_project_evaluations(pid)
        return jsonify({"deleted": job_id}), 200

    @app.post("/api/projects/<int:project_id>/evaluate")
    def api_evaluate_project(project_id: int) -> tuple[Response, int]:
        proj = db.session.get(Project, project_id)
        if not proj:
            return jsonify({"error": "Project not found."}), 404
        evals = refresh_project_evaluations(project_id)
        return jsonify({"evaluations": [e.to_dict() for e in evals]}), 200

    # ------------------------------------------------------------------
    # Visualisation & 3D Structure Content APIs
    # ------------------------------------------------------------------
    @app.get("/api/projects/<int:project_id>/visualisation")
    def api_project_visualisation(project_id: int) -> tuple[Response, int]:
        proj = db.session.get(Project, project_id)
        if not proj:
            return jsonify({"error": "Project not found."}), 404
        ncs = Nanocarrier.query.filter_by(project_id=project_id).order_by(Nanocarrier.id).all()
        drugs = Drug.query.filter_by(project_id=project_id).order_by(Drug.id).all()
        evals = EvaluationResult.query.filter_by(project_id=project_id).all()
        structures = MolecularStructure.query.filter_by(project_id=project_id).filter(
            MolecularStructure.file_format.in_(["pdb", "sdf", "cif", "mmcif"])
        ).all()

        dna_charts = [c for c in (build_dna_profile_chart(nc) for nc in ncs) if c is not None]
        drug_charts = [c for c in (build_drug_descriptor_chart(d) for d in drugs) if c is not None]
        comparison_chart = build_candidate_comparison_chart(evals, ncs)

        return jsonify({
            "dna_charts": dna_charts,
            "drug_charts": drug_charts,
            "comparison_chart": comparison_chart,
            "structures": [s.to_dict() for s in structures],
        }), 200

    @app.get("/api/structures/<int:structure_id>/content")
    def api_structure_content(structure_id: int) -> tuple[Response, int]:
        ms = db.session.get(MolecularStructure, structure_id)
        if not ms:
            return jsonify({"error": "Structure record not found."}), 404
        p = Path(ms.file_path)
        if not p.exists():
            return jsonify({"error": "Structure file missing on disk."}), 404
        return jsonify({
            "id": ms.id,
            "label": ms.label,
            "file_format": ms.file_format,
            "content": p.read_text(encoding="utf-8", errors="replace"),
        }), 200

    # ------------------------------------------------------------------
    # Reporting APIs
    # ------------------------------------------------------------------
    @app.post("/api/projects/<int:project_id>/reports/<string:report_type>")
    def api_generate_report(project_id: int, report_type: str) -> tuple[Response, int]:
        proj = db.session.get(Project, project_id)
        if not proj:
            return jsonify({"error": "Project not found."}), 404

        rtype = report_type.lower()
        if rtype not in {"pdf", "csv"}:
            return jsonify({"error": "Supported report formats are 'pdf' and 'csv'."}), 400

        ncs = Nanocarrier.query.filter_by(project_id=project_id).order_by(Nanocarrier.id).all()
        drugs = Drug.query.filter_by(project_id=project_id).order_by(Drug.id).all()
        jobs = AnalysisJob.query.filter_by(project_id=project_id).order_by(AnalysisJob.id).all()
        results = AnalysisResult.query.filter_by(project_id=project_id).order_by(AnalysisResult.id).all()
        evals = refresh_project_evaluations(project_id)

        if rtype == "pdf":
            out_path = generate_pdf_report(proj, ncs, drugs, jobs, results, evals)
            title = f"PDF Research Report — {proj.name}"
        else:
            out_path = generate_csv_report(proj, ncs, drugs, results)
            title = f"CSV Data Export — {proj.name}"

        rec = GeneratedReport(
            project_id=project_id,
            report_type=rtype,
            title=title,
            file_path=str(out_path),
            summary_json={"nanocarriers": len(ncs), "drugs": len(drugs), "results": len(results)},
        )
        db.session.add(rec)
        db.session.commit()
        return jsonify({"report": rec.to_dict()}), 201

    @app.get("/api/reports/<int:report_id>/download")
    def api_download_report(report_id: int) -> Any:
        rec = db.session.get(GeneratedReport, report_id)
        if not rec or not Path(rec.file_path).exists():
            return jsonify({"error": "Report file not found."}), 404
        return send_file(rec.file_path, as_attachment=True)

    # ------------------------------------------------------------------
    # Settings / Profile API
    # ------------------------------------------------------------------
    @app.route("/api/settings/profile", methods=["GET", "POST"])
    def api_profile() -> tuple[Response, int]:
        user = ensure_default_user()
        if request.method == "POST":
            data = request.get_json(silent=True) or {}
            user.full_name = (data.get("full_name") or user.full_name).strip()
            user.email = (data.get("email") or user.email).strip()
            user.institution = (data.get("institution") or user.institution).strip()
            user.role = (data.get("role") or user.role).strip()
            db.session.commit()
        return jsonify({"user": user.to_dict()}), 200

    return app


if __name__ == "__main__":
    application = create_app()
    application.run(host="127.0.0.1", port=5000, debug=False)
