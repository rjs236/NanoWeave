"""SQLAlchemy ORM models for NanoWeave."""

from __future__ import annotations

from datetime import datetime, timezone
from typing import Any

from sqlalchemy import JSON, DateTime, ForeignKey, Integer, String, Text
from sqlalchemy.orm import Mapped, mapped_column, relationship

from database.db import db


def utcnow() -> datetime:
    """Return timezone-aware UTC timestamp."""
    return datetime.now(timezone.utc)


class User(db.Model):
    """Researcher profile."""

    __tablename__ = "users"

    id: Mapped[int] = mapped_column(Integer, primary_key=True)
    username: Mapped[str] = mapped_column(String(80), unique=True, nullable=False)
    full_name: Mapped[str] = mapped_column(String(120), nullable=False, default="Lead Researcher")
    email: Mapped[str] = mapped_column(String(160), nullable=False, default="researcher@nanoweave.local")
    institution: Mapped[str] = mapped_column(String(160), nullable=False, default="Computational Nanomedicine Lab")
    role: Mapped[str] = mapped_column(String(60), nullable=False, default="Researcher")
    created_at: Mapped[datetime] = mapped_column(DateTime(timezone=True), default=utcnow)

    projects: Mapped[list["Project"]] = relationship("Project", back_populates="user", cascade="all, delete-orphan")

    def to_dict(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "username": self.username,
            "full_name": self.full_name,
            "email": self.email,
            "institution": self.institution,
            "role": self.role,
            "created_at": self.created_at.isoformat() if self.created_at else None,
        }


class Project(db.Model):
    """Top-level research project."""

    __tablename__ = "projects"

    id: Mapped[int] = mapped_column(Integer, primary_key=True)
    user_id: Mapped[int] = mapped_column(ForeignKey("users.id"), nullable=False)
    name: Mapped[str] = mapped_column(String(180), nullable=False)
    description: Mapped[str] = mapped_column(Text, default="")
    nanocarrier_category: Mapped[str] = mapped_column(String(64), nullable=False)
    objective: Mapped[str] = mapped_column(Text, default="")
    status: Mapped[str] = mapped_column(String(32), default="Draft")
    created_at: Mapped[datetime] = mapped_column(DateTime(timezone=True), default=utcnow)
    updated_at: Mapped[datetime] = mapped_column(DateTime(timezone=True), default=utcnow, onupdate=utcnow)

    user: Mapped["User"] = relationship("User", back_populates="projects")
    nanocarriers: Mapped[list["Nanocarrier"]] = relationship(
        "Nanocarrier", back_populates="project", cascade="all, delete-orphan"
    )
    drugs: Mapped[list["Drug"]] = relationship("Drug", back_populates="project", cascade="all, delete-orphan")
    structures: Mapped[list["MolecularStructure"]] = relationship(
        "MolecularStructure", back_populates="project", cascade="all, delete-orphan"
    )
    jobs: Mapped[list["AnalysisJob"]] = relationship(
        "AnalysisJob", back_populates="project", cascade="all, delete-orphan"
    )
    results: Mapped[list["AnalysisResult"]] = relationship(
        "AnalysisResult", back_populates="project", cascade="all, delete-orphan"
    )
    evaluations: Mapped[list["EvaluationResult"]] = relationship(
        "EvaluationResult", back_populates="project", cascade="all, delete-orphan"
    )
    reports: Mapped[list["GeneratedReport"]] = relationship(
        "GeneratedReport", back_populates="project", cascade="all, delete-orphan"
    )

    def to_dict(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "user_id": self.user_id,
            "name": self.name,
            "description": self.description,
            "nanocarrier_category": self.nanocarrier_category,
            "objective": self.objective,
            "status": self.status,
            "created_at": self.created_at.isoformat() if self.created_at else None,
            "updated_at": self.updated_at.isoformat() if self.updated_at else None,
            "nanocarrier_count": len(self.nanocarriers),
            "drug_count": len(self.drugs),
            "job_count": len(self.jobs),
        }


class Nanocarrier(db.Model):
    """Designed or uploaded nanocarrier candidate."""

    __tablename__ = "nanocarriers"

    id: Mapped[int] = mapped_column(Integer, primary_key=True)
    project_id: Mapped[int] = mapped_column(ForeignKey("projects.id"), nullable=False)
    name: Mapped[str] = mapped_column(String(180), nullable=False)
    category: Mapped[str] = mapped_column(String(64), nullable=False)
    design_mode: Mapped[str] = mapped_column(String(48), nullable=False, default="sequence")
    sequence_raw: Mapped[str | None] = mapped_column(Text, nullable=True)
    fasta_header: Mapped[str | None] = mapped_column(String(255), nullable=True)
    parameters_json: Mapped[dict[str, Any]] = mapped_column(JSON, default=dict)
    computed_properties_json: Mapped[dict[str, Any]] = mapped_column(JSON, default=dict)
    software_versions_json: Mapped[dict[str, Any]] = mapped_column(JSON, default=dict)
    validation_status: Mapped[str] = mapped_column(String(32), default="valid")
    validation_notes: Mapped[str] = mapped_column(Text, default="")
    created_at: Mapped[datetime] = mapped_column(DateTime(timezone=True), default=utcnow)

    project: Mapped["Project"] = relationship("Project", back_populates="nanocarriers")

    def to_dict(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "project_id": self.project_id,
            "name": self.name,
            "category": self.category,
            "design_mode": self.design_mode,
            "sequence_raw": self.sequence_raw,
            "fasta_header": self.fasta_header,
            "parameters": self.parameters_json or {},
            "computed_properties": self.computed_properties_json or {},
            "software_versions": self.software_versions_json or {},
            "validation_status": self.validation_status,
            "validation_notes": self.validation_notes,
            "created_at": self.created_at.isoformat() if self.created_at else None,
        }


class Drug(db.Model):
    """Selected or uploaded drug candidate."""

    __tablename__ = "drugs"

    id: Mapped[int] = mapped_column(Integer, primary_key=True)
    project_id: Mapped[int] = mapped_column(ForeignKey("projects.id"), nullable=False)
    name: Mapped[str] = mapped_column(String(180), nullable=False)
    pubchem_cid: Mapped[int | None] = mapped_column(Integer, nullable=True)
    iupac_name: Mapped[str | None] = mapped_column(Text, nullable=True)
    molecular_formula: Mapped[str | None] = mapped_column(String(120), nullable=True)
    smiles: Mapped[str | None] = mapped_column(Text, nullable=True)
    canonical_smiles: Mapped[str | None] = mapped_column(Text, nullable=True)
    inchikey: Mapped[str | None] = mapped_column(String(64), nullable=True)
    source_type: Mapped[str] = mapped_column(String(48), default="pubchem")
    properties_json: Mapped[dict[str, Any]] = mapped_column(JSON, default=dict)
    preparation_status: Mapped[str] = mapped_column(String(32), default="pending")
    preparation_notes: Mapped[str] = mapped_column(Text, default="")
    created_at: Mapped[datetime] = mapped_column(DateTime(timezone=True), default=utcnow)

    project: Mapped["Project"] = relationship("Project", back_populates="drugs")

    def to_dict(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "project_id": self.project_id,
            "name": self.name,
            "pubchem_cid": self.pubchem_cid,
            "iupac_name": self.iupac_name,
            "molecular_formula": self.molecular_formula,
            "smiles": self.smiles,
            "canonical_smiles": self.canonical_smiles,
            "inchikey": self.inchikey,
            "source_type": self.source_type,
            "properties": self.properties_json or {},
            "preparation_status": self.preparation_status,
            "preparation_notes": self.preparation_notes,
            "created_at": self.created_at.isoformat() if self.created_at else None,
        }


class MolecularStructure(db.Model):
    """Persisted molecular structure files (PDB, SDF, PDBQT, FASTA, etc.)."""

    __tablename__ = "molecular_structures"

    id: Mapped[int] = mapped_column(Integer, primary_key=True)
    project_id: Mapped[int] = mapped_column(ForeignKey("projects.id"), nullable=False)
    entity_type: Mapped[str] = mapped_column(String(32), nullable=False)  # nanocarrier, drug, complex, docked_pose
    entity_id: Mapped[int | None] = mapped_column(Integer, nullable=True)
    label: Mapped[str] = mapped_column(String(180), nullable=False, default="Structure")
    file_format: Mapped[str] = mapped_column(String(16), nullable=False)
    file_path: Mapped[str] = mapped_column(String(512), nullable=False)
    is_prepared: Mapped[bool] = mapped_column(default=False)
    preparation_tool: Mapped[str | None] = mapped_column(String(120), nullable=True)
    checksum_sha256: Mapped[str | None] = mapped_column(String(64), nullable=True)
    metadata_json: Mapped[dict[str, Any]] = mapped_column(JSON, default=dict)
    created_at: Mapped[datetime] = mapped_column(DateTime(timezone=True), default=utcnow)

    project: Mapped["Project"] = relationship("Project", back_populates="structures")

    def to_dict(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "project_id": self.project_id,
            "entity_type": self.entity_type,
            "entity_id": self.entity_id,
            "label": self.label,
            "file_format": self.file_format,
            "file_path": self.file_path,
            "is_prepared": self.is_prepared,
            "preparation_tool": self.preparation_tool,
            "checksum_sha256": self.checksum_sha256,
            "metadata": self.metadata_json or {},
            "created_at": self.created_at.isoformat() if self.created_at else None,
        }


class AnalysisJob(db.Model):
    """Asynchronous computational workflow job."""

    __tablename__ = "analysis_jobs"

    id: Mapped[int] = mapped_column(Integer, primary_key=True)
    project_id: Mapped[int] = mapped_column(ForeignKey("projects.id"), nullable=False)
    nanocarrier_id: Mapped[int | None] = mapped_column(ForeignKey("nanocarriers.id"), nullable=True)
    drug_id: Mapped[int | None] = mapped_column(ForeignKey("drugs.id"), nullable=True)
    workflow_type: Mapped[str] = mapped_column(String(80), nullable=False)
    status: Mapped[str] = mapped_column(String(32), default="Pending")  # Pending, Running, Completed, Failed
    progress_pct: Mapped[int] = mapped_column(Integer, default=0)
    current_step: Mapped[str] = mapped_column(String(180), default="Queued")
    parameters_json: Mapped[dict[str, Any]] = mapped_column(JSON, default=dict)
    software_versions_json: Mapped[dict[str, Any]] = mapped_column(JSON, default=dict)
    execution_log: Mapped[str] = mapped_column(Text, default="")
    error_message: Mapped[str | None] = mapped_column(Text, nullable=True)
    started_at: Mapped[datetime | None] = mapped_column(DateTime(timezone=True), nullable=True)
    completed_at: Mapped[datetime | None] = mapped_column(DateTime(timezone=True), nullable=True)
    created_at: Mapped[datetime] = mapped_column(DateTime(timezone=True), default=utcnow)

    project: Mapped["Project"] = relationship("Project", back_populates="jobs")
    results: Mapped[list["AnalysisResult"]] = relationship(
        "AnalysisResult", back_populates="job", cascade="all, delete-orphan"
    )

    def to_dict(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "project_id": self.project_id,
            "nanocarrier_id": self.nanocarrier_id,
            "drug_id": self.drug_id,
            "workflow_type": self.workflow_type,
            "status": self.status,
            "progress_pct": self.progress_pct,
            "current_step": self.current_step,
            "parameters": self.parameters_json or {},
            "software_versions": self.software_versions_json or {},
            "execution_log": self.execution_log,
            "error_message": self.error_message,
            "started_at": self.started_at.isoformat() if self.started_at else None,
            "completed_at": self.completed_at.isoformat() if self.completed_at else None,
            "created_at": self.created_at.isoformat() if self.created_at else None,
        }


class AnalysisResult(db.Model):
    """Standardised scientific output from an analysis step or tool."""

    __tablename__ = "analysis_results"

    id: Mapped[int] = mapped_column(Integer, primary_key=True)
    job_id: Mapped[int] = mapped_column(ForeignKey("analysis_jobs.id"), nullable=False)
    project_id: Mapped[int] = mapped_column(ForeignKey("projects.id"), nullable=False)
    nanocarrier_id: Mapped[int | None] = mapped_column(ForeignKey("nanocarriers.id"), nullable=True)
    drug_id: Mapped[int | None] = mapped_column(ForeignKey("drugs.id"), nullable=True)
    method_name: Mapped[str] = mapped_column(String(160), nullable=False)
    tool_name: Mapped[str] = mapped_column(String(120), nullable=False)
    tool_version: Mapped[str] = mapped_column(String(64), default="unknown")
    compatibility_status: Mapped[str] = mapped_column(
        String(48), nullable=False, default="supported"
    )  # supported, partial, unsupported, external_tool_missing
    value_type: Mapped[str] = mapped_column(
        String(32), nullable=False, default="calculated"
    )  # calculated, predicted, experimental, reference, unavailable
    metrics_json: Mapped[dict[str, Any]] = mapped_column(JSON, default=dict)
    output_files_json: Mapped[dict[str, Any]] = mapped_column(JSON, default=dict)
    limitations_text: Mapped[str] = mapped_column(Text, default="")
    created_at: Mapped[datetime] = mapped_column(DateTime(timezone=True), default=utcnow)

    job: Mapped["AnalysisJob"] = relationship("AnalysisJob", back_populates="results")
    project: Mapped["Project"] = relationship("Project", back_populates="results")

    def to_dict(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "job_id": self.job_id,
            "project_id": self.project_id,
            "nanocarrier_id": self.nanocarrier_id,
            "drug_id": self.drug_id,
            "method_name": self.method_name,
            "tool_name": self.tool_name,
            "tool_version": self.tool_version,
            "compatibility_status": self.compatibility_status,
            "value_type": self.value_type,
            "metrics": self.metrics_json or {},
            "output_files": self.output_files_json or {},
            "limitations": self.limitations_text,
            "created_at": self.created_at.isoformat() if self.created_at else None,
        }


class EvaluationResult(db.Model):
    """Transparent nanocarrier-drug evaluation and comparative summary."""

    __tablename__ = "evaluation_results"

    id: Mapped[int] = mapped_column(Integer, primary_key=True)
    project_id: Mapped[int] = mapped_column(ForeignKey("projects.id"), nullable=False)
    nanocarrier_id: Mapped[int] = mapped_column(ForeignKey("nanocarriers.id"), nullable=False)
    drug_id: Mapped[int | None] = mapped_column(ForeignKey("drugs.id"), nullable=True)
    criteria_json: Mapped[dict[str, Any]] = mapped_column(JSON, default=dict)
    strengths_json: Mapped[list[str]] = mapped_column(JSON, default=list)
    limitations_json: Mapped[list[str]] = mapped_column(JSON, default=list)
    missing_analyses_json: Mapped[list[str]] = mapped_column(JSON, default=list)
    comparative_rank: Mapped[int | None] = mapped_column(Integer, nullable=True)
    ranking_justification: Mapped[str] = mapped_column(Text, default="")
    created_at: Mapped[datetime] = mapped_column(DateTime(timezone=True), default=utcnow)

    project: Mapped["Project"] = relationship("Project", back_populates="evaluations")

    def to_dict(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "project_id": self.project_id,
            "nanocarrier_id": self.nanocarrier_id,
            "drug_id": self.drug_id,
            "criteria": self.criteria_json or {},
            "strengths": self.strengths_json or [],
            "limitations": self.limitations_json or [],
            "missing_analyses": self.missing_analyses_json or [],
            "comparative_rank": self.comparative_rank,
            "ranking_justification": self.ranking_justification,
            "created_at": self.created_at.isoformat() if self.created_at else None,
        }


class GeneratedReport(db.Model):
    """Metadata for generated PDF and CSV research reports."""

    __tablename__ = "generated_reports"

    id: Mapped[int] = mapped_column(Integer, primary_key=True)
    project_id: Mapped[int] = mapped_column(ForeignKey("projects.id"), nullable=False)
    report_type: Mapped[str] = mapped_column(String(16), nullable=False)  # pdf, csv
    title: Mapped[str] = mapped_column(String(240), nullable=False)
    file_path: Mapped[str] = mapped_column(String(512), nullable=False)
    summary_json: Mapped[dict[str, Any]] = mapped_column(JSON, default=dict)
    created_at: Mapped[datetime] = mapped_column(DateTime(timezone=True), default=utcnow)

    project: Mapped["Project"] = relationship("Project", back_populates="reports")

    def to_dict(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "project_id": self.project_id,
            "report_type": self.report_type,
            "title": self.title,
            "file_path": self.file_path,
            "summary": self.summary_json or {},
            "created_at": self.created_at.isoformat() if self.created_at else None,
        }


def ensure_default_user() -> User:
    """Create the default researcher record if none exists."""
    user = User.query.filter_by(username="researcher").first()
    if not user:
        user = User(
            username="researcher",
            full_name="Dr. Aria Patel",
            email="aria.patel@nanoweave.org",
            institution="NanoWeave Computational Lab",
            role="Principal Investigator",
        )
        db.session.add(user)
        db.session.commit()
    return user
