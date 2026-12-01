"""Database initialization and session management for NanoWeave."""

from __future__ import annotations

from flask import Flask
from flask_sqlalchemy import SQLAlchemy
from sqlalchemy.orm import DeclarativeBase


class Base(DeclarativeBase):
    """Base declarative class for SQLAlchemy models."""


db = SQLAlchemy(model_class=Base)


def init_db(app: Flask) -> None:
    """Bind SQLAlchemy to the Flask app, create tables, and recover orphaned jobs."""
    db.init_app(app)
    with app.app_context():
        # Import models so metadata is fully populated before create_all()
        from database import models  # noqa: F401

        db.create_all()
        models.ensure_default_user()
        stale_jobs = models.AnalysisJob.query.filter(
            models.AnalysisJob.status.in_(["Pending", "Running"])
        ).all()
        for job in stale_jobs:
            job.status = "Failed"
            job.current_step = "Interrupted by server restart"
            job.error_message = (
                "Background worker process restarted before this job completed. "
                "Please delete and re-run this job."
            )
            job.completed_at = models.utcnow()
        if stale_jobs:
            db.session.commit()
