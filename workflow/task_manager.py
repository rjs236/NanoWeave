"""Asynchronous background job runner backed by ThreadPoolExecutor (or optional Celery)."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from typing import Any, Callable

from flask import Flask

from config import Config
from database.db import db
from database.models import AnalysisJob


class TaskManager:
    """Manages asynchronous execution and persistent status tracking of AnalysisJob records."""

    def __init__(self, max_workers: int = 2) -> None:
        self._executor = ThreadPoolExecutor(max_workers=max_workers, thread_name_prefix="nanoweave-job")
        self._app: Flask | None = None

    def init_app(self, app: Flask) -> None:
        self._app = app

    @property
    def backend_mode(self) -> str:
        if Config.CELERY_BROKER_URL:
            return "celery_configured_with_local_fallback"
        return "local_thread_pool"

    def submit_job(self, job_id: int, fn: Callable[[int], Any], sync: bool = False) -> None:
        """Submit an AnalysisJob to run asynchronously (or synchronously in tests)."""
        if sync:
            self._run_in_current_context(job_id, fn)
            return

        if self._app is None:
            raise RuntimeError("TaskManager must be initialized with Flask app before async submission.")
        self._executor.submit(self._run_with_context, job_id, fn)

    def _run_with_context(self, job_id: int, fn: Callable[[int], Any]) -> None:
        if self._app is None:
            self._run_in_current_context(job_id, fn)
            return
        with self._app.app_context():
            self._run_in_current_context(job_id, fn)

    def _run_in_current_context(self, job_id: int, fn: Callable[[int], Any]) -> None:
        try:
            fn(job_id)
        except Exception as exc:
            job = db.session.get(AnalysisJob, job_id)
            if job:
                job.status = "Failed"
                job.current_step = "Failed with exception"
                job.error_message = str(exc)
                job.completed_at = datetime.now(timezone.utc)
                job.execution_log = (job.execution_log or "") + f"\n[ERROR] {exc}"
                db.session.commit()


task_manager = TaskManager(max_workers=Config.MAX_WORKERS)
