"""Central configuration for the NanoWeave platform."""

from __future__ import annotations

import os
import shutil
from pathlib import Path


BASE_DIR = Path(__file__).resolve().parent


class Config:
    """Base application configuration."""

    APP_NAME = "NanoWeave"
    APP_VERSION = "1.0.0"
    BASE_DIR = BASE_DIR
    SECRET_KEY = os.environ.get("NANOWEAVE_SECRET_KEY", "nanoweave-local-research-key")

    # Storage paths
    DATA_DIR = BASE_DIR
    UPLOAD_FOLDER = Path(os.environ.get("NANOWEAVE_UPLOAD_DIR", BASE_DIR / "uploads"))
    RESULTS_FOLDER = Path(os.environ.get("NANOWEAVE_RESULTS_DIR", BASE_DIR / "results"))
    REPORTS_FOLDER = Path(os.environ.get("NANOWEAVE_REPORTS_DIR", BASE_DIR / "reports"))
    SAMPLE_DATA_FOLDER = BASE_DIR / "sample_data"
    INSTANCE_FOLDER = BASE_DIR / "instance"

    # Database
    SQLALCHEMY_DATABASE_URI = os.environ.get(
        "NANOWEAVE_DATABASE_URI",
        f"sqlite:///{(BASE_DIR / 'instance' / 'nanoweave.db').as_posix()}",
    )
    SQLALCHEMY_TRACK_MODIFICATIONS = False

    # Upload limits & allowed extensions
    MAX_CONTENT_LENGTH = 25 * 1024 * 1024  # 25 MB
    ALLOWED_SEQUENCE_EXTENSIONS = {".fasta", ".fa", ".fna", ".txt"}
    ALLOWED_STRUCTURE_EXTENSIONS = {".pdb", ".cif", ".mmcif", ".sdf", ".mol", ".mol2", ".xyz", ".pdbqt"}

    # External APIs & CLI tools
    PUBCHEM_BASE_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
    PUBCHEM_TIMEOUT_SEC = int(os.environ.get("NANOWEAVE_PUBCHEM_TIMEOUT", "20"))
    VINA_EXECUTABLE = os.environ.get("NANOWEAVE_VINA_PATH") or shutil.which("vina") or shutil.which("smina")
    GMX_EXECUTABLE = os.environ.get("NANOWEAVE_GMX_PATH") or shutil.which("gmx")
    SCFBIO_DNADOCK_URL = os.environ.get("NANOWEAVE_SCFBIO_URL", "")

    # Background task execution
    CELERY_BROKER_URL = os.environ.get("CELERY_BROKER_URL", "")
    CELERY_RESULT_BACKEND = os.environ.get("CELERY_RESULT_BACKEND", "")
    MAX_WORKERS = int(os.environ.get("NANOWEAVE_MAX_WORKERS", "1"))
    VINA_CPU = int(os.environ.get("NANOWEAVE_VINA_CPU", "1"))

    # Scientific defaults
    DEFAULT_DNA_NA_MM = 50.0
    DEFAULT_DNA_OLIGO_UM = 0.25
    DEFAULT_PH = 7.4

    @classmethod
    def ensure_directories(cls) -> None:
        """Create required runtime directories if they do not exist."""
        for folder in (
            cls.UPLOAD_FOLDER,
            cls.RESULTS_FOLDER,
            cls.REPORTS_FOLDER,
            cls.INSTANCE_FOLDER,
        ):
            folder.mkdir(parents=True, exist_ok=True)
        if cls.SQLALCHEMY_DATABASE_URI.startswith("sqlite:///"):
            db_path = Path(cls.SQLALCHEMY_DATABASE_URI.replace("sqlite:///", "", 1))
            if db_path.parent:
                db_path.parent.mkdir(parents=True, exist_ok=True)
