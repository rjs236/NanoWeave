"""External docking and molecular dynamics adapters (AutoDock Vina / smina / SCFBio / GROMACS)."""

from __future__ import annotations

import os
import re
import subprocess
from pathlib import Path
from typing import Any

from config import Config


def get_container_memory_limit_mb() -> int | None:
    """Return Linux cgroup RAM limit in MB when running inside a memory-capped container."""
    for cgroup_path in (
        "/sys/fs/cgroup/memory.max",
        "/sys/fs/cgroup/memory/memory.limit_in_bytes",
    ):
        p = Path(cgroup_path)
        if p.exists():
            try:
                raw = p.read_text(encoding="utf-8").strip()
                if raw == "max":
                    continue
                val = int(raw)
                # Ignore "unlimited" sentinel values (> 1 TB)
                if 0 < val < 1024**4:
                    return int(val / (1024 * 1024))
            except (OSError, ValueError):
                continue
    return None


def is_vina_low_memory_restricted() -> bool:
    """True when running inside a <= 700 MB container unless overridden by env var."""
    if os.environ.get("NANOWEAVE_ALLOW_LOW_MEM_VINA") == "1":
        return False
    mem_mb = get_container_memory_limit_mb()
    return mem_mb is not None and mem_mb <= 700


def get_tool_availability() -> dict[str, Any]:
    """Inspect whether external CLI/API docking and MD engines are configured on this machine."""
    vina_path = Config.VINA_EXECUTABLE
    gmx_path = Config.GMX_EXECUTABLE
    scfbio_url = Config.SCFBIO_DNADOCK_URL
    mem_mb = get_container_memory_limit_mb()
    low_mem = is_vina_low_memory_restricted()

    return {
        "autodock_vina": {
            "available": bool(vina_path and Path(vina_path).exists()),
            "executable": vina_path,
            "low_memory_restricted": low_mem,
            "container_ram_mb": mem_mb,
            "setup_hint": (
                "Install AutoDock Vina >= 1.2.x (or smina) and ensure 'vina' is on PATH "
                "or set the NANOWEAVE_VINA_PATH environment variable."
            ),
        },
        "scfbio_dna_dock": {
            "available": bool(scfbio_url),
            "endpoint": scfbio_url or None,
            "setup_hint": (
                "SCFBio DNA Dock is an external web service without an open unauthenticated REST API. "
                "Configure NANOWEAVE_SCFBIO_URL if running an institutional mirror/wrapper."
            ),
        },
        "gromacs": {
            "available": bool(gmx_path and Path(gmx_path).exists()),
            "executable": gmx_path,
            "setup_hint": "Install GROMACS and ensure 'gmx' is on PATH or set NANOWEAVE_GMX_PATH.",
        },
    }


def run_vina_docking(
    receptor_pdbqt_path: Path,
    ligand_pdbqt_path: Path,
    output_pdbqt_path: Path,
    center: tuple[float, float, float],
    box_size: tuple[float, float, float] = (24.0, 24.0, 24.0),
    exhaustiveness: int = 8,
    num_modes: int = 9,
) -> dict[str, Any]:
    """Execute AutoDock Vina or smina when installed; otherwise report external_tool_missing cleanly."""
    vina_exec = Config.VINA_EXECUTABLE
    if not vina_exec or not Path(vina_exec).exists():
        return {
            "executed": False,
            "compatibility_status": "external_tool_missing",
            "value_type": "unavailable",
            "tool_name": "AutoDock Vina",
            "tool_version": "not_installed",
            "message": (
                "AutoDock Vina CLI executable was not found on PATH or NANOWEAVE_VINA_PATH. "
                "Ligand and receptor PDBQT files were prepared, but rigid docking could not be executed."
            ),
            "setup_instructions": get_tool_availability()["autodock_vina"]["setup_hint"],
            "metrics": {},
        }

    if is_vina_low_memory_restricted():
        mem_mb = get_container_memory_limit_mb()
        return {
            "executed": False,
            "compatibility_status": "partial",
            "value_type": "unavailable",
            "tool_name": Path(vina_exec).stem,
            "tool_version": _detect_vina_version(vina_exec),
            "message": (
                f"AutoDock Vina execution skipped to prevent an Out-Of-Memory (502) crash on this {mem_mb} MB container. "
                "Receptor and ligand PDBQT files were prepared cleanly; run locally or upgrade container RAM >= 1 GB to execute Vina."
            ),
            "metrics": {"container_ram_mb": mem_mb},
        }

    cmd = [
        str(vina_exec),
        "--receptor",
        str(receptor_pdbqt_path),
        "--ligand",
        str(ligand_pdbqt_path),
        "--center_x",
        f"{center[0]:.3f}",
        "--center_y",
        f"{center[1]:.3f}",
        "--center_z",
        f"{center[2]:.3f}",
        "--size_x",
        f"{box_size[0]:.2f}",
        "--size_y",
        f"{box_size[1]:.2f}",
        "--size_z",
        f"{box_size[2]:.2f}",
        "--exhaustiveness",
        str(exhaustiveness),
        "--num_modes",
        str(num_modes),
        "--cpu",
        str(max(1, Config.VINA_CPU)),
        "--out",
        str(output_pdbqt_path),
    ]

    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=120, check=False)
    except subprocess.TimeoutExpired:
        return {
            "executed": False,
            "compatibility_status": "partial",
            "value_type": "unavailable",
            "tool_name": Path(vina_exec).stem,
            "tool_version": _detect_vina_version(vina_exec),
            "message": (
                "AutoDock Vina exceeded the 120s execution budget on this host. "
                "Lower Vina exhaustiveness (e.g. 2) or run locally on multi-core hardware."
            ),
            "metrics": {"exhaustiveness": exhaustiveness, "timeout_sec": 120},
        }
    if proc.returncode != 0:
        raise RuntimeError(f"AutoDock Vina failed (exit {proc.returncode}): {proc.stderr or proc.stdout}")

    modes = _parse_vina_stdout_modes(proc.stdout)
    best_affinity = modes[0]["affinity_kcal_mol"] if modes else None

    return {
        "executed": True,
        "compatibility_status": "supported",
        "value_type": "predicted",
        "tool_name": Path(vina_exec).stem,
        "tool_version": _detect_vina_version(vina_exec),
        "metrics": {
            "best_affinity_kcal_mol": best_affinity,
            "modes": modes,
            "grid_center": list(center),
            "grid_size_angstrom": list(box_size),
            "exhaustiveness": exhaustiveness,
        },
        "output_pdbqt": str(output_pdbqt_path),
        "raw_stdout": proc.stdout,
    }


def _detect_vina_version(vina_exec: str) -> str:
    try:
        proc = subprocess.run([str(vina_exec), "--version"], capture_output=True, text=True, timeout=10, check=False)
        out = (proc.stdout or proc.stderr or "").strip().splitlines()
        return out[0] if out else "installed"
    except Exception:
        return "installed"


def _parse_vina_stdout_modes(stdout: str) -> list[dict[str, Any]]:
    """Parse AutoDock Vina mode affinity table from stdout."""
    modes: list[dict[str, Any]] = []
    pattern = re.compile(r"^\s*(\d+)\s+(-?\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s*$")
    for line in stdout.splitlines():
        match = pattern.match(line)
        if match:
            modes.append(
                {
                    "mode": int(match.group(1)),
                    "affinity_kcal_mol": float(match.group(2)),
                    "rmsd_lb": float(match.group(3)),
                    "rmsd_ub": float(match.group(4)),
                }
            )
    return modes
