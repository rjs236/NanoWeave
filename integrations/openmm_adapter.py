"""OpenMM adapter for Amber14 DNA structural energy evaluation and minimization.

Supports both direct Python invocation and memory-isolated subprocess execution
so Gunicorn web workers on 512 MB containers do not retain OpenMM C++ allocations.
"""

from __future__ import annotations

import importlib.metadata
import io
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any


def get_version() -> str:
    """Return installed OpenMM version without importing heavy C++ extensions."""
    try:
        return importlib.metadata.version("openmm")
    except importlib.metadata.PackageNotFoundError:
        return "unknown"


def minimize_dna_pdb(pdb_text: str, max_iterations: int = 25) -> dict[str, Any]:
    """Add missing hydrogens and run Amber14 DNA.OL15 energy minimization on a DNA PDB."""
    os.environ.setdefault("OPENMM_DEFAULT_PLATFORM", "CPU")
    import openmm
    import openmm.app as app
    import openmm.unit as unit

    pdb = app.PDBFile(io.StringIO(pdb_text))
    platform_names = [openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())]
    platform_name = "CPU" if "CPU" in platform_names else "Reference"
    platform = openmm.Platform.getPlatformByName(platform_name)

    try:
        forcefield = app.ForceField("amber14/DNA.OL15.xml")
        modeller = app.Modeller(pdb.topology, pdb.positions)
        modeller.addHydrogens(forcefield, platform=platform)
        ff_label = "Amber14 DNA.OL15 (1.0 nm cutoff)"
    except Exception:
        forcefield = app.ForceField("amber14-all.xml")
        modeller = app.Modeller(pdb.topology, pdb.positions)
        modeller.addHydrogens(forcefield, platform=platform)
        ff_label = "Amber14 (amber14-all.xml, 1.0 nm cutoff)"

    system = forcefield.createSystem(
        modeller.topology,
        nonbondedMethod=app.CutoffNonPeriodic,
        nonbondedCutoff=1.0 * unit.nanometer,
        constraints=app.HBonds,
    )
    integrator = openmm.LangevinMiddleIntegrator(
        300.0 * unit.kelvin,
        1.0 / unit.picosecond,
        0.002 * unit.picoseconds,
    )

    simulation = app.Simulation(modeller.topology, system, integrator, platform)
    simulation.context.setPositions(modeller.positions)

    initial_state = simulation.context.getState(getEnergy=True)
    initial_energy_kj = float(initial_state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))

    simulation.minimizeEnergy(maxIterations=max_iterations)

    final_state = simulation.context.getState(getEnergy=True, getPositions=True)
    final_energy_kj = float(final_state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))

    out_buf = io.StringIO()
    app.PDBFile.writeFile(modeller.topology, final_state.getPositions(), out_buf, keepIds=True)

    return {
        "minimized_pdb_text": out_buf.getvalue(),
        "initial_potential_energy_kj_mol": round(initial_energy_kj, 2),
        "final_potential_energy_kj_mol": round(final_energy_kj, 2),
        "energy_delta_kj_mol": round(final_energy_kj - initial_energy_kj, 2),
        "atom_count_with_hydrogens": modeller.topology.getNumAtoms(),
        "residue_count": modeller.topology.getNumResidues(),
        "force_field": ff_label,
        "platform": platform_name,
        "max_iterations": max_iterations,
        "value_type": "calculated",
        "tool": "OpenMM",
        "tool_version": get_version(),
    }


def minimize_dna_pdb_subprocess(pdb_text: str, max_iterations: int = 25, timeout_sec: int = 120) -> dict[str, Any]:
    """Run OpenMM minimization in an isolated subprocess so all C++ memory is freed on exit."""
    with tempfile.TemporaryDirectory() as tmpdir:
        in_pdb = Path(tmpdir) / "input.pdb"
        out_json = Path(tmpdir) / "result.json"
        in_pdb.write_text(pdb_text, encoding="utf-8")

        proc = subprocess.run(
            [sys.executable, "-m", "integrations.openmm_adapter", str(in_pdb), str(out_json), str(max_iterations)],
            capture_output=True,
            text=True,
            timeout=timeout_sec,
            check=False,
        )
        if proc.returncode != 0 or not out_json.exists():
            raise RuntimeError(f"OpenMM subprocess failed (exit {proc.returncode}): {proc.stderr or proc.stdout}")
        return json.loads(out_json.read_text(encoding="utf-8"))


if __name__ == "__main__":
    in_path = Path(sys.argv[1])
    out_path = Path(sys.argv[2])
    iters = int(sys.argv[3]) if len(sys.argv) > 3 else 25
    res = minimize_dna_pdb(in_path.read_text(encoding="utf-8"), max_iterations=iters)
    out_path.write_text(json.dumps(res), encoding="utf-8")
