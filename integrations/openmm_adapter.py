"""OpenMM adapter for Amber14 + GBn2 structural energy evaluation and minimization."""

from __future__ import annotations

import io
import os
from typing import Any

os.environ.setdefault("OPENMM_DEFAULT_PLATFORM", "CPU")

import openmm
import openmm.app as app
import openmm.unit as unit


def get_version() -> str:
    """Return installed OpenMM version."""
    return getattr(openmm, "__version__", "unknown")


def minimize_dna_pdb(pdb_text: str, max_iterations: int = 200) -> dict[str, Any]:
    """Add missing hydrogens and run Amber14 + GBn2 implicit-solvent energy minimization on a DNA PDB."""
    pdb = app.PDBFile(io.StringIO(pdb_text))
    forcefield = app.ForceField("amber14-all.xml", "implicit/gbn2.xml")

    modeller = app.Modeller(pdb.topology, pdb.positions)
    modeller.addHydrogens(forcefield)

    system = forcefield.createSystem(
        modeller.topology,
        nonbondedMethod=app.NoCutoff,
        constraints=app.HBonds,
    )
    integrator = openmm.LangevinMiddleIntegrator(
        300.0 * unit.kelvin,
        1.0 / unit.picosecond,
        0.002 * unit.picoseconds,
    )
    # Use CPU platform when available for reliability on Windows
    platform_names = [openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())]
    platform_name = "CPU" if "CPU" in platform_names else "Reference"
    platform = openmm.Platform.getPlatformByName(platform_name)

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
        "force_field": "Amber14 (amber14-all.xml) + GBn2 implicit solvent",
        "platform": platform_name,
        "max_iterations": max_iterations,
        "value_type": "calculated",
        "tool": "OpenMM",
        "tool_version": get_version(),
    }
