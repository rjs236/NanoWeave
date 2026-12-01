"""OpenMM adapter for Amber14 + OBC1 implicit-solvent structural energy evaluation and minimization."""

from __future__ import annotations

import io
import os
from functools import lru_cache
from typing import Any

os.environ.setdefault("OPENMM_DEFAULT_PLATFORM", "CPU")

import openmm
import openmm.app as app
import openmm.unit as unit


def get_version() -> str:
    """Return installed OpenMM version."""
    return getattr(openmm, "__version__", "unknown")


@lru_cache(maxsize=4)
def _get_forcefield(dna_only: bool = True, implicit_solvent: bool = True) -> app.ForceField:
    """Cache ForceField XML parsing across calls to avoid repeated disk/XML overhead."""
    base = "amber14/DNA.OL15.xml" if dna_only else "amber14-all.xml"
    if implicit_solvent:
        return app.ForceField(base, "implicit/obc1.xml")
    return app.ForceField(base)


def _select_platform() -> tuple[openmm.Platform, str]:
    platform_names = [openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())]
    platform_name = "CPU" if "CPU" in platform_names else "Reference"
    return openmm.Platform.getPlatformByName(platform_name), platform_name


def minimize_dna_pdb(pdb_text: str, max_iterations: int = 40) -> dict[str, Any]:
    """Add missing hydrogens and run Amber14 + OBC1 implicit-solvent energy minimization on a DNA PDB."""
    pdb = app.PDBFile(io.StringIO(pdb_text))
    platform, platform_name = _select_platform()

    # Use lightweight non-solvent FF for rapid H-placement, then OBC1 + 1.4 nm cutoff for fast CPU minimization
    try:
        ff_h = _get_forcefield(dna_only=True, implicit_solvent=False)
        forcefield = _get_forcefield(dna_only=True, implicit_solvent=True)
        modeller = app.Modeller(pdb.topology, pdb.positions)
        modeller.addHydrogens(ff_h, platform=platform)
        ff_label = "Amber14 DNA.OL15 + OBC1 implicit solvent (1.4 nm cutoff)"
    except Exception:
        ff_h = _get_forcefield(dna_only=False, implicit_solvent=False)
        forcefield = _get_forcefield(dna_only=False, implicit_solvent=True)
        modeller = app.Modeller(pdb.topology, pdb.positions)
        modeller.addHydrogens(ff_h, platform=platform)
        ff_label = "Amber14 (amber14-all.xml) + OBC1 implicit solvent (1.4 nm cutoff)"

    system = forcefield.createSystem(
        modeller.topology,
        nonbondedMethod=app.CutoffNonPeriodic,
        nonbondedCutoff=1.4 * unit.nanometer,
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
