"""Modular workflow registry mapping nanocarrier categories to validated pipelines."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable


@dataclass(frozen=True)
class CarrierWorkflowSpec:
    """Declarative specification for a supported nanocarrier category."""

    category_id: str
    display_name: str
    phase_label: str
    short_description: str
    supported_methods: list[str] = field(default_factory=list)
    unsupported_methods: list[str] = field(default_factory=list)
    supports_3d_viewer: bool = False
    handler_name: str = ""


class WorkflowRegistry:
    """Extensible registry of nanocarrier design & interaction pipelines."""

    def __init__(self) -> None:
        self._specs: dict[str, CarrierWorkflowSpec] = {}
        self._handlers: dict[str, Callable] = {}

    def register(self, spec: CarrierWorkflowSpec, handler: Callable | None = None) -> None:
        self._specs[spec.category_id] = spec
        if handler is not None:
            self._handlers[spec.category_id] = handler

    def get_spec(self, category_id: str) -> CarrierWorkflowSpec:
        if category_id not in self._specs:
            raise ValueError(f"Unsupported nanocarrier category: '{category_id}'.")
        return self._specs[category_id]

    def get_handler(self, category_id: str) -> Callable:
        if category_id not in self._handlers:
            raise ValueError(f"No workflow handler registered for '{category_id}'.")
        return self._handlers[category_id]

    def list_specs(self) -> list[dict]:
        return [
            {
                "category_id": s.category_id,
                "display_name": s.display_name,
                "phase_label": s.phase_label,
                "short_description": s.short_description,
                "supported_methods": s.supported_methods,
                "unsupported_methods": s.unsupported_methods,
                "supports_3d_viewer": s.supports_3d_viewer,
            }
            for s in self._specs.values()
        ]


registry = WorkflowRegistry()


def register_default_workflows() -> None:
    """Populate the registry with Phase 1, Phase 2, and Phase 3 nanocarrier workflows."""
    from workflow.orchestrator import (
        execute_dna_pipeline,
        execute_liposome_pipeline,
        execute_metallic_pipeline,
        execute_polymer_pipeline,
    )

    registry.register(
        CarrierWorkflowSpec(
            category_id="dna_nanostructure",
            display_name="DNA-Based Nanostructures",
            phase_label="Phase 1 (Full 3D & Thermodynamics)",
            short_description="DNA duplexes, aptamer scaffolds, and DNA origami arms with Biopython thermodynamics, canonical B-DNA 3D modeling, OpenMM minimization, and DNA docking.",
            supported_methods=[
                "Biopython Sequence Validation, GC%, MW & SantaLucia NN Tm",
                "CpG/GpC Intercalation & AT Minor-Groove Motif Scan",
                "Canonical B-DNA 3D PDB Generation & PDB/mmCIF Upload",
                "OpenMM Amber14 + GBn2 Structural Energy Minimization",
                "AutoDock Vina DNA Docking (when Vina CLI is configured)",
            ],
            unsupported_methods=[
                "Docking alone cannot prove encapsulation %, serum nuclease stability, or release kinetics",
            ],
            supports_3d_viewer=True,
            handler_name="execute_dna_pipeline",
        ),
        handler=execute_dna_pipeline,
    )

    registry.register(
        CarrierWorkflowSpec(
            category_id="liposome",
            display_name="Liposomes",
            phase_label="Phase 2 (Formulation & Partitioning)",
            short_description="Phospholipid & cholesterol bilayer vesicles evaluated by critical packing parameter, surface headgroup charge, and drug bilayer-vs-lumen partitioning.",
            supported_methods=[
                "Lipid Molar Composition Validation (100% check)",
                "Weighted Packing Parameter (P) & Cholesterol Rigidity Window",
                "RDKit cLogP/TPSA/pH 7.4 Bilayer vs. Aqueous Core Partitioning Screen",
            ],
            unsupported_methods=[
                "Rigid-receptor AutoDock Vina docking on composition-only inputs (no equilibrated bilayer PDB)",
            ],
            supports_3d_viewer=False,
            handler_name="execute_liposome_pipeline",
        ),
        handler=execute_liposome_pipeline,
    )

    registry.register(
        CarrierWorkflowSpec(
            category_id="polymeric_nanoparticle",
            display_name="Polymeric Nanoparticles",
            phase_label="Phase 2 (Matrix Miscibility)",
            short_description="Biodegradable PLGA, PLA, PCL, PEG-PLGA, and Chitosan carriers evaluated for drug-matrix polarity compatibility and theoretical feed loading.",
            supported_methods=[
                "Polymer Class & Feed Ratio Validation",
                "Theoretical Feed Drug Loading Calculation",
                "RDKit cLogP/TPSA Polymer Matrix Miscibility Screen",
            ],
            unsupported_methods=[
                "Single-molecule rigid receptor docking (polymer matrices are amorphous bulk phases)",
            ],
            supports_3d_viewer=False,
            handler_name="execute_polymer_pipeline",
        ),
        handler=execute_polymer_pipeline,
    )

    registry.register(
        CarrierWorkflowSpec(
            category_id="metallic_nanoparticle",
            display_name="Metallic Nanoparticles",
            phase_label="Phase 3 (Surface Motif Gated)",
            short_description="Gold, Silver, Iron Oxide (SPION), and TiO2 core nanoparticles with geometric SA/V calculation and drug surface-coordination motif screening.",
            supported_methods=[
                "Spherical Core Geometry, SA/V Ratio & Atom-Count Approximation",
                "RDKit SMARTS Surface-Anchoring Motif Scan (-SH, -NH2, -COOH)",
            ],
            unsupported_methods=[
                "Classical empirical force-field docking (AutoDock Vina lacks metal chemisorption/polarization terms)",
            ],
            supports_3d_viewer=False,
            handler_name="execute_metallic_pipeline",
        ),
        handler=execute_metallic_pipeline,
    )
