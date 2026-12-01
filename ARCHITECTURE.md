# NanoWeave System Architecture & Scientific Design Specification

## 1. System Architecture Overview

NanoWeave follows a strict four-layer modular architecture:

1. **Presentation Layer (`frontend/`)**:
   - Server-rendered Jinja2 HTML5/Bootstrap 5 templates + modular ES6 JavaScript (`static/js/`).
   - Interactive 2D data charts via **Plotly.js** and interactive 3D molecular viewers via **3Dmol.js**.
   - Zero scientific logic in the frontend; all calculations and structure preparations are retrieved via REST APIs (`/api/...`).

2. **Workflow & Orchestration Layer (`workflow/`)**:
   - `workflow_registry.py`: Extensible registry mapping each `nanocarrier_category` to its allowed design parameters, compatible analysis pipelines, unsupported method declarations, and evaluation criteria.
   - `task_manager.py`: Persistent asynchronous job execution (`Pending` -> `Running` -> `Completed` / `Failed`) backed by SQLite `AnalysisJob` records, using `ThreadPoolExecutor` locally and optionally delegating to Celery/Redis when configured.
   - `orchestrator.py`: Executes end-to-end automated pipelines (input validation -> carrier/drug prep -> compatible interaction workflows -> result persistence -> evaluation).

3. **Scientific Domain & Integration Layer (`modules/` & `integrations/`)**:
   - `integrations/pubchem.py`: PubChem PUG REST API client (name/CID lookup, properties, SDF/SMILES retrieval, error & timeout handling).
   - `integrations/biopython_adapter.py`: Sequence validation, GC%, MW, SantaLucia Nearest-Neighbor & Wallace $T_m$, FASTA parsing, PDB parsing.
   - `integrations/rdkit_adapter.py`: SMILES/SDF validation, physicochemical descriptors (MW, cLogP, TPSA, HBD/HBA, aromatic rings, QED), ETKDGv3 3D conformer generation, MMFF94 optimization, 2D SVG rendering.
   - `integrations/openbabel_adapter.py`: Format conversion (`SDF`/`PDB`/`MOL2`/`PDBQT`) and pH 7.4 protonation state assignment via Open Babel + Meeko PDBQT preparation.
   - `integrations/openmm_adapter.py`: Real Amber14 + GBn2 implicit-solvent potential energy calculation and energy minimization on DNA duplex PDBs.
   - `integrations/docking_adapter.py`: Adapter for AutoDock Vina / `smina` CLI and SCFBio DNA Dock endpoint. Detects executable availability; runs real docking when installed and reports `external_tool_missing` cleanly otherwise.

4. **Persistence & Reporting Layer (`database/`, `modules/evaluation/`, `modules/reporting/`)**:
   - SQLAlchemy ORM with SQLite (`Users`, `Projects`, `Nanocarriers`, `Drugs`, `MolecularStructures`, `AnalysisJobs`, `AnalysisResults`, `EvaluationResults`, `GeneratedReports`).
   - Transparent Evaluation Engine (`modules/evaluation/`): Never merges incomparable metrics into an arbitrary universal score; tags every datum as `calculated`, `predicted`, `experimental`, `reference`, or `unavailable`.
   - ReportLab PDF + Python CSV exporters (`modules/reporting/`).

---

## 2. Scientific Tool Compatibility Matrix

| Nanocarrier Category | Supported Design & Structural Methods | Supported Interaction / Compatibility Analyses | Explicitly Unsupported / Gated Methods |
| :--- | :--- | :--- | :--- |
| **DNA Nanostructures** (Phase 1) | Biopython sequence metrics, SantaLucia NN $T_m$, canonical B-DNA 3D PDB generator, PDB/mmCIF upload, OpenMM Amber14 energy minimization | DNA–drug intercalation (`5'-CG-3'`, `5'-GC-3'`) & A/T minor-groove motif compatibility (RDKit + Biopython), OpenMM DNA receptor energy check, AutoDock Vina DNA docking (when `vina` CLI configured) | Docking alone does **not** prove encapsulation efficiency, serum nuclease stability, or release kinetics. |
| **Liposomes** (Phase 2) | Lipid composition validation (mol% sum = 100%), weighted MW, headgroup charge, cholesterol rigidity window, critical packing parameter ($P$) | RDKit drug `MolLogP` / `TPSA` / pH 7.4 charge-based bilayer vs aqueous-core partitioning model | Rigid-receptor AutoDock Vina docking on composition-only inputs (requires equilibrated bilayer PDB + membrane MD). |
| **Polymeric Nanoparticles** (Phase 2) | Polymer class (PLGA/PLA/PCL/Chitosan/PEG-PLGA), MW, feed ratio, nanoprecipitation/emulsion metadata | Polarity & lipophilicity matrix compatibility screen (drug `MolLogP`/`TPSA` vs polymer hydrophobic/hydrophilic class) | Single-molecule rigid docking (polymer matrix encapsulation is an amorphous bulk/mesoscale process). |
| **Metallic Nanoparticles** (Phase 3) | Core composition (Au, Ag, $\text{Fe}_3\text{O}_4$, $\text{TiO}_2$), diameter (nm), surface-area/volume ratio, surface ligand coating | RDKit drug surface-coordination motif scan (thiol, amine, carboxylate anchoring groups) | Classical organic force-field docking (requires DFT or metal-specific parameters e.g. GolP/InterfaceFF). |

---

## 3. Phased Development Roadmap

- **Phase 1 (Core Functional Prototype)**: Project management, DNA nanocarrier design + 3D B-DNA generation, PubChem drug retrieval (Doxorubicin default + arbitrary drugs), RDKit/OpenBabel/Meeko prep, DNA–drug interaction & OpenMM/Vina adapters, 2D Plotly + 3Dmol.js visualization, Evaluation engine, PDF & CSV reports.
- **Phase 2 (Additional Nanocarriers)**: Liposome and Polymeric NP design schemas, carrier-specific biophysical analyses, comparative evaluation across comparable candidates, explicit gating of unsupported methods.
- **Phase 3 (Metallic & Extensible Features)**: Metallic NP schema & ligand motif screening, batch project comparison views, clean plugin/registry hooks for future carriers & GROMACS/Celery integration.
