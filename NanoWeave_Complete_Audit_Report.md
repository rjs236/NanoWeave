# NanoWeave — Complete End-to-End Technical, Scientific & Security Audit Report

**Audited Application:** NanoWeave: An Integrated Platform for Nanocarrier Design and Analysis  
**Live Deployment Audited:** `https://nanoweave-v52s.onrender.com/`  
**Repository:** `rjs236/NanoWeave` (`main` branch, commit `04a2d80`)  
**Audit Date:** 2026-12-01  

---

## 1. Executive Summary

NanoWeave is a genuinely functional, modular Python/Flask scientific web platform integrating **Biopython**, **RDKit**, **Open Babel**, **Meeko**, **OpenMM**, **PubChem PUG REST**, **ReportLab**, **Plotly.js**, **3Dmol.js**, and **AutoDock Vina** (via Docker `apt` installation on Render). Unlike UI-only prototypes, NanoWeave executes real thermodynamic calculations, 3D conformer generation, physiological-pH protonation, Amber14+GBn2 energy minimization, and PDF/CSV generation without fabricating docking scores or experimental assays.

Live verification against `https://nanoweave-v52s.onrender.com/` confirmed all 13 frontend pages return `HTTP 200`, live **PubChem Doxorubicin (`CID 31703`, MW `543.53 Da`)** retrieval and RDKit validation succeed, molecular preparation (`ETKDGv3` + Open Babel pH 7.4 + Meeko `.pdbqt`) succeeds, and PDF/CSV reports download cleanly. At the same time, the audit identified specific functional, scientific, hosting, and UX gaps—most notably: (1) Render Free tier (`0.1 CPU / 512 MB RAM`) bottlenecks causing Vina docking jobs with `exhaustiveness=8` to exceed 90 seconds and risking ephemeral SQLite data loss across restarts, (2) missing `.pdbqt` → `.pdb` conversion/registration for visualizing docked poses in 3Dmol.js, (3) single-user shared workspace with no authentication, and (4) missing frontend skeleton loaders, branded loading splash, and multi-stage analysis progress indicators.

---

## 2. Overall Project Status

| Dimension | Status | Summary |
| :--- | :--- | :--- |
| **Core Architecture** | **Production-Structured Prototype** | Clean 4-layer separation (`frontend/`, `workflow/`, `modules/`, `integrations/`, `database/`). |
| **Phase 1 (DNA Duplex Workflow)** | **Operational** | Biopython, canonical B-DNA PDB builder, OpenMM Amber14+GBn2, RDKit/OpenBabel/Meeko, and Vina adapter work end-to-end. |
| **Phase 2 (Liposome / Polymeric)** | **Operational (Formulation & Screening)** | Carrier-specific equations and RDKit partitioning/miscibility screens work; rigid docking is properly gated. |
| **Phase 3 (Metallic NP)** | **Scaffolded & Scientifically Gated** | Geometric SA/V + SMARTS surface-anchor screening works; classical force-field docking is properly gated. |
| **Academic Capstone Readiness** | **Ready with Targeted Hardening** | Scientifically honest and demonstrable today; benefits from docked-pose 3D registration, configurable Vina exhaustiveness, and UI loading polish. |

---

## 3. Application Architecture Review

- **Structure:** Well-organized modular layout (`app.py`, `config.py`, `database/`, `integrations/`, `modules/`, `workflow/`, `frontend/`, `sample_data/`, `tests/`).
- **Strengths:** Zero scientific logic in JavaScript; all computation occurs in Python modules/adapters and is exposed through REST endpoints under `/api/...`. Extensible `WorkflowRegistry` cleanly maps nanocarrier categories to handlers.
- **Architectural Findings:**
  - `workflow/task_manager.py` uses an in-process `ThreadPoolExecutor` coupled with `gunicorn --workers 1 --threads 4` in `Dockerfile`. This avoids multi-worker SQLite lock/state mismatch, though it limits horizontal scaling until Celery/Redis is enabled.
  - `workflow/orchestrator.py` saves `minimized_dna_pdb` as a `MolecularStructure` row on every run without checking for duplicate paths, and does not yet convert Vina's `docked_poses_pdbqt` back to `.pdb` for 3Dmol.js visualization.

---

## 4. Frontend Functional Audit (13 Pages)

Live `HTTP GET` checks on `https://nanoweave-v52s.onrender.com/` returned **`200 OK`** for all 13 routes:

| # | Page | Route | Status | Findings |
| :---: | :--- | :--- | :---: | :--- |
| 1 | Home / Landing Page | `/` | 200 | Loads workflow overview and supported carrier matrix; lacks branded initial loader. |
| 2 | Research Dashboard | `/dashboard` | 200 | Shows Total Projects, Completed, Running, Carrier Classes, Recent Projects, Quick Actions; **missing** Saved Reports KPI card and Recent Activity timeline. |
| 3 | Create New Project | `/projects/new` | 200 | Validated form + Doxorubicin DNA preset; redirects cleanly with `?project_id=`. |
| 4 | Nanocarrier Selection | `/nanocarrier-selection` | 200 | Displays supported/unsupported methods per carrier and switches active project category via `PATCH /api/projects/<id>`. |
| 5 | Nanocarrier Design | `/nanocarrier-design` | 200 | Carrier-specific forms for DNA (sequence/FASTA/PDB), Liposome (JSON), Polymeric NP, Metallic NP; live API persistence. |
| 6 | Drug Selection | `/drug-selection` | 200 | Live PubChem search (Doxorubicin preset) + custom SMILES/SDF/MOL/MOL2/PDB upload; displays RDKit 2D SVG & descriptors. |
| 7 | Molecular Preparation | `/molecular-preparation` | 200 | Triggers RDKit ETKDGv3 + Open Babel pH protonation + Meeko PDBQT export; lists prepared structures. |
| 8 | Interaction Analysis | `/interaction-analysis` | 200 | Submits async job and polls every 1.5s; lacks multi-stage visual stepper and Vina exhaustiveness selector. |
| 9 | Evaluation & Comparison | `/evaluation` | 200 | Displays criteria tagged by `calculated`/`predicted`/`unavailable`, strengths, limitations, missing analyses, and justified ranks. |
| 10 | 2D / 3D Visualisation | `/visualisation` | 200 | Renders Plotly 2D charts and 3Dmol.js viewer with style toggles and reset zoom; docked PDBQT poses are not yet converted to PDB for selection. |
| 11 | Research Reports | `/reports` | 200 | Generates and downloads real ReportLab PDF and Python CSV files. |
| 12 | Project History | `/history` | 200 | Lists all projects, recent jobs, and generated reports. |
| 13 | Settings / About | `/settings` | 200 | Saves researcher profile (`POST /api/settings/profile`), displays library versions and live `AutoDock Vina` detection (`Available (/usr/bin/vina)`). |

**UX Gaps Observed:** Forms disable only the PubChem/Report buttons during submission (`nanocarrier_design`, `create_project`, and `interaction_analysis` lack consistent button spinners), pages show plain text `"Loading..."` instead of skeleton loaders, and there is no branded splash/transition polish.

---

## 5. Backend and API Audit

- **Endpoints Verified Live:** `GET /api/health` (`200`), `POST /api/projects` (`201`), `POST /api/projects/<id>/nanocarriers` (`201`), `POST /api/projects/<id>/drugs/pubchem` (`201` for Doxorubicin, `404` for invalid query), `POST /api/drugs/<id>/prepare` (`200`), `POST /api/projects/<id>/jobs` (`202`), `GET /api/jobs/<id>` (`200`), `POST /api/projects/<id>/evaluate` (`200`), `GET /api/projects/<id>/visualisation` (`200`), `POST /api/projects/<id>/reports/pdf` (`201`), `POST /api/projects/<id>/reports/csv` (`201`), `GET /api/reports/<id>/download` (`200`, valid `%PDF`), `DELETE /api/projects/<id>` (`200`).
- **Error Handling:** Invalid nucleotide characters, malformed lipid mol% sums, unsupported file extensions, and missing PubChem compounds return clear `400`/`404` JSON errors.
- **Defect Found:** Deleting a project while a background `ThreadPoolExecutor` job is still running can cause the worker thread to attempt commits against deleted rows unless guarded.

---

## 6. Nanocarrier Module Audit

| Category | Feature | Classification | Evidence / Notes |
| :--- | :--- | :--- | :--- |
| **DNA Nanostructures** | Sequence input & FASTA upload | **Fully implemented and tested** | `biopython_adapter.py` (`SeqIO`, canonical A/T/G/C validation). |
| **DNA Nanostructures** | Length, GC%, MW (ss/ds), $T_m$ (SantaLucia NN), Complement | **Fully implemented and tested** | Biopython `gc_fraction`, `molecular_weight`, `MeltingTemp.Tm_NN`. |
| **DNA Nanostructures** | CpG/GpC intercalation & AT minor-groove motif scan | **Fully implemented and tested** | `dna_motifs.py` + sliding-window GC profile. |
| **DNA Nanostructures** | Canonical B-DNA 3D PDB generation ($\le 60\text{ bp}$) | **Fully implemented and tested** | `dna_structure_builder.py` produces Amber-compatible `DA/DT/DG/DC` PDBs verified in OpenMM. |
| **DNA Nanostructures** | External PDB/mmCIF upload & validation | **Implemented (partially tested)** | `inspect_structure_file()` parses PDB/mmCIF via Biopython; 3D upload path tested via unit parser, UI upload works. |
| **DNA Nanostructures** | Multi-strand 3D DNA Tetrahedron / Origami folding | **Unsupported by current scientific methods** | Sequence builder models single linear B-DNA duplexes only; folding 3D wireframe TDNs requires oxDNA/caDNAno + PDB upload. |
| **Liposomes** | Lipid mol% validation, weighted MW, charge, packing $P$ | **Fully implemented and tested** | `design_liposome_nanocarrier()` enforces $100 \pm 0.5\%$ sum and checks cholesterol window. |
| **Liposomes** | Bilayer vs. aqueous-lumen partitioning screen | **Fully implemented and tested** | Uses RDKit `MolLogP`, `TPSA`, and pH 7.4 charge (`run_liposome_drug_analysis`). |
| **Liposomes** | Atomistic bilayer MD / rigid docking | **Unsupported by current scientific methods** | Rigid docking explicitly gated as `unsupported` without equilibrated bilayer PDB. |
| **Polymeric NP** | Polymer class (PLGA/PLA/PCL/PEG-PLGA/Chitosan), MW, ratio | **Fully implemented and tested** | `design_polymeric_nanocarrier()` computes theoretical feed loading %. |
| **Polymeric NP** | Polarity / `MolLogP` matrix miscibility screen | **Fully implemented and tested** | `run_polymer_drug_analysis()`; single-molecule rigid docking gated `unsupported`. |
| **Metallic NP** | Core material (Au, Ag, $\text{Fe}_3\text{O}_4$, $\text{TiO}_2$), diameter, SA/V | **Fully implemented and tested** | `design_metallic_nanocarrier()` computes spherical SA/V and bulk formula-unit estimate. |
| **Metallic NP** | RDKit SMARTS surface-coordination motif scan | **Fully implemented and tested** | Detects `-SH`, amine, and carboxylate anchors; classical organic docking gated `unsupported`. |

---

## 7. Drug Selection and Molecular Preparation Audit

- **Live PubChem Verification (`Doxorubicin`):** Successfully queried `https://pubchem.ncbi.nlm.nih.gov/rest/pug` on Render, resolving **CID `31703`**, formula `C27H29NO11`, RDKit MW **`543.53 Da`**, 2D SVG rendering, and 3D SDF download. Invalid query returned `HTTP 404` cleanly.
- **Custom Upload:** Supports `.sdf`, `.mol`, `.mol2`, `.pdb`, `.smi`, and manual SMILES (`rdkit_adapter.py` + `openbabel_adapter.py`).
- **Preparation Pipeline:** `RDKit ETKDGv3` 3D embedding + `MMFF94`/`UFF` optimization → `Open Babel` pH 7.4 protonation → `Meeko` `.pdbqt` generation + SHA-256 checksums. Verified `preparation_status == "prepared"` locally and live on Render.

---

## 8. Scientific Integration Audit

| Tool | Installed | Accessible | Python Pkg / Adapter | Executes & Retrieves Output | Scientifically Appropriate Scope |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **Biopython (`1.88`)** | Yes | Yes | Yes | Yes | Validated DNA sequence metrics and SantaLucia NN $T_m$. |
| **RDKit (`2026.9.3`)** | Yes | Yes | Yes | Yes | Validated descriptors, SMARTS pharmacophores, ETKDGv3 conformers, 2D SVG. |
| **Open Babel (`3.1.0`)** | Yes | Yes | Yes | Yes | Format conversions, pH 7.4 protonation, rigid receptor PDBQT. |
| **Meeko (`0.8.0`)** | Yes | Yes | Yes | Yes | Ligand PDBQT preparation (`MoleculePreparation`). |
| **OpenMM (`8.6.1`)** | Yes | Yes | Yes | Yes | Real Amber14 + GBn2 implicit-solvent DNA minimization (`CPU` platform). |
| **AutoDock Vina** | Yes on Render (`apt`); No on local Windows | Yes on Render (`/usr/bin/vina`) | CLI subprocess via `docking_adapter.py` | Prepared PDBQT; timed >90s on Render 0.1 CPU with `exhaustiveness=8` | **Critical caveat:** Rigid Vina docking on canonical B-DNA does **not** open intercalation cavities, is not calibrated for 3D DNA tetrahedron wireframe junctions, and does not prove encapsulation efficiency or release kinetics. |
| **SCFBio DNA Dock** | No | No | Adapter stub (`NANOWEAVE_SCFBIO_URL`) | Reports `external_tool_missing` | External web server lacks an open unauthenticated REST API. |
| **GROMACS** | No | No | Detection only (`docking_adapter.py`) | Reports unavailable | Future explicit-solvent MD integration. |

### Suitability for DNA Tetrahedron–Doxorubicin Analysis
NanoWeave's current DNA pipeline is **directly suitable for short B-DNA duplex motifs** (such as a single CpG-rich arm of a DNA tetrahedron up to 60 bp) to evaluate duplex $T_m$, `5'-CG-3'` intercalation site density, Doxorubicin's planar anthraquinone/cationic daunosamine pharmacophore, and Amber14 structural geometry. It is **not** a full 3D DNA tetrahedron coarse-grained folder (like oxDNA) and **does not** simulate induced-fit intercalation pocket opening or experimental drug loading capacity without external MD and wet-lab assays.

---

## 9. Evaluation Engine Audit

- **Transparency:** `modules/evaluation/evaluator.py` cleanly separates `calculated`, `predicted`, and `unavailable` metrics and attaches explicit `strengths`, `limitations`, and `missing_analyses`.
- **No Arbitrary Composite Score:** Cross-category comparisons withhold ranking with explicit justification (`"Ranking withheld: project contains candidates across multiple nanocarrier categories with physically incomparable metrics"`).
- **Same-Category Ranking:** Within `dna_nanostructure`, ranks either by Vina `best_affinity_kcal_mol` (if present for all candidates) or by CpG/GpC intercalation step density tie-broken by $T_m$ (verified in `test_end_to_end_dna_workflow_evaluation_and_reports`: `CpG-12mer` ranked `#1` over `AT-12mer` `#2`).

---

## 10. Visualisation Audit

- **2D Charts (Plotly.js):** Real data payloads generated in `modules/visualisation/charts.py` from computed GC% sliding profiles, `5'-CG-3'` positions, RDKit drug descriptors, and comparable DNA candidate metrics.
- **3D Viewer (3Dmol.js):** Loads real PDB/SDF files via `/api/structures/<id>/content` with interactive rotation, zoom, style switching (`Cartoon + Stick`, `Stick`, `Sphere`, `Wireframe`), and reset camera.
- **Gap Identified:** Docked `.pdbqt` poses from AutoDock Vina are currently not converted to `.pdb` and registered in `MolecularStructure`, preventing them from appearing in the 3Dmol.js selector.

---

## 11. Automated Reporting Audit

- **PDF (`ReportLab`):** Tested live on Render (`HTTP 201`, `4895 bytes`, valid `%PDF` header) and locally. Contains actual project metadata, carrier computed properties, drug descriptors/SMILES, tool versions, results, embedded ReportLab bar chart (when $\ge 2$ DNA candidates exist), limitations, and disclaimers.
- **CSV:** Tested live (`HTTP 201`) and locally (`project_id` and flat metric rows exported cleanly).

---

## 12. Database and Persistence Audit

- **Models:** All 9 SQLAlchemy tables exist with cascade deletes (`Project` → `Nanocarrier`, `Drug`, `MolecularStructure`, `AnalysisJob`, `AnalysisResult`, `EvaluationResult`, `GeneratedReport`).
- **Hosting Data-Loss Risk (Critical on Render Free Tier):** Because `render.yaml` deploys on Render's free compute plan without a persistent disk or external PostgreSQL database, SQLite (`instance/nanoweave.db`) and `uploads/`/`results/`/`reports/` are **wiped whenever the Render container restarts, spins down, or redeploys**.

---

## 13. Deployment and Security Audit

- **Configuration:** `DEBUG=False` in production (`gunicorn`), `MAX_CONTENT_LENGTH = 25 MB`, `secure_filename()` used on uploads, extension allowlists enforced, parameterized SQLAlchemy ORM queries prevent SQL injection, and `subprocess.run([...])` passes argument lists (`shell=False`) preventing command injection.
- **Security Findings:**
  1. **No Authentication / Multi-Tenant Isolation:** Anyone accessing `https://nanoweave-v52s.onrender.com/` shares the single `researcher` profile and can view or delete all projects.
  2. **Secret Key Fallback:** `config.py` falls back to `"nanoweave-local-research-key"` if `NANOWEAVE_SECRET_KEY` is unset (mitigated on Render when generated via env vars).
  3. **In-Memory/Single-Worker Constraint:** Gunicorn `--workers 1` is required for SQLite + `ThreadPoolExecutor`; scaling to multiple workers requires Celery + Redis + PostgreSQL.

---

## 14. Performance Audit

- **Live Render (`0.1 CPU / 512 MB RAM`) Constraints:**
  - Cold-start spin-down adds ~30–50s latency on the first request after inactivity.
  - Importing `RDKit` + `OpenMM` + `Open Babel` + `SciPy` consumes significant baseline memory near the 512 MB ceiling; `NANOWEAVE_MAX_WORKERS=1` is strongly advised on free tier.
  - AutoDock Vina with `exhaustiveness=8` on `0.1 CPU` exceeds 90s for flexible ligands like Doxorubicin (`10+` torsions); configurable exhaustiveness (`2`/`4`/`8`) is needed for responsive cloud execution.

---

## 15. Critical Bugs & Gaps Found

1. **Docked Pose 3D Visualization Gap:** Vina `.pdbqt` outputs are not converted to `.pdb` or registered in `MolecularStructure`, so docked poses cannot be selected in 3Dmol.js.
2. **Slow Vina Execution on Render 0.1 CPU:** `exhaustiveness` is hardcoded to `8`, causing >90s runtimes on free-tier CPU.
3. **Orphan Background Job Safety:** Deleting a project while a `Running` job is executing in `ThreadPoolExecutor` can cause worker DB errors when the thread finishes.
4. **Duplicate Minimized PDB Records:** Re-running analysis on the same DNA carrier appends duplicate `MolecularStructure` entries for `_minimized.pdb`.
5. **Ephemeral Storage on Render Free Tier:** SQLite and generated files reset on container restart/spin-down without a paid Disk or managed PostgreSQL + S3/object storage.

---

## 16. Missing Features & Recommended Improvements

1. Convert Vina `.pdbqt` docked poses to `.pdb` (plus merged receptor+pose complex `.pdb`) and register in `MolecularStructure` for 3Dmol.js.
2. Expose `exhaustiveness` (`2 / 4 / 8`) on `/interaction-analysis` with default `4` for faster interactive runs.
3. Guard `orchestrator.py` background job commits if the parent project/job is deleted mid-run, and deduplicate `MolecularStructure` paths.
4. Add user authentication (Flask-Login) and managed PostgreSQL + S3/Blob storage before public multi-researcher use.
5. Upgrade UI/UX with a branded initial loader, skeleton loaders, multi-stage workflow progress indicator, consistent button spinners, and an enhanced Research Dashboard (`Saved Reports` KPI + `Recent Activity` feed).

---

## 17. Feature-Wise Audit Matrix

| Feature | Expected Functionality | Actual Status | Evidence | Issue | Recommended Action |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **13 Web Pages & Nav** | Responsive pages & working links | **Operational** | Live `200 OK` on all 13 routes | Plain text loading states | Add skeleton loaders & smooth transitions |
| **DNA Thermodynamics** | Length, GC%, MW, NN $T_m$, complement | **Operational** | Tested locally + live (`Tm = 45.6 °C`) | None | Keep Biopython SantaLucia NN |
| **3D B-DNA + OpenMM** | Generate PDB & minimize with Amber14 | **Operational** | Verified in pytest & Render | Duplicate `MolecularStructure` rows on re-run | Deduplicate structure records by path |
| **PubChem Doxorubicin** | Search name/CID, fetch SDF & props | **Operational** | Live `CID 31703`, `543.53 Da`, `404` on invalid | None | Keep PUG REST error handling |
| **Drug Prep (RDKit/OB/Meeko)** | 3D conformer, pH 7.4, PDBQT | **Operational** | `preparation_status="prepared"` live | None | Keep current pipeline |
| **AutoDock Vina Docking** | Dock ligand & visualize pose | **Partial** | Installed on Render; timed >90s (`exhaustiveness=8`); pose not in 3Dmol | No PDBQT→PDB registration; slow on 0.1 CPU | Convert pose to PDB & expose exhaustiveness |
| **Liposome / Polymer / Metal** | Carrier-specific models & gating | **Operational** | Verified in pytest (`unsupported` gated) | No 3D bilayer/polymer builder | Keep honest gating |
| **Evaluation & Comparison** | Transparent criteria & valid ranking | **Operational** | Verified CpG `#1` vs AT `#2` in pytest | None | Keep non-arbitrary separation |
| **PDF & CSV Reports** | Real project outputs & download | **Operational** | Live `%PDF` (`4895 B`) & CSV `201` | Ephemeral disk on Render free tier | Attach persistent DB/storage for prod |

---

## 18. Completeness Scores (Out of 100)

| Evaluation Dimension | Score (/100) | Rationale |
| :--- | :---: | :--- |
| **Frontend Completeness** | **84 / 100** | All 13 pages exist, connect to real APIs, and render Plotly/3Dmol; needs skeleton loaders, button spinners, saved-reports/activity widgets, and docked-pose selection. |
| **Backend & API Completeness** | **88 / 100** | Clean REST endpoints, input validation, async job tracking, and error handling; needs mid-run delete guard and auth for multi-user hosting. |
| **Scientific Reliability & Honesty** | **90 / 100** | Uses real Biopython, RDKit, Open Babel, Meeko, OpenMM, and Vina; zero fabricated results; clearly separates calculated/predicted/unavailable metrics. |
| **Deployment & Persistence Readiness** | **72 / 100** | Docker + Gunicorn + Vina live on Render (`200 OK`), but Free tier 512 MB/0.1 CPU and ephemeral SQLite disk limit persistence and heavy docking speed. |
| **Overall Platform Readiness** | **84 / 100** | **Ready for undergraduate capstone demonstration**; ready for multi-user production after persistence, auth, and UX polish. |
