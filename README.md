# NanoWeave: Integrated Platform for Nanocarrier Design and Analysis

NanoWeave is a modular, research-oriented computational nanomedicine web platform built with Python, Flask, SQLAlchemy, Biopython, RDKit, Open Babel, Meeko, OpenMM, Plotly.js, 3Dmol.js, and ReportLab.

It unifies nanocarrier design, drug retrieval and molecular preparation, carrier-compatible computational analysis, interactive 2D/3D visualization, transparent candidate evaluation, and reproducible PDF/CSV report generation.

---

## Key Features & Scientific Scope

1. **Four Extensible Nanocarrier Workflows** (`workflow/workflow_registry.py`):
   - **DNA-Based Nanostructures (Phase 1 — Full End-to-End)**:
     - Manual sequence / FASTA upload validation (`Biopython`).
     - Sequence length, GC%, ssDNA/dsDNA molecular weight, complement/reverse-complement, and SantaLucia (1998) Nearest-Neighbor $T_m$ (`Biopython`).
     - CpG (`5'-CG-3'`), GpC (`5'-GC-3'`), anthracycline trinucleotide, and A/T minor-groove motif scanning.
     - Canonical B-DNA 3D PDB generation ($\le 60\text{ bp}$) or external `.pdb`/`.cif`/`.mmcif` inspection.
     - Structural relaxation and potential energy calculation using **OpenMM (`amber14-all.xml` + `implicit/gbn2.xml`)**.
     - DNA–drug pharmacophore/motif compatibility analysis + optional **AutoDock Vina / smina** docking adapter.
   - **Liposomes (Phase 2)**: Lipid molar composition validation, weighted molecular weight, headgroup charge, cholesterol rigidity window, critical packing parameter ($P$), and RDKit cLogP/TPSA bilayer-vs-lumen partitioning screen. Rigid-receptor docking is explicitly gated as unsupported without an equilibrated bilayer PDB.
   - **Polymeric Nanoparticles (Phase 2)**: PLGA, PLA, PCL, PEG-PLGA, and Chitosan polarity compatibility screening and theoretical feed loading calculation; single-molecule rigid docking is gated as unsupported.
   - **Metallic Nanoparticles (Phase 3)**: Au, Ag, $\text{Fe}_3\text{O}_4$, and $\text{TiO}_2$ geometric SA/V ratio, core atom estimate, and RDKit SMARTS surface-anchoring motif (`-SH`, `-NH2`, `-COOH`) scan; classical organic force-field docking is explicitly gated as unsupported.

2. **Drug Selection & Molecular Preparation**:
   - **PubChem PUG REST API** lookup by drug name or CID (e.g., Doxorubicin CID `31703`) + local `.sdf`, `.mol`, `.mol2`, `.pdb`, `.smi` upload.
   - **RDKit** physicochemical descriptors, 2D SVG rendering, and `ETKDGv3` + `MMFF94`/`UFF` 3D conformer generation.
   - **Open Babel** protonation at physiological pH (default `7.4`) + **Meeko** `.pdbqt` export.

3. **Transparent Evaluation & Reporting**:
   - Explicitly separates `Calculated`, `Predicted`, `Experimental`, and `Unavailable` values.
   - Never collapses incomparable quantities into an arbitrary universal score.
   - Generates downloadable **ReportLab PDF** reports (with embedded comparative charts, software versions, and scientific limitations) and **CSV** datasets.

---

## Installation & Running Locally (Windows / Linux / macOS)

### 1. Create & Activate Python 3.12 Virtual Environment

```powershell
uv venv --python 3.12 .venv
.venv\Scripts\activate
```

### 2. Install Dependencies

```powershell
uv pip install -r requirements.txt
```

*(Or using `pip install -r requirements.txt` inside the activated virtual environment.)*

### 3. Optional External Tools

NanoWeave executes Biopython, RDKit, Open Babel, Meeko, and OpenMM directly in Python. For rigid molecular docking and external MD, optional CLI executables are detected automatically:

- **AutoDock Vina / smina**: Install `vina` (v1.2+) and add it to `PATH`, or set `NANOWEAVE_VINA_PATH=C:\path\to\vina.exe`. If absent, NanoWeave still prepares receptor & ligand `.pdbqt` files and cleanly marks Vina docking as `external_tool_missing` without fabricating scores.
- **GROMACS**: Set `NANOWEAVE_GMX_PATH` or add `gmx` to `PATH`.
- **Celery + Redis** (optional): Set `CELERY_BROKER_URL` and `CELERY_RESULT_BACKEND`. By default NanoWeave uses a persistent SQLite-backed `ThreadPoolExecutor` (`TaskManager`).

### 4. Start NanoWeave

```powershell
.venv\Scripts\python.exe app.py
```

Open `http://127.0.0.1:5000` in your browser.

---

## Cloud Deployment (Docker / Render / Railway)

Because NanoWeave runs compiled scientific libraries (`RDKit`, `OpenMM`, `Open Babel`, `SciPy`, ~388 MB installed), background analysis threads, and persistent SQLite/file outputs, **container-based hosts** (Render, Railway, Fly.io, Cloud Run, or a Docker VM) are recommended over serverless platforms like Vercel (which enforce a 250 MB bundle limit and ephemeral read-only filesystems).

### Deploy with Docker

The included [`Dockerfile`](Dockerfile) builds Python 3.12 with all scientific dependencies **plus `autodock-vina` pre-installed**:

```bash
docker build -t nanoweave .
docker run -p 5000:5000 nanoweave
```

### Deploy on Render (Blueprint)

1. Push this repository to GitHub (`rjs236/NanoWeave`).
2. In Render, choose **New → Blueprint** (or **New Web Service → Docker**) and connect `rjs236/NanoWeave`.
3. Render automatically picks up [`render.yaml`](render.yaml) and checks `/api/health`.
4. *(Optional)* Attach a Persistent Disk at `/app/data` and set `NANOWEAVE_DATABASE_URI`, `NANOWEAVE_UPLOAD_DIR`, `NANOWEAVE_RESULTS_DIR`, and `NANOWEAVE_REPORTS_DIR` as documented in `render.yaml`.

---

## Running Automated Tests

```powershell
.venv\Scripts\python.exe -m pytest -v
```

---

## Sample Datasets

Ready-to-test sample files are included in `sample_data/`:
- `sample_data/doxorubicin_motif_dna.fasta` (high-CpG 16-mer duplex)
- `sample_data/at_tract_dna.fasta` (AT-rich minor-groove duplex)
- `sample_data/doxorubicin_example.smi` (Doxorubicin SMILES)
- `sample_data/liposome_doxil_like.json`
- `sample_data/polymer_plga_example.json`

---

## Scientific Disclaimers

In silico sequence thermodynamics, structural minimization, motif compatibility, and docking scores **do not** prove experimental drug encapsulation efficiency, controlled release kinetics, colloidal stability, or in vivo therapeutic efficacy. All computational outputs should be paired with wet-lab characterization (DLS, zeta potential, UV-Vis/HPLC loading, and release/cytotoxicity assays).
