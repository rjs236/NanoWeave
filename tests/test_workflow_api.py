"""End-to-end Flask API, workflow orchestrator, and 13-page route integration tests."""

from __future__ import annotations

from pathlib import Path

import pytest

from app import create_app
from database.db import db


DOX_SMILES = "OCC(=O)[C@@]1(O)Cc2c(O)c3C(=O)c4cccc(OC)c4C(=O)c3c(O)c2[C@@H](O[C@H]2C[C@H](N)[C@H](O)[C@H](C)O2)C1"


@pytest.fixture()
def client(tmp_path: Path):
    test_db = tmp_path / "test_nanoweave.db"
    app = create_app(
        {
            "TESTING": True,
            "SQLALCHEMY_DATABASE_URI": f"sqlite:///{test_db.as_posix()}",
        }
    )
    with app.test_client() as tc:
        yield tc


def test_all_13_pages_render(client) -> None:
    routes = [
        "/",
        "/dashboard",
        "/projects/new",
        "/nanocarrier-selection",
        "/nanocarrier-design",
        "/drug-selection",
        "/molecular-preparation",
        "/interaction-analysis",
        "/evaluation",
        "/visualisation",
        "/reports",
        "/history",
        "/settings",
    ]
    for route in routes:
        resp = client.get(route)
        assert resp.status_code == 200, f"Route {route} returned {resp.status_code}"


def test_end_to_end_dna_workflow_evaluation_and_reports(client) -> None:
    # 1. Create Project
    p_resp = client.post(
        "/api/projects",
        json={
            "name": "End-to-End DNA Doxorubicin Test",
            "nanocarrier_category": "dna_nanostructure",
            "objective": "Compare CpG-rich vs AT-rich duplexes",
        },
    )
    assert p_resp.status_code == 201
    pid = p_resp.get_json()["project"]["id"]

    # 2. Design two DNA carriers (CpG-rich vs AT-tract)
    c1 = client.post(
        f"/api/projects/{pid}/nanocarriers",
        json={"category": "dna_nanostructure", "name": "CpG-12mer", "sequence": "CGCGAATTCGCG", "generate_3d": True},
    )
    assert c1.status_code == 201
    nc1_id = c1.get_json()["nanocarrier"]["id"]

    c2 = client.post(
        f"/api/projects/{pid}/nanocarriers",
        json={"category": "dna_nanostructure", "name": "AT-12mer", "sequence": "AAAATTTTAAAA", "generate_3d": True},
    )
    assert c2.status_code == 201
    nc2_id = c2.get_json()["nanocarrier"]["id"]

    # 3. Upload Doxorubicin via SMILES (offline-safe)
    d_resp = client.post(
        f"/api/projects/{pid}/drugs/upload",
        json={"name": "Doxorubicin", "smiles": DOX_SMILES},
    )
    assert d_resp.status_code == 201
    drug_id = d_resp.get_json()["drug"]["id"]

    # 4. Prepare drug (ETKDGv3 + OpenBabel pH 7.4 + Meeko PDBQT)
    prep_resp = client.post(f"/api/drugs/{drug_id}/prepare", json={"ph": 7.4})
    assert prep_resp.status_code == 200
    assert prep_resp.get_json()["drug"]["preparation_status"] == "prepared"

    # 5. Execute synchronous workflows for both DNA carriers
    for nc_id in (nc1_id, nc2_id):
        j_resp = client.post(
            f"/api/projects/{pid}/jobs",
            json={"nanocarrier_id": nc_id, "drug_id": drug_id, "sync": True, "parameters": {"run_openmm": True}},
        )
        assert j_resp.status_code == 202
        job = j_resp.get_json()["job"]
        assert job["status"] == "Completed"

    # 6. Verify evaluation ranked CpG-12mer (#1) over AT-12mer (#2)
    ov = client.get(f"/api/projects/{pid}/overview").get_json()
    evals = {e["nanocarrier_id"]: e for e in ov["evaluations"]}
    assert evals[nc1_id]["comparative_rank"] == 1
    assert evals[nc2_id]["comparative_rank"] == 2
    assert len(ov["results"]) >= 4

    # 7. Verify visualisation payload
    vis = client.get(f"/api/projects/{pid}/visualisation").get_json()
    assert len(vis["dna_charts"]) == 2
    assert len(vis["drug_charts"]) == 1
    assert vis["comparison_chart"] is not None
    assert len(vis["structures"]) >= 2

    # 8. Verify PDF & CSV report generation and download
    pdf_resp = client.post(f"/api/projects/{pid}/reports/pdf")
    assert pdf_resp.status_code == 201
    pdf_id = pdf_resp.get_json()["report"]["id"]
    dl_pdf = client.get(f"/api/reports/{pdf_id}/download")
    assert dl_pdf.status_code == 200
    assert dl_pdf.data.startswith(b"%PDF")

    csv_resp = client.post(f"/api/projects/{pid}/reports/csv")
    assert csv_resp.status_code == 201
    csv_id = csv_resp.get_json()["report"]["id"]
    dl_csv = client.get(f"/api/reports/{csv_id}/download")
    assert dl_csv.status_code == 200
    assert b"project_id" in dl_csv.data

    # 9. Verify job deletion endpoint removes job and cascades results
    job_id = ov["jobs"][0]["id"]
    del_job = client.delete(f"/api/jobs/{job_id}")
    assert del_job.status_code == 200
    assert client.get(f"/api/jobs/{job_id}").status_code == 404


def test_liposome_gates_unsupported_docking(client) -> None:
    pid = client.post(
        "/api/projects",
        json={"name": "Liposome Test", "nanocarrier_category": "liposome"},
    ).get_json()["project"]["id"]

    nc_id = client.post(
        f"/api/projects/{pid}/nanocarriers",
        json={
            "category": "liposome",
            "name": "HSPC-Chol",
            "lipids": [
                {"name": "HSPC", "mol_percent": 60, "mw": 762.1, "headgroup_charge": 0, "packing_parameter": 0.74},
                {"name": "Cholesterol", "mol_percent": 40, "mw": 386.65, "headgroup_charge": 0, "packing_parameter": 1.15},
            ],
        },
    ).get_json()["nanocarrier"]["id"]

    drug_id = client.post(
        f"/api/projects/{pid}/drugs/upload",
        json={"name": "Doxorubicin", "smiles": DOX_SMILES},
    ).get_json()["drug"]["id"]

    client.post(f"/api/projects/{pid}/jobs", json={"nanocarrier_id": nc_id, "drug_id": drug_id, "sync": True})
    ov = client.get(f"/api/projects/{pid}/overview").get_json()
    statuses = {r["method_name"]: r["compatibility_status"] for r in ov["results"]}
    assert statuses["Liposome-Drug Bilayer vs. Aqueous Partitioning Screen"] == "supported"
    assert statuses["Rigid-Receptor Molecular Docking (AutoDock Vina)"] == "unsupported"
