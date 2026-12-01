"""Unit tests for NanoWeave scientific modules and adapters."""

from __future__ import annotations

import pytest

from integrations import biopython_adapter, openbabel_adapter, openmm_adapter, rdkit_adapter
from modules.evaluation.evaluator import evaluate_project_candidates
from modules.nanocarrier_design.designer import (
    design_dna_nanocarrier,
    design_liposome_nanocarrier,
    design_metallic_nanocarrier,
    design_polymeric_nanocarrier,
)
from modules.nanocarrier_design.dna_structure_builder import build_bdna_duplex_pdb
from modules.sequence_analysis.dna_motifs import analyze_dna_binding_motifs


DOX_SMILES = "OCC(=O)[C@@]1(O)Cc2c(O)c3C(=O)c4cccc(OC)c4C(=O)c3c(O)c2[C@@H](O[C@H]2C[C@H](N)[C@H](O)[C@H](C)O2)C1"


def test_dna_sequence_analysis_and_validation() -> None:
    res = biopython_adapter.analyze_dna_sequence("CGCGAATTCGCGATCG", na_mm=50.0, oligo_um=0.25)
    assert res["length_nt"] == 16
    assert res["gc_content_pct"] == 62.5
    assert res["complement"] == "GCGCTTAAGCGCTAGC"
    assert res["tm_nearest_neighbor_c"] > 40.0
    assert res["molecular_weight_ds_da"] > res["molecular_weight_ss_da"]

    with pytest.raises(ValueError, match="Unsupported nucleotide"):
        biopython_adapter.validate_dna_sequence("ATCGX123")


def test_dna_motifs_cpg_and_at_tracts() -> None:
    cpg_motifs = analyze_dna_binding_motifs("CGCGAATTCGCGATCG")
    assert cpg_motifs["cpg_count"] == 5
    assert cpg_motifs["intercalation_step_density_pct"] > 30.0

    at_motifs = analyze_dna_binding_motifs("AAATTTTAAAATTTTT")
    assert at_motifs["cpg_count"] == 0
    assert at_motifs["at_tract_count"] >= 1


def test_bdna_3d_builder_and_openmm_minimization() -> None:
    built = build_bdna_duplex_pdb("CGCGAATTCGCG")
    assert built["base_pairs"] == 12
    assert "ATOM" in built["pdb_text"]

    omm = openmm_adapter.minimize_dna_pdb(built["pdb_text"], max_iterations=50)
    assert omm["final_potential_energy_kj_mol"] < omm["initial_potential_energy_kj_mol"]
    assert omm["atom_count_with_hydrogens"] > built["atom_count_heavy"]


def test_rdkit_openbabel_meeko_doxorubicin_prep() -> None:
    mol = rdkit_adapter.parse_molecule(smiles=DOX_SMILES)
    desc = rdkit_adapter.compute_drug_descriptors(mol)
    assert 540.0 <= desc["descriptors"]["molecular_weight"] <= 546.0
    assert desc["pharmacophore_flags"]["anthraquinone_core"] is True
    assert desc["pharmacophore_flags"]["protonatable_amine"] is True

    mol_3d, _ = rdkit_adapter.generate_3d_conformer(mol)
    sdf = rdkit_adapter.mol_to_sdf_text(mol_3d)
    prot = openbabel_adapter.protonate_for_ph(sdf, ph=7.4)
    assert prot["net_charge_at_ph"] >= 0

    pdbqt = openbabel_adapter.prepare_ligand_pdbqt(mol_3d)
    assert "ATOM" in pdbqt["pdbqt_text"] or "HETATM" in pdbqt["pdbqt_text"]


def test_liposome_polymer_metallic_validation() -> None:
    lipo = design_liposome_nanocarrier(
        "Test Liposome",
        lipids=[
            {"name": "HSPC", "mol_percent": 60, "mw": 762.1, "headgroup_charge": 0, "packing_parameter": 0.74},
            {"name": "Cholesterol", "mol_percent": 40, "mw": 386.65, "headgroup_charge": 0, "packing_parameter": 1.15},
        ],
    )
    assert lipo["computed_properties"]["total_mol_percent"] == 100.0

    with pytest.raises(ValueError, match="sum to 100%"):
        design_liposome_nanocarrier("Bad Liposome", lipids=[{"name": "HSPC", "mol_percent": 50}])

    poly = design_polymeric_nanocarrier("PLGA NP", polymer_type="PLGA 50:50", molecular_weight_kda=40.0, drug_polymer_ratio=0.2)
    assert poly["computed_properties"]["theoretical_feed_drug_loading_pct"] == pytest.approx(16.67, abs=0.05)

    metal = design_metallic_nanocarrier("AuNP-20", core_material="Au", diameter_nm=20.0)
    assert metal["computed_properties"]["surface_area_to_volume_nm_inv"] == 0.3


def test_dna_3d_skip_above_60bp() -> None:
    long_seq = "ATGC" * 18  # 72 bp
    res = design_dna_nanocarrier("Long Origami Segment", sequence_or_fasta=long_seq, generate_3d=True)
    assert res["generated_pdb_text"] is None
    assert res["computed_properties"]["structure_3d_status"] == "skipped_sequence_over_60bp"


def test_pubchem_retries_on_503_and_caches(monkeypatch) -> None:
    from integrations.pubchem import PubChemClient

    PubChemClient._cache.clear()
    calls = {"count": 0}

    class FakeResp:
        def __init__(self, code: int, payload: dict | None = None, text: str = ""):
            self.status_code = code
            self._payload = payload
            self.text = text
            self.headers = {}

        def json(self):
            return self._payload

    def fake_get(url, headers=None, timeout=None):
        calls["count"] += 1
        if calls["count"] == 1:
            return FakeResp(503, text="PUGREST.ServerBusy")
        if "/property/" in url:
            return FakeResp(
                200,
                payload={
                    "PropertyTable": {
                        "Properties": [
                            {"CID": 31703, "Title": "Doxorubicin", "CanonicalSMILES": DOX_SMILES}
                        ]
                    }
                },
            )
        return FakeResp(404)

    monkeypatch.setattr("integrations.pubchem.requests.get", fake_get)
    monkeypatch.setattr("integrations.pubchem.time.sleep", lambda _: None)

    client = PubChemClient(max_retries=2)
    first = client.fetch_compound("Doxorubicin")
    assert first["cid"] == 31703
    assert calls["count"] == 3  # 503 retry + 200 property + 404 3D SDF

    # Second call should be served from in-memory TTL cache without hitting HTTP
    second = client.fetch_compound("doxorubicin")
    assert second["cid"] == 31703
    assert calls["count"] == 3


def test_vina_low_memory_guard(monkeypatch, tmp_path) -> None:
    from integrations import docking_adapter

    fake_vina = tmp_path / "vina"
    fake_vina.write_text("stub", encoding="utf-8")
    monkeypatch.setattr("integrations.docking_adapter.Config.VINA_EXECUTABLE", str(fake_vina))
    monkeypatch.setattr("integrations.docking_adapter.get_container_memory_limit_mb", lambda: 512)
    monkeypatch.setattr("integrations.docking_adapter._detect_vina_version", lambda _: "1.2.3")
    monkeypatch.delenv("NANOWEAVE_ALLOW_LOW_MEM_VINA", raising=False)

    res = docking_adapter.run_vina_docking(
        receptor_pdbqt_path=tmp_path / "rec.pdbqt",
        ligand_pdbqt_path=tmp_path / "lig.pdbqt",
        output_pdbqt_path=tmp_path / "out.pdbqt",
        center=(0.0, 0.0, 0.0),
    )
    assert res["executed"] is False
    assert res["compatibility_status"] == "partial"
    assert "512 MB" in res["message"]
