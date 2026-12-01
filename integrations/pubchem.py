"""PubChem PUG REST API integration adapter for NanoWeave."""

from __future__ import annotations

from typing import Any
from urllib.parse import quote

import requests

from config import Config


class PubChemError(Exception):
    """Base error for PubChem PUG REST interactions."""


class PubChemNotFoundError(PubChemError):
    """Raised when a compound cannot be resolved in PubChem."""


class PubChemClient:
    """Client for retrieving compound metadata, properties, and structures from PubChem."""

    PROPERTY_FIELDS = [
        "Title",
        "IUPACName",
        "MolecularFormula",
        "MolecularWeight",
        "CanonicalSMILES",
        "IsomericSMILES",
        "ConnectivitySMILES",
        "InChIKey",
        "XLogP",
        "TPSA",
        "HBondDonorCount",
        "HBondAcceptorCount",
        "RotatableBondCount",
        "Charge",
        "HeavyAtomCount",
        "Complexity",
    ]

    def __init__(self, base_url: str | None = None, timeout: int | None = None) -> None:
        self.base_url = (base_url or Config.PUBCHEM_BASE_URL).rstrip("/")
        self.timeout = timeout or Config.PUBCHEM_TIMEOUT_SEC

    def _get(self, path: str) -> requests.Response:
        url = f"{self.base_url}/{path.lstrip('/')}"
        try:
            resp = requests.get(url, timeout=self.timeout)
        except requests.RequestException as exc:
            raise PubChemError(f"Network error contacting PubChem PUG REST API: {exc}") from exc
        if resp.status_code == 404:
            raise PubChemNotFoundError("Compound not found in PubChem.")
        if resp.status_code >= 400:
            raise PubChemError(f"PubChem PUG REST API returned HTTP {resp.status_code}: {resp.text[:240]}")
        return resp

    def fetch_compound(self, query: str | int) -> dict[str, Any]:
        """Resolve a drug name or PubChem CID and fetch properties + 3D/2D SDF."""
        cleaned = str(query).strip()
        if not cleaned:
            raise ValueError("Search query cannot be empty.")

        if cleaned.isdigit():
            identifier_path = f"compound/cid/{cleaned}"
        else:
            identifier_path = f"compound/name/{quote(cleaned, safe='')}"

        props_csv = ",".join(self.PROPERTY_FIELDS)
        resp = self._get(f"{identifier_path}/property/{props_csv}/JSON")
        payload = resp.json()
        props_list = payload.get("PropertyTable", {}).get("Properties", [])
        if not props_list:
            raise PubChemNotFoundError(f"No property records returned by PubChem for '{cleaned}'.")

        record = props_list[0]
        cid = int(record["CID"])
        smiles = (
            record.get("IsomericSMILES")
            or record.get("CanonicalSMILES")
            or record.get("ConnectivitySMILES")
            or ""
        )
        canonical_smiles = record.get("CanonicalSMILES") or record.get("ConnectivitySMILES") or smiles

        # Retrieve 3D SDF if available, falling back to 2D SDF
        sdf_text = None
        sdf_dimension = None
        try:
            sdf_resp = self._get(f"compound/cid/{cid}/SDF?record_type=3d")
            sdf_text = sdf_resp.text
            sdf_dimension = "3D"
        except PubChemError:
            try:
                sdf_resp = self._get(f"compound/cid/{cid}/SDF?record_type=2d")
                sdf_text = sdf_resp.text
                sdf_dimension = "2D"
            except PubChemError:
                sdf_text = None
                sdf_dimension = None

        return {
            "cid": cid,
            "name": record.get("Title") or cleaned,
            "iupac_name": record.get("IUPACName"),
            "molecular_formula": record.get("MolecularFormula"),
            "smiles": smiles,
            "canonical_smiles": canonical_smiles,
            "inchikey": record.get("InChIKey"),
            "sdf_text": sdf_text,
            "sdf_dimension": sdf_dimension,
            "pubchem_properties": {
                "molecular_weight": _to_float(record.get("MolecularWeight")),
                "xlogp": _to_float(record.get("XLogP")),
                "tpsa": _to_float(record.get("TPSA")),
                "hbd": _to_int(record.get("HBondDonorCount")),
                "hba": _to_int(record.get("HBondAcceptorCount")),
                "rotatable_bonds": _to_int(record.get("RotatableBondCount")),
                "formal_charge": _to_int(record.get("Charge")),
                "heavy_atom_count": _to_int(record.get("HeavyAtomCount")),
                "complexity": _to_float(record.get("Complexity")),
            },
            "source_url": f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}",
        }


def _to_float(val: Any) -> float | None:
    try:
        return float(val) if val is not None else None
    except (TypeError, ValueError):
        return None


def _to_int(val: Any) -> int | None:
    try:
        return int(val) if val is not None else None
    except (TypeError, ValueError):
        return None
