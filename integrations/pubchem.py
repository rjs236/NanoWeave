"""PubChem PUG REST API integration adapter for NanoWeave."""

from __future__ import annotations

import copy
import time
from typing import Any
from urllib.parse import quote

import requests

from config import Config


class PubChemError(Exception):
    """Base error for PubChem PUG REST interactions."""

    def __init__(self, message: str, status_code: int = 502) -> None:
        super().__init__(message)
        self.status_code = status_code


class PubChemNotFoundError(PubChemError):
    """Raised when a compound cannot be resolved in PubChem."""

    def __init__(self, message: str) -> None:
        super().__init__(message, status_code=404)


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
    RETRYABLE_STATUS_CODES = {429, 500, 502, 503, 504}
    CACHE_TTL_SECONDS = 3600
    _cache: dict[str, tuple[float, dict[str, Any]]] = {}

    def __init__(self, base_url: str | None = None, timeout: int | None = None, max_retries: int = 3) -> None:
        self.base_url = (base_url or Config.PUBCHEM_BASE_URL).rstrip("/")
        self.timeout = timeout or Config.PUBCHEM_TIMEOUT_SEC
        self.max_retries = max_retries
        self.headers = {"User-Agent": f"NanoWeave/{Config.APP_VERSION} (Computational-Nanomedicine-Workbench)"}

    def _get(self, path: str, retries: int | None = None) -> requests.Response:
        url = f"{self.base_url}/{path.lstrip('/')}"
        attempts = (self.max_retries if retries is None else retries) + 1
        last_exc: Exception | None = None

        for attempt in range(attempts):
            try:
                resp = requests.get(url, headers=self.headers, timeout=self.timeout)
            except requests.RequestException as exc:
                last_exc = exc
                if attempt < attempts - 1:
                    time.sleep(1.0 * (2**attempt))
                    continue
                raise PubChemError(f"Network error contacting PubChem PUG REST API: {exc}", status_code=502) from exc

            if resp.status_code == 404:
                raise PubChemNotFoundError("Compound not found in PubChem.")

            if resp.status_code in self.RETRYABLE_STATUS_CODES:
                if attempt < attempts - 1:
                    retry_after = resp.headers.get("Retry-After")
                    try:
                        delay = min(6.0, max(1.0, float(retry_after))) if retry_after else 1.2 * (attempt + 1)
                    except ValueError:
                        delay = 1.2 * (attempt + 1)
                    time.sleep(delay)
                    continue
                raise PubChemError(
                    f"PubChem PUG REST API is temporarily busy (HTTP {resp.status_code}). "
                    "Please retry in a few seconds or load the compound via SMILES/SDF upload.",
                    status_code=503 if resp.status_code == 503 else 502,
                )

            if resp.status_code >= 400:
                raise PubChemError(
                    f"PubChem PUG REST API returned HTTP {resp.status_code}: {resp.text[:240]}",
                    status_code=502,
                )
            return resp

        raise PubChemError(f"Failed to contact PubChem PUG REST API: {last_exc}", status_code=502)

    def fetch_compound(self, query: str | int) -> dict[str, Any]:
        """Resolve a drug name or PubChem CID and fetch properties + 3D SDF (with TTL cache)."""
        cleaned = str(query).strip()
        if not cleaned:
            raise ValueError("Search query cannot be empty.")

        cache_key = f"{self.base_url}:{cleaned.lower()}"
        cached = self._cache.get(cache_key)
        if cached and (time.time() - cached[0]) < self.CACHE_TTL_SECONDS:
            return copy.deepcopy(cached[1])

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

        # Retrieve 3D SDF if available; if unavailable or busy and SMILES is present,
        # RDKit ETKDGv3 generates 3D coordinates directly during molecular preparation.
        sdf_text = None
        sdf_dimension = None
        try:
            time.sleep(0.25)  # Respect PubChem 5 req/sec rate limit
            sdf_resp = self._get(f"compound/cid/{cid}/SDF?record_type=3d", retries=1)
            sdf_text = sdf_resp.text
            sdf_dimension = "3D"
        except PubChemError:
            if not smiles:
                try:
                    sdf_resp = self._get(f"compound/cid/{cid}/SDF?record_type=2d", retries=1)
                    sdf_text = sdf_resp.text
                    sdf_dimension = "2D"
                except PubChemError:
                    sdf_text = None
                    sdf_dimension = None

        result = {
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
        self._cache[cache_key] = (time.time(), copy.deepcopy(result))
        return result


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
