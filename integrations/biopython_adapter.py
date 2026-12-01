"""Biopython adapter for DNA sequence validation, thermodynamics, FASTA parsing, and PDB inspection."""

from __future__ import annotations

import io
from typing import Any

import Bio
import gemmi
from Bio import SeqIO
from Bio.PDB import MMCIFParser, PDBParser
from Bio.Seq import Seq
from Bio.SeqUtils import MeltingTemp as mt
from Bio.SeqUtils import gc_fraction, molecular_weight


CANONICAL_DNA_BASES = {"A", "T", "G", "C"}


def get_version() -> str:
    """Return installed Biopython version."""
    return getattr(Bio, "__version__", "unknown")


def parse_fasta_text(fasta_text: str) -> list[dict[str, str]]:
    """Parse FASTA-formatted text into a list of header/sequence records."""
    text = (fasta_text or "").strip()
    if not text:
        raise ValueError("FASTA input is empty.")
    if not text.startswith(">"):
        # Treat plain sequence text as a single unnamed record
        cleaned = "".join(text.split()).upper()
        return [{"header": "Manual_DNA_Sequence", "sequence": cleaned}]

    records: list[dict[str, str]] = []
    handle = io.StringIO(text)
    for rec in SeqIO.parse(handle, "fasta"):
        seq_str = str(rec.seq).strip().upper()
        if seq_str:
            records.append({"header": rec.description or rec.id, "sequence": seq_str})

    if not records:
        raise ValueError("No valid sequences found in the provided FASTA input.")
    return records


def validate_dna_sequence(raw_sequence: str) -> dict[str, Any]:
    """Validate a DNA sequence and return normalized string plus diagnostics."""
    if not raw_sequence or not raw_sequence.strip():
        raise ValueError("DNA sequence cannot be empty.")

    lines = [line.strip() for line in raw_sequence.strip().splitlines() if not line.strip().startswith(">")]
    cleaned = "".join("".join(lines).split()).upper()
    if not cleaned:
        raise ValueError("No nucleotide characters found after stripping FASTA headers.")

    invalid_chars = sorted(set(cleaned) - CANONICAL_DNA_BASES)
    if invalid_chars:
        raise ValueError(
            f"Unsupported nucleotide character(s): {', '.join(invalid_chars)}. "
            "NanoWeave DNA thermodynamics and 3D duplex builder require canonical bases A, T, G, C."
        )

    if len(cleaned) < 4:
        raise ValueError("DNA sequence must be at least 4 nucleotides long for nearest-neighbor analysis.")

    return {
        "sequence": cleaned,
        "length": len(cleaned),
        "valid": True,
    }


def analyze_dna_sequence(
    raw_sequence: str,
    na_mm: float = 50.0,
    oligo_um: float = 0.25,
    double_stranded: bool = True,
) -> dict[str, Any]:
    """Compute validated Biopython sequence properties and thermodynamic Tm values."""
    validated = validate_dna_sequence(raw_sequence)
    seq_str = validated["sequence"]
    seq_obj = Seq(seq_str)

    if na_mm <= 0:
        raise ValueError("Sodium ion concentration [Na+] must be greater than 0 mM.")
    if oligo_um <= 0:
        raise ValueError("Oligonucleotide concentration must be greater than 0 uM.")

    gc_pct = round(gc_fraction(seq_obj) * 100.0, 2)
    at_pct = round(100.0 - gc_pct, 2)
    complement_str = str(seq_obj.complement())
    rev_complement_str = str(seq_obj.reverse_complement())

    # Biopython molecular_weight calculates 5'-monophosphate / internal phosphodiester residue mass
    mw_ss = round(float(molecular_weight(seq_obj, seq_type="DNA", double_stranded=False)), 2)
    mw_ds = round(float(molecular_weight(seq_obj, seq_type="DNA", double_stranded=True)), 2)

    # Nearest-Neighbor Tm using SantaLucia (1998) unified thermodynamic table (DNA_NN3)
    # Biopython dnac1/dnac2 are in nM; 1 uM = 1000 nM
    dnac_nm = oligo_um * 1000.0
    tm_nn = round(
        float(
            mt.Tm_NN(
                seq_obj,
                nn_table=mt.DNA_NN3,
                Na=na_mm,
                dnac1=dnac_nm / 2.0 if double_stranded else dnac_nm,
                dnac2=dnac_nm / 2.0 if double_stranded else 0.0,
                saltcorr=5,
            )
        ),
        2,
    )
    tm_gc = round(float(mt.Tm_GC(seq_obj, Na=na_mm)), 2)
    tm_wallace = round(float(mt.Tm_Wallace(seq_obj)), 2) if len(seq_str) <= 25 else None

    counts = {base: seq_str.count(base) for base in ("A", "T", "G", "C")}

    return {
        "sequence": seq_str,
        "complement": complement_str,
        "reverse_complement": rev_complement_str,
        "length_nt": len(seq_str),
        "double_stranded": double_stranded,
        "base_counts": counts,
        "gc_content_pct": gc_pct,
        "at_content_pct": at_pct,
        "molecular_weight_ss_da": mw_ss,
        "molecular_weight_ds_da": mw_ds,
        "tm_nearest_neighbor_c": tm_nn,
        "tm_gc_empirical_c": tm_gc,
        "tm_wallace_c": tm_wallace,
        "tm_method": "Biopython Tm_NN (SantaLucia 1998 DNA_NN3, Owczarzy saltcorr=5)",
        "conditions": {"na_mm": na_mm, "oligo_um": oligo_um},
        "value_type": "calculated",
        "tool": "Biopython",
        "tool_version": get_version(),
    }


def inspect_structure_file(file_path: str, file_format: str) -> dict[str, Any]:
    """Parse and inspect an uploaded PDB or mmCIF structure file using Biopython/gemmi."""
    fmt = file_format.lower().lstrip(".")
    if fmt == "pdb":
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure("uploaded", file_path)
    elif fmt in {"cif", "mmcif"}:
        parser = MMCIFParser(QUIET=True)
        structure = parser.get_structure("uploaded", file_path)
    else:
        raise ValueError(f"Biopython structure inspector only supports PDB/mmCIF, got '{file_format}'.")

    chains = []
    residue_count = 0
    atom_count = 0
    nucleic_residues = 0
    nucleic_names = {"DA", "DT", "DG", "DC", "DU", "A", "T", "G", "C", "U", "ADE", "THY", "GUA", "CYT"}

    coords = []
    for model in structure:
        for chain in model:
            chains.append(chain.id)
            for res in chain:
                residue_count += 1
                if res.get_resname().strip().upper() in nucleic_names:
                    nucleic_residues += 1
                for atom in res:
                    atom_count += 1
                    coords.append(atom.get_coord())
        break  # Inspect first model

    if atom_count == 0:
        raise ValueError("Uploaded structure file contains zero atoms.")

    xs = [float(c[0]) for c in coords]
    ys = [float(c[1]) for c in coords]
    zs = [float(c[2]) for c in coords]

    return {
        "chains": chains,
        "chain_count": len(chains),
        "residue_count": residue_count,
        "nucleic_residue_count": nucleic_residues,
        "atom_count": atom_count,
        "bounding_box_angstrom": {
            "min": [round(min(xs), 2), round(min(ys), 2), round(min(zs), 2)],
            "max": [round(max(xs), 2), round(max(ys), 2), round(max(zs), 2)],
            "center": [
                round((min(xs) + max(xs)) / 2.0, 2),
                round((min(ys) + max(ys)) / 2.0, 2),
                round((min(zs) + max(zs)) / 2.0, 2),
            ],
        },
        "gemmi_version": getattr(gemmi, "__version__", "unknown"),
        "biopython_version": get_version(),
    }
