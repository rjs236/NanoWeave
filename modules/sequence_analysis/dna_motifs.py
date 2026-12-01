"""DNA sequence motif analysis for drug intercalation and minor-groove binding sites."""

from __future__ import annotations

import re
from typing import Any


_COMPLEMENT = {"A": "T", "T": "A", "G": "C", "C": "G"}


def analyze_dna_binding_motifs(sequence: str, window_size: int = 4) -> dict[str, Any]:
    """Identify CpG/GpC intercalation steps, AT minor-groove tracts, palindromes, and GC profile."""
    seq = sequence.strip().upper()
    n = len(seq)

    cg_positions = [m.start() + 1 for m in re.finditer(r"(?=CG)", seq)]
    gc_positions = [m.start() + 1 for m in re.finditer(r"(?=GC)", seq)]
    at_tracts = [
        {"start": m.start() + 1, "end": m.end(), "length": m.end() - m.start(), "motif": m.group(0)}
        for m in re.finditer(r"[AT]{4,}", seq)
    ]

    # Preferred anthracycline (e.g. Doxorubicin) trinucleotide intercalation contexts
    anthracycline_contexts = []
    for ctx in ("TCG", "ACG", "CGA", "CGT", "GCA", "GCC"):
        for m in re.finditer(rf"(?={ctx})", seq):
            anthracycline_contexts.append({"position": m.start() + 1, "motif": ctx})

    # Check if full sequence is self-complementary (palindromic duplex)
    rev_comp = "".join(_COMPLEMENT[b] for b in reversed(seq))
    is_palindromic_duplex = seq == rev_comp

    # Sliding-window GC profile for 2D Plotly visualization
    w = max(2, min(window_size, n))
    gc_profile = []
    for i in range(0, n - w + 1):
        sub = seq[i : i + w]
        gc_pct = round(((sub.count("G") + sub.count("C")) / w) * 100.0, 1)
        gc_profile.append({"position": i + 1, "window_end": i + w, "window_seq": sub, "gc_pct": gc_pct})

    total_dinucleotides = max(1, n - 1)
    cg_gc_density = round(((len(cg_positions) + len(gc_positions)) / total_dinucleotides) * 100.0, 2)

    return {
        "cpg_positions": cg_positions,
        "gpc_positions": gc_positions,
        "cpg_count": len(cg_positions),
        "gpc_count": len(gc_positions),
        "intercalation_step_density_pct": cg_gc_density,
        "anthracycline_preferred_contexts": anthracycline_contexts,
        "at_minor_groove_tracts": at_tracts,
        "at_tract_count": len(at_tracts),
        "is_palindromic_duplex": is_palindromic_duplex,
        "gc_sliding_profile": gc_profile,
        "value_type": "calculated",
    }
