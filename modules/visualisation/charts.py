"""2D Plotly chart payload builders and 3D molecular data formatting."""

from __future__ import annotations

from typing import Any

from database.models import Drug, EvaluationResult, Nanocarrier


def build_dna_profile_chart(nanocarrier: Nanocarrier) -> dict[str, Any] | None:
    """Build Plotly sliding-window GC% profile chart data for a DNA nanocarrier."""
    props = nanocarrier.computed_properties_json or {}
    motifs = props.get("binding_motifs")
    if not motifs or not motifs.get("gc_sliding_profile"):
        return None

    profile = motifs["gc_sliding_profile"]
    x_pos = [p["position"] for p in profile]
    y_gc = [p["gc_pct"] for p in profile]
    hover = [f"Pos {p['position']}-{p['window_end']} ({p['window_seq']}): {p['gc_pct']}% GC" for p in profile]

    traces: list[dict[str, Any]] = [
        {
            "x": x_pos,
            "y": y_gc,
            "text": hover,
            "type": "scatter",
            "mode": "lines+markers",
            "name": "Sliding GC%",
            "line": {"color": "#0d6efd", "width": 2.5},
            "marker": {"size": 6, "color": "#008080"},
        }
    ]

    cpg = motifs.get("cpg_positions", [])
    if cpg:
        traces.append(
            {
                "x": cpg,
                "y": [103] * len(cpg),
                "type": "scatter",
                "mode": "markers",
                "name": "5'-CG-3' Intercalation Site",
                "marker": {"symbol": "triangle-down", "size": 11, "color": "#dc3545"},
            }
        )

    return {
        "data": traces,
        "layout": {
            "title": f"Sequence GC% Profile & Intercalation Sites — {nanocarrier.name}",
            "xaxis": {"title": "Nucleotide Position (5' → 3')"},
            "yaxis": {"title": "GC Content (%)", "range": [0, 112]},
            "template": "plotly_white",
            "margin": {"t": 48, "r": 24, "b": 48, "l": 56},
        },
    }


def build_drug_descriptor_chart(drug: Drug) -> dict[str, Any] | None:
    """Build Plotly bar chart of key RDKit physicochemical descriptors for a drug."""
    props = (drug.properties_json or {}).get("rdkit", {})
    if not props:
        return None

    labels = ["MW (×0.1 Da)", "cLogP (×10)", "TPSA (Å²)", "HBD (×10)", "HBA (×10)", "Aromatic Rings (×10)"]
    values = [
        round((props.get("molecular_weight") or 0) * 0.1, 2),
        round((props.get("clogp") or 0) * 10.0, 2),
        round(props.get("tpsa") or 0, 2),
        (props.get("hbd") or 0) * 10,
        (props.get("hba") or 0) * 10,
        (props.get("aromatic_rings") or 0) * 10,
    ]
    raw_text = [
        f"{props.get('molecular_weight')} Da",
        f"{props.get('clogp')}",
        f"{props.get('tpsa')} Å²",
        f"{props.get('hbd')}",
        f"{props.get('hba')}",
        f"{props.get('aromatic_rings')}",
    ]

    return {
        "data": [
            {
                "x": labels,
                "y": values,
                "text": raw_text,
                "textposition": "auto",
                "type": "bar",
                "marker": {"color": ["#0a2540", "#008080", "#0ea5e9", "#14b8a6", "#1e3a8a", "#0284c7"]},
            }
        ],
        "layout": {
            "title": f"Physicochemical Profile (RDKit Calculated) — {drug.name}",
            "yaxis": {"title": "Scaled Descriptor Magnitude"},
            "template": "plotly_white",
            "margin": {"t": 48, "r": 24, "b": 64, "l": 56},
        },
    }


def build_candidate_comparison_chart(evaluations: list[EvaluationResult], nanocarriers: list[Nanocarrier]) -> dict[str, Any] | None:
    """Build Plotly grouped comparison chart ONLY for comparable DNA candidates."""
    dna_ncs = [nc for nc in nanocarriers if nc.category == "dna_nanostructure"]
    if len(dna_ncs) < 2:
        return None

    names = [nc.name for nc in dna_ncs]
    gcs = [(nc.computed_properties_json or {}).get("sequence_metrics", {}).get("gc_content_pct", 0) for nc in dna_ncs]
    tms = [(nc.computed_properties_json or {}).get("sequence_metrics", {}).get("tm_nearest_neighbor_c", 0) for nc in dna_ncs]
    cpgs = [(nc.computed_properties_json or {}).get("binding_motifs", {}).get("intercalation_step_density_pct", 0) for nc in dna_ncs]

    return {
        "data": [
            {"x": names, "y": gcs, "name": "GC Content (%)", "type": "bar", "marker": {"color": "#0a2540"}},
            {"x": names, "y": tms, "name": "Tm NN (°C)", "type": "bar", "marker": {"color": "#008080"}},
            {"x": names, "y": cpgs, "name": "CpG/GpC Density (%)", "type": "bar", "marker": {"color": "#0ea5e9"}},
        ],
        "layout": {
            "barmode": "group",
            "title": "Comparable DNA Nanocarrier Metrics (Calculated)",
            "yaxis": {"title": "Metric Value (% or °C)"},
            "template": "plotly_white",
            "margin": {"t": 48, "r": 24, "b": 48, "l": 56},
        },
    }
