"""Automated PDF (ReportLab) and CSV research report generation for NanoWeave."""

from __future__ import annotations

import csv
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from reportlab.graphics.charts.barcharts import VerticalBarChart
from reportlab.graphics.shapes import Drawing, String
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import cm
from reportlab.platypus import Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

from config import Config
from database.models import AnalysisJob, AnalysisResult, Drug, EvaluationResult, Nanocarrier, Project


NAVY = colors.HexColor("#0A2540")
TEAL = colors.HexColor("#008080")
LIGHT_BG = colors.HexColor("#F1F5F9")
BORDER_GRAY = colors.HexColor("#CBD5E1")


def generate_pdf_report(
    project: Project,
    nanocarriers: list[Nanocarrier],
    drugs: list[Drug],
    jobs: list[AnalysisJob],
    results: list[AnalysisResult],
    evaluations: list[EvaluationResult],
) -> Path:
    """Generate a comprehensive, reproducible scientific PDF report via ReportLab."""
    Config.ensure_directories()
    timestamp = datetime.now(timezone.utc).strftime("%Y%m%d_%H%M%S")
    filename = f"NanoWeave_Report_Project_{project.id}_{timestamp}.pdf"
    out_path = Config.REPORTS_FOLDER / filename

    doc = SimpleDocTemplate(
        str(out_path),
        pagesize=A4,
        leftMargin=1.8 * cm,
        rightMargin=1.8 * cm,
        topMargin=1.8 * cm,
        bottomMargin=1.8 * cm,
        title=f"NanoWeave Research Report — {project.name}",
    )

    styles = getSampleStyleSheet()
    h1 = ParagraphStyle("NW_H1", parent=styles["Heading1"], textColor=NAVY, fontSize=18, spaceAfter=8)
    h2 = ParagraphStyle("NW_H2", parent=styles["Heading2"], textColor=TEAL, fontSize=13, spaceBefore=12, spaceAfter=6)
    body = ParagraphStyle("NW_Body", parent=styles["BodyText"], fontSize=9.5, leading=13.5, spaceAfter=5)
    small = ParagraphStyle("NW_Small", parent=styles["BodyText"], fontSize=8.5, leading=11.5, textColor=colors.HexColor("#475569"))

    story: list[Any] = []

    # 1. Title & Project Info
    story.append(Paragraph("NanoWeave Automated Nanocarrier Research Report", h1))
    story.append(
        Paragraph(
            f"<b>Project:</b> {_esc(project.name)} (ID #{project.id}) &nbsp;|&nbsp; "
            f"<b>Category:</b> {_esc(project.nanocarrier_category)} &nbsp;|&nbsp; "
            f"<b>Generated (UTC):</b> {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M:%S')}",
            small,
        )
    )
    if project.description:
        story.append(Paragraph(f"<b>Description:</b> {_esc(project.description)}", body))
    if project.objective:
        story.append(Paragraph(f"<b>Research Objective:</b> {_esc(project.objective)}", body))
    story.append(Spacer(1, 8))

    # 2. Nanocarrier Design & Structural Properties
    story.append(Paragraph("1. Selected & Designed Nanocarriers", h2))
    if not nanocarriers:
        story.append(Paragraph("No nanocarrier candidates recorded in this project.", body))
    else:
        for nc in nanocarriers:
            story.append(Paragraph(f"<b>Candidate:</b> {_esc(nc.name)} ({_esc(nc.category)}, mode: {_esc(nc.design_mode)})", body))
            if nc.sequence_raw:
                story.append(Paragraph(f"<b>Sequence (5'→3'):</b> <font name='Courier' size='8'>{_esc(nc.sequence_raw)}</font>", body))
            rows = [["Parameter / Property", "Value", "Classification"]]
            props = nc.computed_properties_json or {}
            if nc.category == "dna_nanostructure" and props.get("sequence_metrics"):
                sm = props["sequence_metrics"]
                bm = props.get("binding_motifs", {})
                rows.extend([
                    ["Sequence Length", f"{sm.get('length_nt')} nt", "Calculated (Biopython)"],
                    ["GC Content", f"{sm.get('gc_content_pct')} %", "Calculated (Biopython)"],
                    ["dsDNA Molecular Weight", f"{sm.get('molecular_weight_ds_da')} Da", "Calculated (Biopython)"],
                    ["Tm (SantaLucia NN)", f"{sm.get('tm_nearest_neighbor_c')} °C", "Calculated (Biopython)"],
                    ["CpG/GpC Intercalation Density", f"{bm.get('intercalation_step_density_pct')} %", "Calculated (Motif Scan)"],
                ])
            else:
                for k, v in props.items():
                    if isinstance(v, (str, int, float, bool)):
                        rows.append([str(k), str(v), str(props.get("value_type", "calculated")).title()])
            story.append(_styled_table(rows, [6.5 * cm, 6.0 * cm, 4.5 * cm]))
            story.append(Spacer(1, 6))

    # 3. Drug Selection & Preparation
    story.append(Paragraph("2. Drug Selection & Molecular Preparation", h2))
    if not drugs:
        story.append(Paragraph("No drug molecules assigned to this project.", body))
    else:
        for d in drugs:
            rd = (d.properties_json or {}).get("rdkit", {})
            story.append(
                Paragraph(
                    f"<b>Drug:</b> {_esc(d.name)} | <b>PubChem CID:</b> {d.pubchem_cid or 'Custom Upload'} | "
                    f"<b>Formula:</b> {_esc(d.molecular_formula or 'N/A')} | <b>Prep Status:</b> {_esc(d.preparation_status)}",
                    body,
                )
            )
            if d.canonical_smiles:
                story.append(Paragraph(f"<b>Canonical SMILES:</b> <font name='Courier' size='7.5'>{_esc(d.canonical_smiles)}</font>", body))
            if rd:
                drows = [
                    ["Descriptor", "Value", "Method"],
                    ["Molecular Weight", f"{rd.get('molecular_weight')} Da", "Calculated (RDKit)"],
                    ["cLogP (Wildman-Crippen)", f"{rd.get('clogp')}", "Calculated (RDKit)"],
                    ["TPSA", f"{rd.get('tpsa')} Å²", "Calculated (RDKit)"],
                    ["HBD / HBA", f"{rd.get('hbd')} / {rd.get('hba')}", "Calculated (RDKit)"],
                    ["Aromatic Rings / QED", f"{rd.get('aromatic_rings')} / {rd.get('qed')}", "Calculated (RDKit)"],
                ]
                story.append(_styled_table(drows, [6.5 * cm, 6.0 * cm, 4.5 * cm]))
                story.append(Spacer(1, 6))

    # 4. Computational Methods, Versions & Results
    story.append(Paragraph("3. Computational Workflows & Analysis Results", h2))
    if not results:
        story.append(Paragraph("No interaction analysis results recorded yet.", body))
    else:
        rrows = [["Method", "Tool & Version", "Status / Type", "Key Output Summary"]]
        for r in results:
            summary_parts = []
            for k, v in (r.metrics_json or {}).items():
                if k in {"modes", "setup_instructions", "prepared_receptor_pdbqt", "prepared_ligand_pdbqt"}:
                    continue
                if isinstance(v, (str, int, float, bool)):
                    summary_parts.append(f"{k}: {v}")
            summary_str = "; ".join(summary_parts[:5]) or "See structured JSON"
            rrows.append([
                Paragraph(_esc(r.method_name), small),
                Paragraph(_esc(f"{r.tool_name} ({r.tool_version})"), small),
                Paragraph(_esc(f"{r.compatibility_status} / {r.value_type}"), small),
                Paragraph(_esc(summary_str[:220]), small),
            ])
        story.append(_styled_table(rrows, [4.2 * cm, 3.8 * cm, 3.0 * cm, 6.0 * cm]))
        story.append(Spacer(1, 8))

    # 5. Embedded Vector Chart (when >=2 DNA candidates exist)
    dna_ncs = [nc for nc in nanocarriers if nc.category == "dna_nanostructure" and (nc.computed_properties_json or {}).get("sequence_metrics")]
    if len(dna_ncs) >= 2:
        story.append(Paragraph("4. Candidate Comparison Chart (Calculated DNA Metrics)", h2))
        story.append(_build_dna_comparison_drawing(dna_ncs))
        story.append(Spacer(1, 8))

    # 6. Evaluation & Comparative Assessment
    story.append(Paragraph("5. Evaluation, Strengths, and Scientific Limitations", h2))
    if not evaluations:
        story.append(Paragraph("Evaluation has not yet been generated.", body))
    else:
        for ev in evaluations:
            rank_txt = f"Rank #{ev.comparative_rank}" if ev.comparative_rank else "Not Ranked"
            story.append(Paragraph(f"<b>Candidate ID #{ev.nanocarrier_id} ({rank_txt}):</b> {_esc(ev.ranking_justification)}", body))
            for s in ev.strengths_json or []:
                story.append(Paragraph(f"• <b>Strength:</b> {_esc(s)}", small))
            for lim in ev.limitations_json or []:
                story.append(Paragraph(f"• <b>Limitation:</b> {_esc(lim)}", small))
            for miss in ev.missing_analyses_json or []:
                story.append(Paragraph(f"• <b>Missing / Unsupported:</b> {_esc(miss)}", small))
            story.append(Spacer(1, 4))

    # 7. Scientific Conclusion & Reproducibility Notice
    story.append(Paragraph("6. Conclusion & Scientific Disclaimers", h2))
    story.append(
        Paragraph(
            "All values in this report explicitly distinguish deterministic calculations (Biopython, RDKit, OpenMM) "
            "from predictive models and unavailable external tools. In silico docking scores or structural compatibility "
            "indices do not prove experimental drug encapsulation efficiency, controlled release kinetics, colloidal "
            "stability, or therapeutic efficacy. Wet-lab validation (DLS, UV-Vis/HPLC loading, dialysis release, and "
            "cytotoxicity assays) remains mandatory.",
            body,
        )
    )

    doc.build(story)
    return out_path


def generate_csv_report(
    project: Project,
    nanocarriers: list[Nanocarrier],
    drugs: list[Drug],
    results: list[AnalysisResult],
) -> Path:
    """Export all computed properties and analysis metrics to a flat CSV file."""
    Config.ensure_directories()
    timestamp = datetime.now(timezone.utc).strftime("%Y%m%d_%H%M%S")
    filename = f"NanoWeave_Data_Project_{project.id}_{timestamp}.csv"
    out_path = Config.REPORTS_FOLDER / filename

    with out_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow([
            "project_id",
            "project_name",
            "entity_type",
            "entity_name",
            "category",
            "method_or_source",
            "metric_name",
            "metric_value",
            "value_type",
            "compatibility_status",
            "tool_version",
            "limitations",
        ])

        for nc in nanocarriers:
            props = nc.computed_properties_json or {}
            if nc.category == "dna_nanostructure" and props.get("sequence_metrics"):
                for k, v in props["sequence_metrics"].items():
                    if isinstance(v, (str, int, float, bool)):
                        writer.writerow([
                            project.id, project.name, "nanocarrier", nc.name, nc.category,
                            "Biopython Sequence Analysis", k, v, "calculated", "supported",
                            props["sequence_metrics"].get("tool_version", ""), "",
                        ])
            else:
                for k, v in props.items():
                    if isinstance(v, (str, int, float, bool)):
                        writer.writerow([
                            project.id, project.name, "nanocarrier", nc.name, nc.category,
                            "Carrier Formulation Model", k, v, props.get("value_type", "calculated"), "supported",
                            str(nc.software_versions_json or ""), props.get("note", ""),
                        ])

        for d in drugs:
            rd = (d.properties_json or {}).get("rdkit", {})
            for k, v in rd.items():
                writer.writerow([
                    project.id, project.name, "drug", d.name, "small_molecule",
                    "RDKit Descriptors", k, v, "calculated", "supported",
                    (d.properties_json or {}).get("tool", ""), "",
                ])

        for r in results:
            for k, v in (r.metrics_json or {}).items():
                if isinstance(v, (str, int, float, bool)):
                    writer.writerow([
                        project.id, project.name, "analysis_result", f"Carrier#{r.nanocarrier_id}/Drug#{r.drug_id}",
                        project.nanocarrier_category, r.method_name, k, v, r.value_type,
                        r.compatibility_status, f"{r.tool_name} {r.tool_version}", r.limitations_text,
                    ])

    return out_path


def _styled_table(rows: list[list[Any]], col_widths: list[float]) -> Table:
    tbl = Table(rows, colWidths=col_widths, repeatRows=1)
    tbl.setStyle(
        TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), NAVY),
            ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
            ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
            ("FONTSIZE", (0, 0), (-1, -1), 8.5),
            ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, LIGHT_BG]),
            ("GRID", (0, 0), (-1, -1), 0.5, BORDER_GRAY),
            ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ("TOPPADDING", (0, 0), (-1, -1), 5),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
        ])
    )
    return tbl


def _build_dna_comparison_drawing(dna_ncs: list[Nanocarrier]) -> Drawing:
    drawing = Drawing(460, 180)
    drawing.add(String(10, 165, "GC% and Tm (°C) Comparison Across DNA Candidates", fontSize=10, fillColor=NAVY))

    chart = VerticalBarChart()
    chart.x = 45
    chart.y = 30
    chart.height = 120
    chart.width = 390
    gcs = [float((nc.computed_properties_json or {}).get("sequence_metrics", {}).get("gc_content_pct") or 0) for nc in dna_ncs]
    tms = [float((nc.computed_properties_json or {}).get("sequence_metrics", {}).get("tm_nearest_neighbor_c") or 0) for nc in dna_ncs]
    chart.data = [gcs, tms]
    chart.categoryAxis.categoryNames = [nc.name[:16] for nc in dna_ncs]
    chart.valueAxis.valueMin = 0
    chart.valueAxis.valueMax = max(100, int(max(gcs + tms)) + 10)
    chart.bars[0].fillColor = NAVY
    chart.bars[1].fillColor = TEAL
    drawing.add(chart)
    return drawing


def _esc(val: Any) -> str:
    text = str(val or "")
    return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
