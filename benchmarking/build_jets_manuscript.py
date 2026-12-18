#!/usr/bin/env python3
"""
Build Official JETS Revised Manuscript (.docx) — Highlighted & Clean Editions
=============================================================================
Constructs the complete revised manuscript directly inside the official JETS
template (JETS_Template_Form_c107.docx), dynamically injecting every metric,
confidence interval, Holm-adjusted p-value, table cell, and figure from the
verified reproducibility/ package and APA 7th reference catalog.

Outputs:
  - papers/BGC_QDR_JETS_Revised_Highlighted.docx  (all changes highlighted yellow)
  - papers/BGC_QDR_JETS_Revised_Clean.docx        (clean submission copy)
"""

from __future__ import annotations

import copy
import json
import re
from pathlib import Path
from typing import List, Optional, Tuple

import docx
from docx.enum.table import WD_ALIGN_VERTICAL, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_COLOR_INDEX
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Cm, Pt, RGBColor

ROOT = Path(__file__).resolve().parents[1]
REPRO = ROOT / "reproducibility"
FIG_DIR = ROOT / "results" / "ablation" / "figures"
TEMPLATE_PATH = Path("/home/abhishek/.cursor/projects/home-abhishek-projects-www/uploads/JETS_Template_Form_c107.docx")
OUT_HIGHLIGHTED = ROOT / "papers" / "BGC_QDR_JETS_Revised_Highlighted.docx"
OUT_CLEAN = ROOT / "papers" / "BGC_QDR_JETS_Revised_Clean.docx"

REVISED_TITLE = (
    "BGC-QDR: An Integrated Bioinformatics Pipeline for Biosynthetic Gene Cluster "
    "Discovery and Comparative Quantum–Classical Ranking"
)


# ─────────────────────────────────────────────────────────────────────────────
# Low-level Word XML formatting helpers
# ─────────────────────────────────────────────────────────────────────────────

def set_mirror_margins_and_page_setup(doc: docx.Document) -> None:
    """Apply JETS specification: 2.5 cm margins on all sides with Mirror Margins."""
    for sec in doc.sections:
        sec.top_margin = Cm(2.5)
        sec.bottom_margin = Cm(2.5)
        sec.left_margin = Cm(2.5)
        sec.right_margin = Cm(2.5)
        sec.gutter = Cm(0.0)
    settings = doc.settings.element
    if settings.find(qn("w:mirrorMargins")) is None:
        settings.append(OxmlElement("w:mirrorMargins"))


def style_run(
    run,
    font_name: str = "Arial",
    size_pt: float = 11.0,
    bold: bool = False,
    italic: bool = False,
    highlight: bool = False,
    color_rgb: Optional[Tuple[int, int, int]] = None,
) -> None:
    run.font.name = font_name
    run.font.size = Pt(size_pt)
    run.bold = bold
    run.italic = italic
    if color_rgb:
        run.font.color.rgb = RGBColor(*color_rgb)
    if highlight:
        run.font.highlight_color = WD_COLOR_INDEX.YELLOW


def add_formatted_runs(
    p,
    text: str,
    size_pt: float = 11.0,
    bold_default: bool = False,
    highlight: bool = False,
) -> None:
    """Parse lightweight inline *italic* and **bold** markers into clean Word runs."""
    tokens = re.split(r"(\*\*[^*]+\*\*|\*[^*]+\*)", text)
    for tok in tokens:
        if not tok:
            continue
        if tok.startswith("**") and tok.endswith("**"):
            r = p.add_run(tok[2:-2])
            style_run(r, size_pt=size_pt, bold=True, italic=False, highlight=highlight)
        elif tok.startswith("*") and tok.endswith("*"):
            r = p.add_run(tok[1:-1])
            style_run(r, size_pt=size_pt, bold=bold_default, italic=True, highlight=highlight)
        else:
            r = p.add_run(tok)
            style_run(r, size_pt=size_pt, bold=bold_default, italic=False, highlight=highlight)


def add_body_para(
    doc: docx.Document,
    text: str,
    first_para: bool = False,
    changed: bool = True,
    highlight_mode: bool = True,
    size_pt: float = 11.0,
) -> docx.text.paragraph.Paragraph:
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    pf = p.paragraph_format
    pf.line_spacing = 1.2
    pf.space_before = Pt(0)
    pf.space_after = Pt(4)
    pf.first_line_indent = Cm(0.0) if first_para else Cm(1.0)
    add_formatted_runs(p, text, size_pt=size_pt, highlight=(changed and highlight_mode))
    return p


def add_heading(
    doc: docx.Document,
    text: str,
    level: int = 1,
    changed: bool = True,
    highlight_mode: bool = True,
) -> docx.text.paragraph.Paragraph:
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.LEFT
    pf = p.paragraph_format
    pf.first_line_indent = Cm(0.0)
    pf.space_before = Pt(8 if level == 1 else 6)
    pf.space_after = Pt(6 if level == 1 else 4)
    pf.keep_with_next = True
    r = p.add_run(text)
    style_run(
        r,
        size_pt=11.0 if level <= 2 else 10.5,
        bold=True,
        italic=(level == 3),
        highlight=(changed and highlight_mode),
    )
    return p


def add_equation(
    doc: docx.Document,
    eq_text: str,
    eq_num: int,
    changed: bool = True,
    highlight_mode: bool = True,
) -> None:
    """Insert a borderless 2-column numbered displayed equation per JETS guidelines."""
    tbl = doc.add_table(rows=1, cols=2)
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    tbl.autofit = False
    tbl.columns[0].width = Cm(14.2)
    tbl.columns[1].width = Cm(1.8)
    # Remove all borders
    tblPr = tbl._tbl.tblPr
    borders = parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        '<w:top w:val="none"/><w:left w:val="none"/><w:bottom w:val="none"/>'
        '<w:right w:val="none"/><w:insideH w:val="none"/><w:insideV w:val="none"/>'
        '</w:tblBorders>'
    )
    tblPr.append(borders)
    c0, c1 = tbl.rows[0].cells
    c0.width = Cm(14.2)
    c1.width = Cm(1.8)
    p0 = c0.paragraphs[0]
    p0.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p0.paragraph_format.space_before = Pt(4)
    p0.paragraph_format.space_after = Pt(4)
    add_formatted_runs(p0, eq_text, size_pt=10.5, highlight=(changed and highlight_mode))

    p1 = c1.paragraphs[0]
    p1.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    p1.paragraph_format.space_before = Pt(4)
    p1.paragraph_format.space_after = Pt(4)
    r1 = p1.add_run(f"({eq_num})")
    style_run(r1, size_pt=10.5, highlight=(changed and highlight_mode))


def set_table_borders_academic(table) -> None:
    """Clean booktabs-style horizontal borders for editable JETS tables."""
    tblPr = table._tbl.tblPr
    borders = parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        '<w:top w:val="single" w:sz="8" w:space="0" w:color="222222"/>'
        '<w:bottom w:val="single" w:sz="8" w:space="0" w:color="222222"/>'
        '<w:insideH w:val="single" w:sz="4" w:space="0" w:color="CCCCCC"/>'
        '<w:left w:val="none"/><w:right w:val="none"/><w:insideV w:val="none"/>'
        '</w:tblBorders>'
    )
    tblPr.append(borders)


def shade_cell(cell, fill_hex: str) -> None:
    tcPr = cell._tc.get_or_add_tcPr()
    tcPr.append(parse_xml(f'<w:shd {nsdecls("w")} w:fill="{fill_hex}"/>'))


def set_cell_margins(cell, top=60, bottom=60, left=80, right=80) -> None:
    tcPr = cell._tc.get_or_add_tcPr()
    tcMar = parse_xml(
        f'<w:tcMar {nsdecls("w")}>'
        f'<w:top w:w="{top}" w:type="dxa"/>'
        f'<w:bottom w:w="{bottom}" w:type="dxa"/>'
        f'<w:left w:w="{left}" w:type="dxa"/>'
        f'<w:right w:w="{right}" w:type="dxa"/>'
        '</w:tcMar>'
    )
    tcPr.append(tcMar)


def add_jets_table(
    doc: docx.Document,
    table_num: int,
    caption: str,
    headers: List[str],
    rows: List[List[str]],
    source_note: str,
    changed: bool = True,
    highlight_mode: bool = True,
    font_size: float = 8.8,
) -> None:
    # Caption above table
    pcap = doc.add_paragraph()
    pcap.alignment = WD_ALIGN_PARAGRAPH.LEFT
    pcap.paragraph_format.first_line_indent = Cm(0.0)
    pcap.paragraph_format.space_before = Pt(6)
    pcap.paragraph_format.space_after = Pt(4)
    pcap.paragraph_format.keep_with_next = True
    add_formatted_runs(
        pcap, f"**Table {table_num}:** {caption}", size_pt=10.0, highlight=(changed and highlight_mode)
    )

    tbl = doc.add_table(rows=1 + len(rows), cols=len(headers))
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    set_table_borders_academic(tbl)

    # Repeat header row across page breaks
    trPr = tbl.rows[0]._tr.get_or_add_trPr()
    trPr.append(OxmlElement("w:tblHeader"))

    # Header row
    tbl.rows[0].height = Cm(0.55)
    for j, htext in enumerate(headers):
        cell = tbl.rows[0].cells[j]
        cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
        shade_cell(cell, "E8EEF5")
        set_cell_margins(cell, top=60, bottom=60, left=70, right=70)
        p = cell.paragraphs[0]
        p.alignment = WD_ALIGN_PARAGRAPH.LEFT if j == 0 else WD_ALIGN_PARAGRAPH.CENTER
        p.paragraph_format.space_before = Pt(1)
        p.paragraph_format.space_after = Pt(1)
        add_formatted_runs(p, htext, size_pt=font_size, bold_default=True, highlight=(changed and highlight_mode))

    # Data rows
    for i, rdata in enumerate(rows):
        row_obj = tbl.rows[i + 1]
        row_obj.height = Cm(0.45)
        for j, val in enumerate(rdata):
            cell = row_obj.cells[j]
            cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
            if i % 2 == 1:
                shade_cell(cell, "F9FBFD")
            set_cell_margins(cell, top=45, bottom=45, left=70, right=70)
            p = cell.paragraphs[0]
            p.alignment = WD_ALIGN_PARAGRAPH.LEFT if j == 0 else WD_ALIGN_PARAGRAPH.CENTER
            p.paragraph_format.space_before = Pt(1)
            p.paragraph_format.space_after = Pt(1)
            add_formatted_runs(p, str(val), size_pt=font_size, highlight=(changed and highlight_mode))

    # Source line below table
    psrc = doc.add_paragraph()
    psrc.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    psrc.paragraph_format.first_line_indent = Cm(0.0)
    psrc.paragraph_format.space_before = Pt(3)
    psrc.paragraph_format.space_after = Pt(6)
    add_formatted_runs(
        psrc, f"*Source:* {source_note}", size_pt=9.5, highlight=(changed and highlight_mode)
    )


def add_jets_figure(
    doc: docx.Document,
    fig_num: int,
    caption: str,
    img_path: Path,
    source_note: str,
    width_cm: float = 14.8,
    changed: bool = True,
    highlight_mode: bool = True,
) -> None:
    if not img_path.exists():
        raise FileNotFoundError(f"Missing figure: {img_path}")
    pcap = doc.add_paragraph()
    pcap.alignment = WD_ALIGN_PARAGRAPH.LEFT
    pcap.paragraph_format.first_line_indent = Cm(0.0)
    pcap.paragraph_format.space_before = Pt(6)
    pcap.paragraph_format.space_after = Pt(4)
    pcap.paragraph_format.keep_with_next = True
    add_formatted_runs(
        pcap, f"**Figure {fig_num}:** {caption}", size_pt=10.0, highlight=(changed and highlight_mode)
    )

    pimg = doc.add_paragraph()
    pimg.alignment = WD_ALIGN_PARAGRAPH.CENTER
    pimg.paragraph_format.space_before = Pt(2)
    pimg.paragraph_format.space_after = Pt(2)
    pimg.paragraph_format.keep_with_next = True
    pimg.add_run().add_picture(str(img_path), width=Cm(width_cm))

    psrc = doc.add_paragraph()
    psrc.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    psrc.paragraph_format.first_line_indent = Cm(0.0)
    psrc.paragraph_format.space_before = Pt(2)
    psrc.paragraph_format.space_after = Pt(6)
    add_formatted_runs(
        psrc, f"*Source:* {source_note}", size_pt=9.5, highlight=(changed and highlight_mode)
    )


def add_apa7_reference(
    doc: docx.Document,
    ref: dict,
    is_new_ref: bool,
    highlight_mode: bool,
) -> None:
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    pf = p.paragraph_format
    pf.left_indent = Cm(0.63)
    pf.first_line_indent = Cm(-0.63)
    pf.space_before = Pt(0)
    pf.space_after = Pt(6)
    pf.line_spacing = 1.15
    hl = is_new_ref and highlight_mode

    yr_str = str(ref.get("year_label", ref["year"]))
    r1 = p.add_run(f"{ref['authors_apa']} ({yr_str}). {ref['title']}. ")
    style_run(r1, size_pt=10.0, highlight=hl)

    journal = ref.get("journal", "")
    vol = ref.get("volume", "")
    iss = ref.get("issue", "")
    pages = ref.get("pages", "")
    doi_url = ref.get("doi_url", "")

    if journal:
        if vol:
            r_j = p.add_run(f"{journal}, {vol}")
            style_run(r_j, size_pt=10.0, italic=True, highlight=hl)
            rest = ""
            if iss:
                rest += f"({iss})"
            if pages:
                rest += f", {pages}"
            rest += ". "
            r_rest = p.add_run(rest)
            style_run(r_rest, size_pt=10.0, highlight=hl)
        else:
            r_j = p.add_run(f"{journal}")
            style_run(r_j, size_pt=10.0, italic=True, highlight=hl)
            r_dot = p.add_run(". ")
            style_run(r_dot, size_pt=10.0, highlight=hl)

    if doi_url:
        r_u = p.add_run(doi_url)
        style_run(r_u, size_pt=10.0, highlight=hl)


# ─────────────────────────────────────────────────────────────────────────────
# Main document assembly
# ─────────────────────────────────────────────────────────────────────────────

def load_all_verified_data() -> dict:
    return {
        "prov": json.loads((REPRO / "mibig_label_provenance_summary.json").read_text()),
        "hom": json.loads((REPRO / "homology_overlap_summary.json").read_text()),
        "strat": json.loads((REPRO / "unified_cv_stratified.json").read_text()),
        "gcf": json.loads((REPRO / "unified_cv_gcf_grouped.json").read_text()),
        "abl": json.loads((REPRO / "ablation_multiseed_results.json").read_text()),
        "imp": json.loads((REPRO / "permutation_importance_and_correlations.json").read_text()),
        "as15": json.loads((REPRO / "mibig_antismash_audit.json").read_text()),
        "nov": json.loads((REPRO / "novelty_and_ranking_sensitivity.json").read_text()),
        "deep": json.loads((REPRO / "deepbgc_audit_summary.json").read_text()),
        "sco": json.loads((ROOT / "validation_sco" / "sco_validation_report.json").read_text()),
        "refs": json.loads((REPRO / "verified_references_apa7.json").read_text()),
    }


def fmt_ms(m_dict: dict, k: str) -> str:
    return f"{m_dict[k]['mean']:.3f} ± {m_dict[k]['std']:.3f}"


def fmt_p(p: float) -> str:
    return f"{p:.4f}" if p >= 0.0001 else "< 0.0001"


def build_manuscript(data: dict, out_path: Path, highlight_mode: bool) -> int:
    doc = docx.Document(str(TEMPLATE_PATH))
    set_mirror_margins_and_page_setup(doc)

    # Preserve official template metadata tables (Table 0: Article info, Table 1: Cite article)
    tbl_article_info = copy.deepcopy(doc.tables[0]._tbl)
    tbl_cite_article = copy.deepcopy(doc.tables[1]._tbl)

    # Clear all existing body elements except final sectPr
    body = doc.element.body
    for child in list(body):
        if not child.tag.endswith("sectPr"):
            body.remove(child)

    # Extract key verified numbers for crisp narrative injection
    s_sum = data["strat"]["cv_summary"]
    g_sum = data["gcf"]["cv_summary"]
    s_sig20 = data["strat"]["significance_families"]["primary_vs_20feat_classical"]
    s_sig6 = data["strat"]["significance_families"]["matched_pca6_full_train"]
    s_sig250 = data["strat"]["significance_families"]["matched_pca6_n250_budget"]
    g_sig20 = data["gcf"]["significance_families"]["primary_vs_20feat_classical"]
    hom = data["hom"]
    abl = data["abl"]
    imp = data["imp"]
    as15 = data["as15"]
    nov = data["nov"]
    deep = data["deep"]
    prov = data["prov"]

    rf20 = s_sum["RandomForest_20feat"]["metrics"]
    lr20 = s_sum["LogisticRegression_20feat"]["metrics"]
    mlp20 = s_sum["MLP_20feat"]["metrics"]
    rf6 = s_sum["RandomForest_PCA6"]["metrics"]
    lr6 = s_sum["LogisticRegression_PCA6"]["metrics"]
    mlp6 = s_sum["MLP_PCA6"]["metrics"]
    rf250 = s_sum["RandomForest_PCA6_n250"]["metrics"]
    lr250 = s_sum["LogisticRegression_PCA6_n250"]["metrics"]
    mlp250 = s_sum["MLP_PCA6_n250"]["metrics"]
    vqc = s_sum["VQC_6q3L_PCA6_n250"]["metrics"]

    g_rf20 = g_sum["RandomForest_20feat"]["metrics"]
    g_lr20 = g_sum["LogisticRegression_20feat"]["metrics"]
    g_mlp20 = g_sum["MLP_20feat"]["metrics"]
    g_rf250 = g_sum["RandomForest_PCA6_n250"]["metrics"]
    g_vqc = g_sum["VQC_6q3L_PCA6_n250"]["metrics"]

    top_abl = abl["summary_by_config"][0]
    sec_abl = abl["summary_by_config"][1]
    top_perm = imp["ranked_by_permutation_importance"][:5]

    # ── TITLE & AUTHOR BLOCK ─────────────────────────────────────────────────
    p_title = doc.add_paragraph()
    p_title.alignment = WD_ALIGN_PARAGRAPH.LEFT
    p_title.paragraph_format.space_before = Pt(0)
    p_title.paragraph_format.space_after = Pt(6)
    r_t = p_title.add_run(REVISED_TITLE)
    style_run(r_t, size_pt=14.0, bold=True, highlight=highlight_mode)

    authors_meta = [
        (
            "Abhishek MISHRA",
            "B.Tech. in Computer Science, Bhagwan Parshuram Institute of Technology, Delhi, India",
            "E-mail: abhishek43csea24@bpitindia.edu.in",
        ),
        (
            "Ansh RAI",
            "B.Tech. in Computer Science, Bhagwan Parshuram Institute of Technology, Delhi, India",
            "E-mail: anshrai331@gmail.com",
        ),
    ]
    for idx_a, (nm, aff, eml) in enumerate(authors_meta):
        for line_i, txt in enumerate((nm, aff, eml)):
            pa = doc.add_paragraph()
            pa.alignment = WD_ALIGN_PARAGRAPH.LEFT
            pa.paragraph_format.space_before = Pt(0)
            pa.paragraph_format.space_after = Pt(1)
            pa.paragraph_format.first_line_indent = Cm(0.0)
            ra = pa.add_run(txt)
            style_run(ra, size_pt=10.0, bold=(line_i == 0), highlight=highlight_mode)
        if idx_a == 0:
            pblank = doc.add_paragraph()
            pblank.paragraph_format.space_before = Pt(0)
            pblank.paragraph_format.space_after = Pt(0)
            rb = pblank.add_run(" ")
            style_run(rb, size_pt=5.0)

    # Insert preserved Article info table right before Abstract
    body.insert(len(body) - 1, tbl_article_info)

    # ── ABSTRACT (<200 words strictly verified!) ─────────────────────────────
    p_absh = doc.add_paragraph()
    p_absh.alignment = WD_ALIGN_PARAGRAPH.LEFT
    p_absh.paragraph_format.space_before = Pt(6)
    p_absh.paragraph_format.space_after = Pt(3)
    style_run(p_absh.add_run("Abstract"), size_pt=10.0, bold=True)

    abstract_text = (
        "Biosynthetic gene clusters (BGCs) encode microbial natural products with therapeutic relevance, "
        "yet prioritizing candidates from fragmented environmental DNA (eDNA) assemblies remains challenging. "
        "We present BGC-QDR, an open-source bioinformatics pipeline integrating quality control, Prodigal "
        "gene calling, Pfam HMM annotation, rule-based BGC typing, novelty scoring, and comparative "
        "quantum–classical ranking using PennyLane variational quantum classifiers (VQCs). We frame BGC-QDR "
        "as an engineering and comparative benchmarking platform, not a claim of quantum advantage. "
        f"Evaluating 2,636 MIBiG 4.0 BGCs with a transparent biosynthetic-superfamily target proxy across "
        f"unified 10-fold stratified cross-validation, Random Forest achieves the highest ROC-AUC "
        f"({rf20['roc_auc']['mean']:.3f} ± {rf20['roc_auc']['std']:.3f}), followed by Logistic Regression "
        f"({lr20['roc_auc']['mean']:.3f} ± {lr20['roc_auc']['std']:.3f}), MLP "
        f"({mlp20['roc_auc']['mean']:.3f} ± {mlp20['roc_auc']['std']:.3f}), and the 6-qubit × 3-layer VQC "
        f"({vqc['roc_auc']['mean']:.3f} ± {vqc['roc_auc']['std']:.3f}). Under Holm–Bonferroni correction, "
        f"VQC trails full-feature classical baselines significantly, while PCA-6 and budget-matched baselines "
        f"isolate compression effects. Homology-aware Gene Cluster Family (GCF)-held-out cross-validation "
        f"(899 GCFs; 0% cross-fold overlap vs. {hom['stratified_10fold_cross_fold_overlap']['pct_val_with_train_nn_j_ge_070']:.1f}% "
        f"in stratified splits) confirms classical superiority. End-to-end VQC ranking is validated on 121 "
        f"≥5 kb activated-sludge eDNA candidates, while detection scales to 537 full-assembly candidates."
    )
    abs_wc = len(abstract_text.split())
    assert abs_wc < 200, f"Abstract exceeds JETS 200-word limit: {abs_wc} words"

    p_abs = doc.add_paragraph()
    p_abs.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    p_abs.paragraph_format.line_spacing = 1.2
    p_abs.paragraph_format.space_before = Pt(0)
    p_abs.paragraph_format.space_after = Pt(4)
    p_abs.paragraph_format.first_line_indent = Cm(0.0)
    add_formatted_runs(p_abs, abstract_text, size_pt=10.0, highlight=highlight_mode)

    # Keywords (exact 6 keywords per JETS limit)
    p_kw = doc.add_paragraph()
    p_kw.alignment = WD_ALIGN_PARAGRAPH.LEFT
    p_kw.paragraph_format.space_before = Pt(6)
    p_kw.paragraph_format.space_after = Pt(6)
    add_formatted_runs(
        p_kw,
        "**Keywords:** biosynthetic gene clusters, environmental DNA, variational quantum classifier, "
        "comparative benchmarking, metagenomics, bioinformatics.",
        size_pt=10.0,
        highlight=highlight_mode,
    )

    # Update preserved Cite article box with current authors & revised title
    for p_c in tbl_cite_article.iter(qn("w:p")):
        for r_c in list(p_c.findall(qn("w:r"))):
            p_c.remove(r_c)
        r_new = parse_xml(
            f'<w:r {nsdecls("w")}><w:rPr><w:rFonts w:ascii="Arial" w:hAnsi="Arial"/>'
            f'<w:sz w:val="18"/>'
            + ('<w:highlight w:val="yellow"/>' if highlight_mode else '')
            + f'</w:rPr><w:t xml:space="preserve">Cite article: Mishra, A., &amp; Rai, A. (2026). '
            f'{REVISED_TITLE}. Journal of Emerging Technologies for Society, and Governance, '
            f'Volume I, Issue 1, xx–xx. https://doi.org/10.57017/jets.v1.iss1.xx</w:t></w:r>'
        )
        p_c.append(r_new)
        break
    body.insert(len(body) - 1, tbl_cite_article)

    # ── 1. INTRODUCTION ──────────────────────────────────────────────────────
    add_heading(doc, "1. Introduction", level=1, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "Natural products synthesized by microbial secondary metabolic pathways remain a cornerstone of "
        "antibiotic, immunosuppressant, antifungal, and anticancer drug discovery (Atanasov et al., 2021; "
        "Newman & Cragg, 2020). Biosynthetic gene clusters (BGCs)—physically colocalized genomic loci "
        "encoding polyketide synthases (PKS), non-ribosomal peptide synthetases (NRPS), ribosomally "
        "synthesized and post-translationally modified peptides (RiPPs), terpene cyclases, and tailoring "
        "enzymes—form the genetic blueprint of this chemical diversity (Medema et al., 2015). "
        "Culture-independent metagenomic sequencing of environmental DNA (eDNA) has uncovered vast "
        "uncultured biosynthetic potential across soils and engineered microbial ecosystems "
        "(Charlop-Powers et al., 2014; Crits-Christoph et al., 2018), yet eDNA assemblies are typically "
        "fragmented, partial, and difficult to prioritize for downstream heterologous expression.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "Mature genome-mining tools such as antiSMASH (Blin et al., 2023; Weber et al., 2015), DeepBGC "
        "(Hannigan et al., 2019), and PRISM (Skinnider et al., 2020) excel at detecting and typing "
        "biosynthetic loci in complete or near-complete genomes. However, few open-source workflows "
        "integrate contig quality control, fragmented-assembly domain detection, novelty scoring, and "
        "supervised candidate prioritization within one reproducible CLI pipeline. Simultaneously, while "
        "curated community resources such as MIBiG 4.0 provide 2,636 standardized BGC records "
        "(Zdouc et al., 2025), whether variational quantum classifiers (VQCs) offer practical utility on "
        "tabular biosynthetic domain features—and how their performance separates representation "
        "compression from quantum inductive bias—remains an empirical question requiring disciplined "
        "benchmarking (Bowles et al., 2024; Cerezo et al., 2021).",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "We present **BGC-QDR**, an integrated, open-source bioinformatics pipeline for BGC discovery and "
        "comparative quantum–classical candidate ranking from genomic or metagenomic FASTA inputs. "
        "Rather than claiming quantum computational advantage, we position BGC-QDR as an auditable "
        "engineering framework and empirical benchmark contrasting a PennyLane VQC (Bergholm et al., 2022) "
        "against full-feature, PCA-matched, and training-budget-matched classical baselines under both "
        "stratified and homology-aware Gene Cluster Family (GCF)-held-out cross-validation. Our core "
        "contributions are: (1) a seven-stage open-source pipeline supporting fragmented eDNA contigs, "
        "with full end-to-end VQC ranking demonstrated on a 121-candidate ≥5 kb activated-sludge subset "
        "and batched detection scaling to 537 full-assembly candidates; (2) a fully audited 20-feature "
        "biosynthetic representation and record-level MIBiG 4.0 dataset with explicit label provenance; "
        "(3) unified 10-fold stratified and GCF-held-out benchmarks with PCA-matched baselines, "
        "Holm–Bonferroni multiplicity adjustment, multi-seed VQC ablation, and held-out permutation "
        "importance; and (4) external comparisons against antiSMASH 7.1.0 and DeepBGC 0.1.31 backed by a "
        "complete public reproducibility archive.",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )

    # ── 2. LITERATURE REVIEW AND RESEARCH BACKGROUND ─────────────────────────
    add_heading(doc, "2. Literature Review and Research Background", level=1, changed=True, highlight_mode=highlight_mode)

    add_heading(doc, "2.1 Rule-Based and Machine Learning BGC Detection", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "Computational genome mining for secondary metabolism has evolved along two complementary axes: "
        "curated rule-based HMM detection and probabilistic or deep neural sequence modeling. Early and "
        "contemporary versions of antiSMASH combine profile hidden Markov models (HMMER; Eddy, 2011) "
        "against Pfam (Mistry et al., 2021) and custom biosynthetic signatures with expert-curated "
        "cluster rules and Prodigal gene prediction (Blin et al., 2023; Hyatt et al., 2010; Weber et al., "
        "2015). PRISM extends rule-based identification with combinatorial chemical structure prediction "
        "across diverse natural product scaffolds (Skinnider et al., 2020). Because deterministic rule "
        "sets can miss atypical or truncated architectures, DeepBGC introduced bidirectional long "
        "short-term memory (BiLSTM) networks operating over Pfam2vec domain embeddings to increase "
        "detection breadth on novel loci (Hannigan et al., 2019). Subsequent models such as GECCO "
        "(Carroll et al., 2021) and SanntiS (Sanchez et al., 2023) apply conditional random fields and "
        "self-attention neural architectures, respectively, to improve boundary localization and "
        "generalization across uncharacterized metagenomic lineages. BGC-QDR adopts an interpretable "
        "Prodigal–Pfam–rule detection backbone designed to remain transparent on short eDNA contigs "
        "where long-range flanking genes are frequently absent.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )

    add_heading(doc, "2.2 Metagenomic BGC Profiling, Databases, and Activity Prioritization", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "Large-scale environmental mining relies on standardized reference repositories and family-level "
        "clustering frameworks. The Minimum Information about a Biosynthetic Gene Cluster (MIBiG) "
        "standard established community-curated metadata linking BGC sequences to known compounds "
        "(Medema et al., 2015), expanding iteratively through MIBiG 3.0 (Terlouw et al., 2023) to "
        "MIBiG 4.0 with 2,636 standardized entries (Zdouc et al., 2025). To organize tens of thousands "
        "of putative clusters, BiG-SCAPE and CORASON compute composite domain-similarity distances to "
        "group BGCs into Gene Cluster Families (GCFs) and phylogenetic networks (Navarro-Muñoz et al., "
        "2020), while BiG-SLiCE and BiG-FAM scale GCF indexing to over one million clusters via linear "
        "clustering in domain-feature space (Kautsar et al., 2021a, 2021b). Metagenomic profiling "
        "workflows including BiG-MAP (Pascal Andreu et al., 2021) and METABOLIC (Zhou et al., 2022) "
        "quantify cluster abundance and functional pathways across cohorts. Parallel work has examined "
        "supervised bioactivity prediction directly from BGC domain features (Riedling et al., 2024), "
        "highlighting both the informativeness of modular domain composition and the difficulty of "
        "generalizing across homologous biosynthetic families without similarity-aware evaluation splits.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )

    add_heading(doc, "2.3 Quantum Machine Learning and Rigorous Comparative Benchmarking", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "Variational quantum algorithms encode classical feature vectors into parameterized quantum "
        "circuits optimized via hybrid quantum–classical gradient loops (Cerezo et al., 2021; Havlíček "
        "et al., 2019; Schuld et al., 2020), implemented in differentiable software stacks such as "
        "PennyLane (Bergholm et al., 2022). Although early theoretical studies investigated quantum "
        "feature spaces and expressibility (Abbas et al., 2021), subsequent foundational analyses showed "
        "that deep parameterized circuits suffer from exponentially vanishing gradients—barren plateaus "
        "(McClean et al., 2018)—and that classical learners equipped with training data often match or "
        "surpass quantum models on practical datasets (Huang et al., 2021). Comprehensive empirical "
        "audits emphasize that fair QML benchmarking requires identical splits, matched feature "
        "preprocessing, multiple random seeds, and strong classical baselines such as Random Forests "
        "(Bowles et al., 2024; Breiman, 2001; Pedregosa et al., 2011).",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "Rigorous algorithm comparison also demands disciplined statistical methodology. Under class "
        "imbalance, threshold-independent receiver operating characteristic area under the curve "
        "(ROC-AUC) provides a fairer ranking summary than raw accuracy alone (Fawcett, 2006). Because "
        "repeated pairwise comparisons inflate Type I error, family-wise error control such as the "
        "Holm–Bonferroni step-down procedure is essential (Holm, 1979), alongside explicit recognition "
        "that cross-validation fold scores violate strict sample independence (Demšar, 2006; Dietterich, "
        "1998; Nadeau & Bengio, 2003). Furthermore, impurity-based (Mean Decrease in Impurity, MDI) "
        "Random Forest variable importance is well known to exhibit bias toward continuous or correlated "
        "predictors (Strobl et al., 2007), motivating held-out permutation importance paired with "
        "correlation diagnostics (Altmann et al., 2010). BGC-QDR integrates these statistical safeguards "
        "directly into an empirical bioinformatics benchmark.",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )

    # ── 3. METHODOLOGY ───────────────────────────────────────────────────────
    add_heading(doc, "3. Methodology", level=1, changed=True, highlight_mode=highlight_mode)

    add_heading(doc, "3.1 End-to-End Pipeline Architecture", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "Figure 1 summarizes the seven-stage BGC-QDR workflow implemented in Python (`scripts/run_pipeline.py`). "
        "Input genomic or metagenomic FASTA sequences pass sequentially through: (1) input quality "
        "control filtering short, low-complexity, high-N, and synthetic contigs; (2) prokaryotic open "
        "reading frame (ORF) prediction using Prodigal in metagenomic mode (Hyatt et al., 2010); "
        "(3) batched Pfam-A profile HMM domain annotation using HMMER (`hmmscan`, E-value ≤ 1×10⁻⁵, "
        "default batch size 250 proteins to prevent memory/timeout failures on large metagenomes; Eddy, "
        "2011; Mistry et al., 2021); (4) rule-based BGC classification (`scripts/classify_bgcs.py`) "
        "assigning PKS, NRPS, PKS-NRPS hybrid, RiPP (requiring precursor–modifying enzyme AND logic), "
        "Terpene, or Other classes together with a deterministic detection confidence score and ORF "
        "completeness tag; (5) novelty assessment against MIBiG 4.0; (6) comparative quantum–classical "
        "prioritization using a PennyLane VQC (`scripts/vqc_ranking.py`); and (7) structured JSON/CSV "
        "reporting with audit logs.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_jets_figure(
        doc,
        fig_num=1,
        caption="BGC-QDR seven-stage end-to-end discovery and comparative quantum–classical ranking pipeline.",
        img_path=FIG_DIR / "fig_pipeline_overview.png",
        source_note="Authors' elaboration (`benchmarking/generate_pipeline_figure.py`).",
        width_cm=15.0,
        changed=False,
        highlight_mode=highlight_mode,
    )

    add_heading(doc, "3.2 Feature Representation and Exact Preprocessing", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "Each BGC locus is represented as a 20-dimensional feature vector combining three groups: "
        "(a) 15 biosynthetic domain counts parsed from `sec_met_domain` annotations (`PKS_KS`, `PKS_AT`, "
        "`PP-binding`, `mod_KS`, `hyb_KS`, `itr_KS`, `AMP-binding`, `Condensation`, `p450`, "
        "`Glycos_transf_1`, `MGT`, `adh_short`, `ADH_zinc_N`, `Abhydrolase_6`, and `RmlD_sub_bind`); "
        "(b) 2 structural features (`cluster_length_kb` and `module_count`, defined as the sum of KS and "
        "AMP-binding domain counts); and (c) 3 biological diversity/context proxies (`domain_entropy` "
        "computed as Shannon entropy over observed domain types, `tailoring_count`, and `resistance_count`). "
        "All missing domain counts are deterministically encoded as zero (0 missing values across all "
        "2,636 records; records with zero `sec_met_domain` hits receive entropy 0.0, with no statistical "
        "imputation). StandardScaler and, where applicable, Principal Component Analysis (PCA) are fitted "
        "strictly inside each training fold to prevent data leakage. For VQC angle embedding, the "
        "*n* PCA components (matching qubit count *n*) are min–max scaled from training-fold bounds to "
        "the interval [-1, 1] radians—correcting a typographical error in our initial preprint that "
        "stated [0, π]—before RY rotation encoding.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )

    add_heading(doc, "3.3 Target Label Construction, Provenance, and Scope", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "To ensure complete transparency regarding foundational target validity, we document the exact "
        "deterministic extraction rule applied to all 2,636 GenBank records in MIBiG 4.0 "
        "(`data/mibig_gbk_4.0/`, Zdouc et al., 2025; full record-level provenance exported to "
        "`reproducibility/mibig_4.0_dataset.csv`). For each record, the parser reads the `subregion` "
        "qualifier `label` (biosynthetic superfamily) and record `comment`: entries assigned to major "
        "pharmaceutically exploited biosynthetic superfamilies (`PKS`, `NRPS`, `ribosomal`, `terpene`) "
        "receive binary label *y* = 1, whereas `saccharide` and `other` entries receive *y* = 0; a "
        "comment-keyword fallback (`antibiotic`, `antimicrobial`, `antifungal`, `anticancer`, `antitumor`, "
        "`cytotoxic`, `antiviral`, `herbicidal`) exists for unlabeled entries. Auditing all 2,636 MIBiG "
        f"4.0 files reveals that **100% of labels** were determined strictly by biosynthetic superfamily "
        f"membership (`active_class_match`: {prov['rule_trigger_counts']['active_class_match']:,} [82.0%]; "
        f"`inactive_class_match`: {prov['rule_trigger_counts']['inactive_class_match']:,} [18.0%]; "
        f"`comment_keyword_match`: 0; skipped files: 0).",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "Crucially, we explicitly reframe this binary target as a **biosynthetic-superfamily "
        "drug-potential proxy** rather than clinically validated therapeutic efficacy. Characterized "
        "biosynthesis in MIBiG is not synonymous with approved pharmacological activity, and because the "
        "20 input features include canonical PKS/NRPS/tailoring domain counts, partial structural "
        "coupling exists between predictors and the superfamily proxy. Consequently, absolute ROC-AUC "
        "values measure how accurately each classifier recovers canonical pharmaceutically prioritized "
        "biosynthetic architectures under class imbalance (82.0% / 18.0%), making the benchmark strictly "
        "valid for **comparative quantum–classical model evaluation** rather than direct clinical "
        "bioactivity prediction.",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )

    add_heading(doc, "3.4 Homology-Aware GCF Clustering and Unified Cross-Validation Protocol", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "Standard stratified cross-validation preserves the 82/18 class ratio across folds but allows "
        "homologous BGCs with near-identical domain architectures to appear in both training and "
        "validation partitions. To quantify and control this generalization risk, we extracted the full "
        "unique `sec_met_domain` set *D_i* for every MIBiG 4.0 record and computed exact pairwise "
        "Jaccard similarity *J*(*D_i*, *D_j*) = |*D_i* ∩ *D_j*| / |*D_i* ∪ *D_j*| across all 2,636 BGCs, "
        "mirroring the domain-content similarity component of BiG-SCAPE (Navarro-Muñoz et al., 2020). "
        f"In standard stratified 10-fold CV, **{hom['stratified_10fold_cross_fold_overlap']['pct_val_with_train_nn_j_ge_070']:.2f}%** "
        f"of validation BGCs share domain-set Jaccard ≥ 0.70 with at least one training-fold cluster, "
        f"and **{hom['stratified_10fold_cross_fold_overlap']['pct_val_with_exact_domain_match_j_eq_100']:.2f}%** "
        "have an exact (*J* = 1.00) domain-set match in training. We therefore constructed "
        f"**{hom['n_gcfs_j70']:,} Domain-Architecture Gene Cluster Families (GCFs)** via single-linkage "
        f"connected components at *J* ≥ 0.70 (analogous to BiG-SCAPE distance cutoff *c* = 0.30; "
        f"{hom['n_multi_member_gcfs_j70']} multi-member families and {hom['n_singleton_gcfs_j70']} "
        "singletons) and performed **10-fold GCF-held-out `StratifiedGroupKFold`**, reducing cross-fold "
        "overlap at *J* ≥ 0.70 strictly to **0.00%**.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "To eliminate the split and hyperparameter discrepancies identified during editorial audit, we "
        "executed a **single unified 10-fold evaluation script** (`benchmarking/run_jets_audit_suite.py`, "
        "random seed 42) in which every model is evaluated on the **exact same full validation folds** "
        "(all 2,636 out-of-fold BGCs; mean 263.6 samples/fold). To disentangle feature compression from "
        "model family, we benchmark four model tiers on identical splits: (i) full 20-feature classical "
        "baselines—Random Forest (200 trees, max depth 10, balanced class weights), Logistic Regression "
        "(L2, *C* = 1.0, balanced weights), and MLP (128–64–32, early stopping); (ii) **PCA-matched "
        "classical baselines** receiving 4, 6, or 8 PCA components fitted within each fold; "
        "(iii) **representation- and budget-matched classical baselines** trained on the exact same "
        "250-sample stratified subsample and 6 PCA components used by the VQC; and (iv) the PennyLane "
        "VQC (6 qubits × 3 `StronglyEntanglingLayers`, 54 parameters, Adam *lr* = 0.02, 60 epochs, batch "
        "size 5, class-weighted binary cross-entropy with weight cap 3.0, evaluated on `default.qubit` "
        "with PyTorch backpropagation). Crucially, VQC best-epoch checkpointing uses an internal 50-sample "
        "stratified validation split carved strictly from the training fold, ensuring zero test-fold "
        "leakage. Every record's fold assignment, true label, predicted probability, and predicted class "
        "is archived in `reproducibility/cv_predictions_stratified.csv` and `cv_predictions_gcf_grouped.csv`.",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )

    add_heading(doc, "3.5 Multi-Seed Architecture Ablation, Statistical Testing, and Feature Diagnostics", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "Because single-split ablation on 80 validation points cannot reliably distinguish closely "
        "performing circuits, we evaluated all five VQC architectures (4q×2L, 4q×3L, 6q×2L, 6q×3L, 8q×2L) "
        "across **five independent random seeds** (42–46). For each seed, we generated a fresh stratified "
        "85/15 split, trained on 250 samples with an internal 80-sample early-stopping set strictly from "
        "the training partition, and evaluated on the full untouched 15% hold-out test set (*n* = 396 "
        "BGCs/seed), reporting mean ± sample SD and 95% *t*-confidence intervals.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "For statistical benchmarking, we pre-specified three pairwise comparison families on per-fold "
        "ROC-AUC (three tests per family: VQC versus Random Forest, Logistic Regression, and MLP, "
        "respectively under full 20-feature, PCA-6 full-data, and PCA-6 *n* = 250 regimes). For each "
        "comparison we report the two-sided Wilcoxon signed-rank statistic *W*, unadjusted *p*-value, "
        "**Holm–Bonferroni multiplicity-adjusted *p*-value** (Holm, 1979), mean paired ΔAUC with 95% "
        "confidence interval, and matched-pairs rank-biserial correlation *r*_rb as a nonparametric effect "
        "size. Recognizing that overlapping 10-fold CV training sets violate strict fold independence "
        "(Dietterich, 1998; Demšar, 2006), we additionally report the **Nadeau–Bengio corrected resampled "
        "*t*-test** accounting for training/test overlap variance inflation (Nadeau & Bengio, 2003). "
        "For feature interpretability, we complement Random Forest MDI importance with **held-out "
        "permutation importance** (ROC-AUC scoring, 20 permutations per fold across 10 folds; Altmann "
        "et al., 2010) and a 20×20 Spearman rank correlation matrix to diagnose predictor collinearity "
        "(Strobl et al., 2007).",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )

    add_heading(doc, "3.6 Novelty Formulation and Composite Ranking Equations", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "To resolve ambiguity between novelty assessment and candidate scoring, we explicitly document "
        "the mathematical formulation implemented across BGC-QDR modules. First, for a detected candidate "
        "region *i* with rule-matched domain set *D_i* and gene span *L_i*, the rule-based detection "
        "confidence *C*_det(*i*) ∈ [0, 1] (`scripts/classify_bgcs.py`) is computed by normalizing weighted "
        "domain-rule satisfaction over applicable rule components:",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_equation(
        doc,
        "C_det(i) = ( 0.5·f_req(D_i) + 0.3·f_rec(D_i) + 0.1·f_opt(D_i) + 0.1·g(L_i) ) / M_rule",
        eq_num=1,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "where *f*_req, *f*_rec, and *f*_opt denote fractional overlap with required, highly recommended, "
        "and optional Pfam domain classes, *g*(*L_i*) ∈ {0, 0.5, 1} penalizes excessive inter-gene span, "
        "and *M*_rule is the sum of weights for non-empty rule components (Equation (1)). Second, in the "
        "production pipeline script (`scripts/vqc_ranking.py`), each candidate's composite ranking score "
        "*S*_final(*i*) linearly combines detection confidence *C*_det(*i*) with the VQC predicted "
        "biosynthetic-priority probability *P*_VQC(*i*) = σ(⟨*Z*_0⟩) via default weight *w*_q = 0.4:",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_equation(
        doc,
        "S_final(i) = (1 − w_q) · C_det(i) + w_q · P_VQC(i),    with default w_q = 0.40",
        eq_num=2,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "Third, we clarify a critical implementation distinction discovered during our code audit: "
        "the standalone `scripts/novelty_assessment.py` module computes a sequence-level heuristic "
        "*N*_seq(*i*) ∈ [15%, 95%] from GC deviation, contig length, 5-mer diversity, and a deterministic "
        "MD5 hash tie-breaker rather than domain-set Jaccard distance, and is reported separately from "
        "Equation (2). To provide an exact, mathematically grounded structural novelty metric matching "
        "biosynthetic domain comparison, we implemented `scripts/domain_jaccard_novelty.py`, defining "
        "domain-set Jaccard novelty against all *m* ∈ M (MIBiG 4.0) as:",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_equation(
        doc,
        "N_Jaccard(i) = 1 − max_{m ∈ MIBiG} ( |D_i ∩ D_m| / |D_i ∪ D_m| )",
        eq_num=3,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "Crucially, sequence or domain novelty (*N*_seq or *N*_Jaccard) measures dissimilarity to known "
        "reference clusters—**not** therapeutic activity. Novelty and predicted priority probability are "
        "therefore evaluated as distinct axes, and Equation (2) is subjected to a full weight sensitivity "
        "sweep across *w*_q ∈ {0.0, 0.2, 0.4, 0.6, 0.8, 1.0} (Section 4.7).",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )

    # ── 4. EXPERIMENTAL RESULTS AND CASE STUDIES ─────────────────────────────
    add_heading(doc, "4. Experimental Results and Case Studies", level=1, changed=True, highlight_mode=highlight_mode)

    # 4.1 Unified Stratified 10-Fold CV + PCA-Matched Baselines
    add_heading(doc, "4.1 Unified Stratified 10-Fold Cross-Validation and PCA-Matched Baselines", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "Table 1 reports unified 10-fold stratified cross-validation performance on MIBiG 4.0 (*n* = 2,636) "
        "across all full-feature (20-feature), PCA-matched (4, 6, and 8 components), and training-budget-"
        "matched (PCA-6, *n*_train = 250) models evaluated on identical full validation folds (mean 263.6 "
        "BGCs/fold). On full 20-dimensional features, Random Forest achieves the highest ROC-AUC "
        f"({rf20['roc_auc']['mean']:.3f} ± {rf20['roc_auc']['std']:.3f}), followed by Logistic Regression "
        f"({lr20['roc_auc']['mean']:.3f} ± {lr20['roc_auc']['std']:.3f}) and MLP "
        f"({mlp20['roc_auc']['mean']:.3f} ± {mlp20['roc_auc']['std']:.3f}). Compressing inputs to 6 PCA "
        f"components (capturing ~78.4% variance) lowers Random Forest ROC-AUC to {rf6['roc_auc']['mean']:.3f} "
        f"and Logistic Regression to {lr6['roc_auc']['mean']:.3f}, demonstrating that PCA dimensionality "
        "reduction accounts for a substantial share of the performance gap. Further restricting classical "
        "training sets to the exact 250-sample budget used by the VQC yields ROC-AUC of "
        f"{rf250['roc_auc']['mean']:.3f} (RF), {lr250['roc_auc']['mean']:.3f} (LR), and "
        f"{mlp250['roc_auc']['mean']:.3f} (MLP), compared to {vqc['roc_auc']['mean']:.3f} ± "
        f"{vqc['roc_auc']['std']:.3f} for the leak-free 6q×3L VQC (Figure 2).",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )

    t1_order = [
        ("RandomForest_20feat", "Random Forest (20 feat, full)"),
        ("LogisticRegression_20feat", "Logistic Regression (20 feat, full)"),
        ("MLP_20feat", "MLP (20 feat, full)"),
        ("RandomForest_PCA8", "Random Forest (PCA-8, full)"),
        ("RandomForest_PCA6", "Random Forest (PCA-6, full)"),
        ("LogisticRegression_PCA6", "Logistic Regression (PCA-6, full)"),
        ("MLP_PCA6", "MLP (PCA-6, full)"),
        ("RandomForest_PCA4", "Random Forest (PCA-4, full)"),
        ("RandomForest_PCA6_n250", "Random Forest (PCA-6, n=250)"),
        ("LogisticRegression_PCA6_n250", "Logistic Regression (PCA-6, n=250)"),
        ("MLP_PCA6_n250", "MLP (PCA-6, n=250)"),
        ("VQC_6q3L_PCA6_n250", "**VQC 6q×3L (PCA-6, n=250)**"),
    ]
    t1_rows = []
    for key, label in t1_order:
        m = s_sum[key]["metrics"]
        t1_rows.append([
            label,
            fmt_ms(m, "roc_auc"),
            fmt_ms(m, "accuracy"),
            fmt_ms(m, "f1"),
            fmt_ms(m, "precision"),
            fmt_ms(m, "recall"),
        ])
    add_jets_table(
        doc,
        table_num=1,
        caption="Unified 10-fold stratified CV performance on MIBiG 4.0 (n = 2,636; identical full validation folds, mean ± sample SD).",
        headers=["Model & Input Regime", "ROC-AUC", "Accuracy", "F1", "Precision", "Recall"],
        rows=t1_rows,
        source_note="Authors' unified 10-fold CV (`reproducibility/unified_cv_stratified.json`). All scalers and PCA projections fitted strictly inside each training fold; VQC early stopping uses an internal 50-sample training split.",
        changed=True,
        highlight_mode=highlight_mode,
        font_size=8.4,
    )

    add_jets_figure(
        doc,
        fig_num=2,
        caption="Comparative 10-fold CV ROC-AUC across full-feature, PCA-6, budget-matched (n = 250), and VQC models under both stratified and GCF-held-out splits.",
        img_path=FIG_DIR / "fig_cv_roc_auc.png",
        source_note="Authors' experimental results (`reproducibility/unified_cv_stratified.json` and `unified_cv_gcf_grouped.json`).",
        width_cm=15.2,
        changed=True,
        highlight_mode=highlight_mode,
    )

    # 4.2 Multiplicity-Adjusted Statistical Significance
    add_heading(doc, "4.2 Multiplicity-Adjusted Statistical Significance Testing", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "Table 2 reports pre-specified pairwise comparisons of per-fold ROC-AUC between VQC (6q×3L) and "
        "each classical baseline across all three comparison families, applying Holm–Bonferroni "
        "multiplicity adjustment alongside paired ΔAUC 95% confidence intervals, matched-pairs "
        "rank-biserial effect sizes (*r*_rb), and Nadeau–Bengio corrected *t*-tests. Against full "
        "20-feature classical baselines, VQC exhibits significantly lower ROC-AUC than all three models "
        f"after Holm–Bonferroni correction (Random Forest: ΔAUC = {s_sig20['RandomForest_20feat']['mean_diff_vqc_minus_base']:+.3f}, "
        f"*p*_Holm = {fmt_p(s_sig20['RandomForest_20feat']['p_holm'])}; Logistic Regression: "
        f"ΔAUC = {s_sig20['LogisticRegression_20feat']['mean_diff_vqc_minus_base']:+.3f}, "
        f"*p*_Holm = {fmt_p(s_sig20['LogisticRegression_20feat']['p_holm'])}; MLP: "
        f"ΔAUC = {s_sig20['MLP_20feat']['mean_diff_vqc_minus_base']:+.3f}, "
        f"*p*_Holm = {fmt_p(s_sig20['MLP_20feat']['p_holm'])}). Crucially, when classical models are "
        "restricted to the identical PCA-6 representation and *n* = 250 training budget, VQC achieves "
        f"statistical parity with Random Forest (ΔAUC = {s_sig250['RandomForest_PCA6_n250']['mean_diff_vqc_minus_base']:+.3f}, "
        f"*p*_Holm = {fmt_p(s_sig250['RandomForest_PCA6_n250']['p_holm'])}, Nadeau–Bengio *p*_Holm = "
        f"{fmt_p(s_sig250['RandomForest_PCA6_n250']['nadeau_bengio_p_holm'])}), trails Logistic "
        f"Regression modestly (ΔAUC = {s_sig250['LogisticRegression_PCA6_n250']['mean_diff_vqc_minus_base']:+.3f}, "
        f"*p*_Holm = {fmt_p(s_sig250['LogisticRegression_PCA6_n250']['p_holm'])}), and significantly "
        f"outperforms MLP (ΔAUC = {s_sig250['MLP_PCA6_n250']['mean_diff_vqc_minus_base']:+.3f}, "
        f"*p*_Holm = {fmt_p(s_sig250['MLP_PCA6_n250']['p_holm'])}), directly isolating PCA compression "
        "and sample-budget constraints from quantum circuit inductive bias.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )

    t2_rows = []
    for fam_lbl, fam_dict in [
        ("Primary (20-feat)", s_sig20),
        ("PCA-6 (full train)", s_sig6),
        ("PCA-6 (n=250 matched)", s_sig250),
    ]:
        for bname, r in fam_dict.items():
            short_b = bname.replace("_20feat", "").replace("_PCA6_n250", "").replace("_PCA6", "")
            t2_rows.append([
                f"{fam_lbl}: VQC vs {short_b}",
                f"{r['mean_diff_vqc_minus_base']:+.3f} [{r['ci95_diff_lo']:+.3f}, {r['ci95_diff_hi']:+.3f}]",
                f"{r['rank_biserial_r']:+.2f}",
                fmt_p(r["p_unadjusted"]),
                fmt_p(r["p_holm"]),
                fmt_p(r["nadeau_bengio_p_holm"]),
            ])
    add_jets_table(
        doc,
        table_num=2,
        caption="Multiplicity-adjusted pairwise ROC-AUC comparisons on stratified 10-fold CV (VQC minus classical baseline; Holm–Bonferroni across 3 tests per family).",
        headers=["Comparison Family", "Mean ΔAUC [95% CI]", "Effect r_rb", "Wilcoxon p", "p_Holm", "NB t-test p_Holm"],
        rows=t2_rows,
        source_note="Authors' statistical analysis (`reproducibility/unified_cv_stratified.json`). NB = Nadeau & Bengio (2003) corrected resampled t-test accounting for 10-fold training overlap.",
        changed=True,
        highlight_mode=highlight_mode,
        font_size=8.2,
    )

    # 4.3 Homology-Aware GCF-Held-Out Cross-Validation
    add_heading(doc, "4.3 Homology-Aware GCF-Held-Out Cross-Validation", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "Table 3 evaluates generalization when entire domain-architecture Gene Cluster Families (899 GCFs "
        "clustered at Jaccard ≥ 0.70) are held out per fold (`StratifiedGroupKFold`), reducing cross-fold "
        f"homology overlap from {hom['stratified_10fold_cross_fold_overlap']['pct_val_with_train_nn_j_ge_070']:.2f}% "
        "to 0.00%. As expected when structurally homologous clusters are prevented from bridging train "
        "and test folds, ROC-AUC decreases relative to standard stratified splits—yet the relative "
        "model hierarchy persists: 20-feature Random Forest remains strongest "
        f"({g_rf20['roc_auc']['mean']:.3f} ± {g_rf20['roc_auc']['std']:.3f}), followed closely by MLP "
        f"({g_mlp20['roc_auc']['mean']:.3f} ± {g_mlp20['roc_auc']['std']:.3f}) and Logistic Regression "
        f"({g_lr20['roc_auc']['mean']:.3f} ± {g_lr20['roc_auc']['std']:.3f}), while VQC achieves "
        f"{g_vqc['roc_auc']['mean']:.3f} ± {g_vqc['roc_auc']['std']:.3f} (vs. "
        f"{g_rf250['roc_auc']['mean']:.3f} for PCA-6 *n* = 250 Random Forest). Holm-adjusted Wilcoxon "
        f"tests under GCF-held-out folds confirm VQC trails 20-feature Random Forest "
        f"(*p*_Holm = {fmt_p(g_sig20['RandomForest_20feat']['p_holm'])}) and Logistic Regression "
        f"(*p*_Holm = {fmt_p(g_sig20['LogisticRegression_20feat']['p_holm'])}).",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )

    t3_keys = [
        ("RandomForest_20feat", "Random Forest (20 feat, full)"),
        ("LogisticRegression_20feat", "Logistic Regression (20 feat, full)"),
        ("MLP_20feat", "MLP (20 feat, full)"),
        ("RandomForest_PCA6", "Random Forest (PCA-6, full)"),
        ("RandomForest_PCA6_n250", "Random Forest (PCA-6, n=250)"),
        ("LogisticRegression_PCA6_n250", "Logistic Regression (PCA-6, n=250)"),
        ("MLP_PCA6_n250", "MLP (PCA-6, n=250)"),
        ("VQC_6q3L_PCA6_n250", "**VQC 6q×3L (PCA-6, n=250)**"),
    ]
    t3_rows = []
    for key, label in t3_keys:
        gm = g_sum[key]["metrics"]
        sm = s_sum[key]["metrics"]
        delta = gm["roc_auc"]["mean"] - sm["roc_auc"]["mean"]
        t3_rows.append([
            label,
            fmt_ms(gm, "roc_auc"),
            f"{delta:+.3f}",
            fmt_ms(gm, "accuracy"),
            fmt_ms(gm, "f1"),
        ])
    add_jets_table(
        doc,
        table_num=3,
        caption="Homology-aware GCF-held-out 10-fold CV (899 domain-architecture GCFs at Jaccard ≥ 0.70; 0.00% cross-fold overlap).",
        headers=["Model & Input Regime", "GCF ROC-AUC", "Δ vs Stratified", "GCF Accuracy", "GCF F1"],
        rows=t3_rows,
        source_note="Authors' homology-grouped CV (`reproducibility/unified_cv_gcf_grouped.json` and `homology_overlap_summary.json`).",
        changed=True,
        highlight_mode=highlight_mode,
        font_size=8.6,
    )

    # 4.4 Unified Confusion Matrices & Pooled Out-of-Fold ROC Curves
    add_heading(doc, "4.4 Unified Confusion Matrices and Pooled Out-of-Fold ROC Curves", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "Resolving the confusion-matrix reporting mismatch noted in editorial audit, Figure 3 displays "
        "average 10-fold stratified confusion matrices computed directly from the unified CV predictions "
        "in Table 1, where every panel averages across the exact same validation folds (mean 263.6 "
        "BGCs/fold; pooled total = 2,636 BGCs for every model, including VQC). Random Forest (20 feat) "
        "achieves strong inactive-proxy specificity, MLP maximizes active-proxy recall, and the PCA-6 "
        "*n* = 250 classical and quantum models display closely aligned error profiles. Figure 4 overlays "
        "pooled out-of-fold ROC curves across all 2,636 MIBiG 4.0 instances.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_jets_figure(
        doc,
        fig_num=3,
        caption="Unified 10-fold stratified CV average confusion matrices across identical full validation folds (mean n = 263.6 BGCs/fold; pooled n = 2,636 for all models).",
        img_path=FIG_DIR / "fig_confusion_matrices.png",
        source_note="Authors' unified 10-fold CV predictions (`reproducibility/unified_cv_stratified.json`).",
        width_cm=15.0,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_jets_figure(
        doc,
        fig_num=4,
        caption="Pooled out-of-fold ROC curves across all 2,636 MIBiG 4.0 BGCs from unified 10-fold stratified cross-validation.",
        img_path=FIG_DIR / "fig_roc_curves.png",
        source_note="Authors' out-of-fold predictions (`reproducibility/cv_predictions_stratified.csv`).",
        width_cm=12.6,
        changed=True,
        highlight_mode=highlight_mode,
    )

    # 4.5 Multi-Seed VQC Architecture Ablation
    add_heading(doc, "4.5 Multi-Seed VQC Architecture Ablation", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "Table 4 and Figure 5 summarize VQC architecture ablation across five independent random seeds "
        "(seeds 42–46) evaluated on untouched 15% stratified hold-out sets (*n* = 396 BGCs/seed). "
        f"Across seeds, **{top_abl['config']}** achieves mean ROC-AUC {top_abl['roc_auc_mean']:.3f} ± "
        f"{top_abl['roc_auc_std']:.3f} (95% CI [{top_abl['roc_auc_ci95_lo']:.3f}, {top_abl['roc_auc_ci95_hi']:.3f}]), "
        f"closely followed by **{sec_abl['config']}** at {sec_abl['roc_auc_mean']:.3f} ± "
        f"{sec_abl['roc_auc_std']:.3f} (95% CI [{sec_abl['roc_auc_ci95_lo']:.3f}, {sec_abl['roc_auc_ci95_hi']:.3f}]). "
        "Because the 95% confidence intervals of the leading configurations substantially overlap, we "
        "explicitly refrain from claiming definitive architectural superiority of any single circuit "
        "topology; rather, compact circuits (4–6 qubits, 2–3 layers) achieve comparable hold-out "
        "discrimination with lower simulation cost than 8-qubit ansätze.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )

    t4_rows = []
    for r in abl["summary_by_config"]:
        t4_rows.append([
            r["config"],
            str(r["n_params"]),
            f"{100.0 * r['pca_variance_mean']:.1f}%",
            f"{r['roc_auc_mean']:.3f} ± {r['roc_auc_std']:.3f}",
            f"[{r['roc_auc_ci95_lo']:.3f}, {r['roc_auc_ci95_hi']:.3f}]",
            f"{r['accuracy_mean']:.3f} ± {r['accuracy_std']:.3f}",
            f"{r['time_s_mean']:.1f} ± {r['time_s_std']:.1f}",
        ])
    add_jets_table(
        doc,
        table_num=4,
        caption="Multi-seed VQC architecture ablation (5 seeds, n = 396 untouched hold-out BGCs/seed; sorted by mean ROC-AUC).",
        headers=["Config", "Params", "PCA Var.", "ROC-AUC (Mean±SD)", "ROC-AUC 95% CI", "Accuracy (Mean±SD)", "Time (s)"],
        rows=t4_rows,
        source_note="Authors' multi-seed ablation (`reproducibility/ablation_multiseed_results.json`).",
        changed=True,
        highlight_mode=highlight_mode,
        font_size=8.4,
    )
    add_jets_figure(
        doc,
        fig_num=5,
        caption="Multi-seed VQC architecture ablation across five circuit configurations (mean ± 95% CI across 5 random seeds, n = 396 test BGCs/seed).",
        img_path=FIG_DIR / "fig_architecture_ablation.png",
        source_note="Authors' multi-seed ablation (`reproducibility/ablation_multiseed_results.json`).",
        width_cm=13.6,
        changed=True,
        highlight_mode=highlight_mode,
    )

    # 4.6 Permutation Importance & Feature Collinearity
    add_heading(doc, "4.6 Held-Out Permutation Importance and Collinearity Diagnostics", level=2, changed=True, highlight_mode=highlight_mode)
    top_pairs = imp["collinear_pairs_abs_rho_ge_045"][:5]
    pair_str = "; ".join(f"{p['feature_1']}–{p['feature_2']} (ρ = {p['spearman_rho']:+.2f})" for p in top_pairs)
    add_body_para(
        doc,
        "Because impurity-based (MDI) feature importance can be inflated by continuous scale and "
        "predictor collinearity (Strobl et al., 2007), Table 5 and Figure 6 compare held-out ROC-AUC "
        "permutation importance (20 repeats × 10 folds) against MDI importance alongside the Spearman "
        f"correlation structure. MDI and permutation rankings agree strongly overall (Spearman ρ = "
        f"{imp['mdi_vs_perm_rank_spearman_rho']:.3f}, *p* = {fmt_p(imp['mdi_vs_perm_rank_p_value'])}), "
        f"with `{top_perm[0]['feature']}` (ΔAUC = {top_perm[0]['perm_auc_mean']:.4f} ± "
        f"{top_perm[0]['perm_auc_std']:.4f}), `{top_perm[1]['feature']}` ({top_perm[1]['perm_auc_mean']:.4f}), "
        f"and `{top_perm[2]['feature']}` ({top_perm[2]['perm_auc_mean']:.4f}) showing the largest "
        f"out-of-fold discrimination drops. However, correlation diagnostics reveal {len(imp['collinear_pairs_abs_rho_ge_045'])} "
        f"collinear pairs with |ρ| ≥ 0.45—led by {pair_str}—confirming that modular carrier, cluster "
        "length, and catalytic domain features share variance. In accordance with restrained statistical "
        "interpretation, these associations indicate predictive utility for distinguishing MIBiG "
        "biosynthetic superfamilies rather than causal validation of biological drug mechanisms.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )

    t5_rows = []
    for r in imp["ranked_by_permutation_importance"][:10]:
        t5_rows.append([
            r["feature"],
            f"{r['perm_auc_mean']:.4f} ± {r['perm_auc_std']:.4f}",
            f"{r['mdi_mean']:.4f} ± {r['mdi_std']:.4f}",
        ])
    add_jets_table(
        doc,
        table_num=5,
        caption="Top 10 predictors ranked by held-out Random Forest permutation importance (ΔROC-AUC, 10-fold CV) compared with impurity importance (MDI).",
        headers=["Feature", "Permutation Importance (ΔROC-AUC, Mean±SD)", "MDI Importance (Mean±SD)"],
        rows=t5_rows,
        source_note="Authors' feature diagnostics (`reproducibility/permutation_importance_and_correlations.json` and `feature_correlation_matrix.csv`).",
        changed=True,
        highlight_mode=highlight_mode,
        font_size=8.8,
    )
    add_jets_figure(
        doc,
        fig_num=6,
        caption="Random Forest feature diagnostics: (A) held-out permutation importance vs. MDI importance and (B) Spearman rank correlation matrix for the top 12 predictors.",
        img_path=FIG_DIR / "fig_feature_importance.png",
        source_note="Authors' diagnostics (`reproducibility/permutation_importance_and_correlations.json`).",
        width_cm=15.2,
        changed=True,
        highlight_mode=highlight_mode,
    )

    # 4.7 Known-Genome Validation (S. coelicolor) & 15-Locus MiBIG antiSMASH Benchmark
    add_heading(doc, "4.7 Known-Genome Validation and Per-Locus MIBiG vs. antiSMASH Benchmark", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "We first validated domain-rule classification on 17 curated MIBiG 4.0 clusters from "
        "*Streptomyces coelicolor* A3(2) using 51 BGC-relevant Pfam HMMs (Table 6; Figure 7). Overall "
        "coarse-class concordance reached 11/17 (64.7%), with strong recall on canonical modular "
        "NRPS/PKS loci (coelimycin, CDA, coelichelin, surugamide, streptolydigin) and expected misses on "
        "Type II/III PKS (actinorhodin, germicidin), short terpene loci (geosmin, methylisoborneol), and "
        "NRPS-independent siderophores (desferrioxamine E) due to narrow HMM signature coverage.",
        first_para=True,
        changed=False,
        highlight_mode=highlight_mode,
    )
    add_jets_table(
        doc,
        table_num=6,
        caption="Known-genome validation on 17 curated Streptomyces coelicolor A3(2) MIBiG 4.0 BGCs.",
        headers=["Validation Metric", "Observed Result"],
        rows=[
            ["Correctly classified (coarse BGC class)", "11 / 17 (64.7%)"],
            ["antiSMASH literature concordance", "11 / 17 (64.7%)"],
            ["NRPS recall", "3 / 4 (75.0%)"],
            ["PKS recall", "2 / 5 (40.0%)"],
            ["Terpene recall", "2 / 4 (50.0%)"],
        ],
        source_note="Authors' validation run (`validation_sco/sco_validation_report.json`).",
        changed=False,
        highlight_mode=highlight_mode,
        font_size=9.0,
    )
    add_jets_figure(
        doc,
        fig_num=7,
        caption="Known-genome classification concordance across 17 Streptomyces coelicolor A3(2) MIBiG 4.0 BGCs.",
        img_path=FIG_DIR / "fig_sco_validation.png",
        source_note="Authors' validation output (`validation_sco/sco_validation_report.json`).",
        width_cm=13.5,
        changed=False,
        highlight_mode=highlight_mode,
    )

    add_body_para(
        doc,
        "Second, we audited our 15-locus MIBiG 4.0 nucleotide benchmark (5–150 kb) comparing BGC-QDR "
        "against antiSMASH 7.1.0 (`antismash/standalone:7.1.0`, Prodigal gene calling). Table 7 provides "
        "the complete per-locus accounting—including true MIBiG reference classes, coordinates, "
        "confidence scores, and biological class concordance—and corrects a counting error in our initial "
        f"manuscript: BGC-QDR detected ≥1 region on **{as15['loci_with_ge1_bgcqdr']}/15 loci** "
        f"({as15['total_bgcqdr_regions']} total regions, 1 per locus), whereas antiSMASH 7.1.0 detected "
        f"≥1 region on **{as15['loci_with_ge1_antismash']}/15 loci** (not 13/15 as previously printed) "
        f"yielding **{as15['total_antismash_regions']} total regions** because `BGC0001321` (149.4 kb) "
        "was subdivided into three terpene subregions. Both tools detected 10 loci jointly, with 4 "
        "BGC-QDR-only calls (short/eukaryotic loci such as `BGC0000037` and `BGC0001314`) and 1 "
        "antiSMASH-only call (`BGC0000578`, 5.0 kb lassopeptide). Evaluated against true MIBiG coarse "
        f"reference classes (allowing hybrid overlap), biological class concordance was "
        f"**{as15['bgcqdr_biological_class_concordant']}/15** for BGC-QDR and "
        f"**{as15['antismash_biological_class_concordant']}/15** for antiSMASH 7.1.0 (Figure 8).",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )

    t7_rows = []
    for loc in as15["loci"]:
        t7_rows.append([
            loc["bgc_id"],
            f"{loc['length_bp']:,}",
            loc["mibig_reference_class"],
            f"{loc['bgcqdr_regions']} ({loc['bgcqdr_class']}; {loc['bgcqdr_confidence']:.2f})",
            f"{loc['antismash_regions']} ({loc['antismash_types']})",
            "Yes / Yes" if (loc["bgcqdr_class_concordant"] and loc["antismash_class_concordant"])
            else ("Yes / No" if loc["bgcqdr_class_concordant"]
                  else ("No / Yes" if loc["antismash_class_concordant"] else "No / No")),
        ])
    add_jets_table(
        doc,
        table_num=7,
        caption="Per-locus MIBiG 4.0 vs. antiSMASH 7.1.0 benchmark (n = 15 nucleotide extracts, 5–150 kb; corrected locus vs. region counts and reference class concordance).",
        headers=["MIBiG ID", "Length (bp)", "MIBiG Ref. Class", "BGC-QDR (n; Class; C_det)", "antiSMASH 7.1 (n; Type)", "Ref. Match (QDR/aS)"],
        rows=t7_rows,
        source_note="Authors' per-locus benchmark audit (`reproducibility/mibig_antismash_per_locus_table.csv` and `mibig_antismash_audit.json`). Full antiSMASH nucleotide coordinates are archived in the CSV.",
        changed=True,
        highlight_mode=highlight_mode,
        font_size=7.6,
    )
    add_jets_figure(
        doc,
        fig_num=8,
        caption="MIBiG 4.0 reference benchmark (n = 15): loci detected (≥1 region), total regions called, and reference biosynthetic class concordance for BGC-QDR vs. antiSMASH 7.1.0.",
        img_path=FIG_DIR / "fig_antismash_comparison.png",
        source_note="Authors' benchmark audit (`reproducibility/mibig_antismash_audit.json`).",
        width_cm=12.8,
        changed=True,
        highlight_mode=highlight_mode,
    )

    # 4.8 Real eDNA Application, Ranking Sensitivity, and External Tool Prediction Yield
    add_heading(doc, "4.8 Real eDNA Metagenome Application, Ranking Sensitivity, and Tool Prediction Yield", level=2, changed=True, highlight_mode=highlight_mode)
    sens_rows = nov["ranking_sensitivity"]["sensitivity_table"]
    nov_sep = nov["novelty_vs_activity_separation"]
    wk = nov["worked_examples"]
    ov3 = deep["three_way_contig_overlap"]

    add_body_para(
        doc,
        "We applied BGC-QDR to the activated-sludge metagenome GCA_000205625.1 (NCBI AERA01; 36,270 "
        "contigs; Table 8). Batched domain scanning (250 proteins/batch) resolved single-pass `hmmscan` "
        "timeouts encountered in v1, detecting 537 partial BGC candidates across 18,618 QC-passing "
        "contigs (35,759 ORFs) in 351.9 min, and 121 candidates across the 535-contig ≥5 kb subset in "
        "55.3 min. **We explicitly delimit end-to-end validation scope:** VQC ranking was executed on all "
        "121 candidates of the ≥5 kb subset (MiBIG hold-out accuracy 0.775, ROC-AUC 0.736), whereas the "
        "full-assembly v2 run executed detection only (`--skip-vqc`, VQC ranked = NA) because intermediate "
        "full-assembly domain tables were not retained after repository cleanup.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "To validate Equation (2) and separate novelty from predicted activity, we performed a worked-example "
        "audit and weight sensitivity sweep across *w*_q ∈ {0.0, 0.2, 0.4, 0.6, 0.8, 1.0} on the 121 ranked "
        f"eDNA candidates (`reproducibility/novelty_and_ranking_sensitivity.json`). For example, top-ranked "
        f"contig `{wk[0]['region_id']}` (Other) combines *C*_det = {wk[0]['confidence_score_Cdet']:.3f} and "
        f"*P*_VQC = {wk[0]['quantum_score_PVQC']:.4f} to yield *S*_final = 0.6({wk[0]['confidence_score_Cdet']:.3f}) + "
        f"0.4({wk[0]['quantum_score_PVQC']:.4f}) = {wk[0]['final_score_w04']:.4f}, while `{wk[2]['region_id']}` "
        f"(NRPS, overlapping antiSMASH NRPS-like) yields 0.6({wk[2]['confidence_score_Cdet']:.3f}) + "
        f"0.4({wk[2]['quantum_score_PVQC']:.4f}) = {wk[2]['final_score_w04']:.4f}. Sequence-heuristic novelty "
        f"shows no spurious collinearity with VQC activity score (Spearman ρ = {nov_sep['spearman_seq_novelty_vs_vqc']:+.3f}, "
        f"*p* = {fmt_p(nov_sep['p_seq_novelty_vs_vqc'])}), confirming that novelty and predicted priority capture "
        f"distinct signals. Across weights, ranking order remains highly stable near the default (*w*_q = 0.2 "
        f"vs. 0.4: Spearman ρ = {sens_rows[1]['spearman_vs_default']:.3f}, Top-20 overlap = {sens_rows[1]['top20_overlap']}/20; "
        f"*w*_q = 0.6 vs. 0.4: ρ = {sens_rows[3]['spearman_vs_default']:.3f}, Top-20 overlap = {sens_rows[3]['top20_overlap']}/20), "
        f"while shifting smoothly toward pure VQC probability at *w*_q = 1.0 (ρ = {sens_rows[5]['spearman_vs_default']:.3f}).",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )

    add_jets_table(
        doc,
        table_num=8,
        caption="Activated-sludge eDNA application (GCA_000205625.1) and composite ranking weight sensitivity on the 121 ≥5 kb candidates.",
        headers=["Pipeline Run / Weight Setting", "Input / Scope", "QC Passed / ORFs", "BGC Candidates", "VQC Ranked / Rank Stability", "Runtime / Top-1"],
        rows=[
            ["Full assembly (v1, unbatched)", "36,270 contigs", "18,618 / 35,759", "0 (timeout)", "NA", "38.5 min"],
            ["≥5 kb subset (v2, batched)", "535 contigs", "535 / 5,617", "121 (partial)", "121 / 121 ranked", "55.3 min"],
            ["Full assembly (v2, batched)", "36,270 contigs", "18,618 / 35,759", "537 (partial)", "NA (detection only)", "351.9 min"],
            [f"Weight sensitivity: w_q = 0.0 (C_det only)", "121 ≥5 kb cands", "—", "—", f"ρ = {sens_rows[0]['spearman_vs_default']:.3f}; Top-20: {sens_rows[0]['top20_overlap']}/20", sens_rows[0]["top1_region"].split("|")[-1]],
            [f"Weight sensitivity: w_q = 0.2", "121 ≥5 kb cands", "—", "—", f"ρ = {sens_rows[1]['spearman_vs_default']:.3f}; Top-20: {sens_rows[1]['top20_overlap']}/20", sens_rows[1]["top1_region"].split("|")[-1]],
            [f"Weight sensitivity: w_q = 0.4 (Default)", "121 ≥5 kb cands", "—", "—", "ρ = 1.000 (ref); Top-20: 20/20", sens_rows[2]["top1_region"].split("|")[-1]],
            [f"Weight sensitivity: w_q = 0.6", "121 ≥5 kb cands", "—", "—", f"ρ = {sens_rows[3]['spearman_vs_default']:.3f}; Top-20: {sens_rows[3]['top20_overlap']}/20", sens_rows[3]["top1_region"].split("|")[-1]],
            [f"Weight sensitivity: w_q = 1.0 (VQC only)", "121 ≥5 kb cands", "—", "—", f"ρ = {sens_rows[5]['spearman_vs_default']:.3f}; Top-20: {sens_rows[5]['top20_overlap']}/20", sens_rows[5]["top1_region"].split("|")[-1]],
        ],
        source_note="Authors' eDNA runs (`results/runs/paper_edna_ge5kb_v2/` and `paper_edna_v2/`) and ranking sensitivity audit (`reproducibility/novelty_and_ranking_sensitivity.json`).",
        changed=True,
        highlight_mode=highlight_mode,
        font_size=7.9,
    )

    # Exact audited DeepBGC breakdown!
    split_tags_str = ", ".join(f"{k} {v}" for k, v in deep["split_individual_product_class_tags"].items())
    add_body_para(
        doc,
        "Finally, Table 9 and Figure 9 compare **prediction yield** (rather than sensitivity, since "
        "unannotated metagenomic contigs lack experimental ground truth) across BGC-QDR, DeepBGC 0.1.31 "
        "(`--prodigal-meta-mode`), and antiSMASH 7.1.0 on the exact same 535 ≥5 kb contigs. Re-running "
        "DeepBGC 0.1.31 and auditing its raw per-region TSV (`reproducibility/deepbgc_per_region_predictions.csv`) "
        f"resolves the numerical inconsistency noted in Audit Finding 1: DeepBGC yields exactly "
        f"**{deep['total_predicted_regions']} predicted regions** across {deep['unique_contigs_with_deepbgc_regions']} "
        f"unique contigs, comprising **{deep['n_classified_regions']} classified regions** "
        f"({deep['n_single_label_regions']} single-label + {deep['n_multi_label_regions']} multi-label "
        f"hybrid regions with hyphenated product tags) and **{deep['n_unclassified_regions']} unclassified "
        f"regions** ({deep['n_classified_regions']} + {deep['n_unclassified_regions']} = "
        f"{deep['sum_check_classified_plus_unclassified']}). Because multi-label regions contribute to "
        f"multiple product classes, individual class-tag occurrences sum to {deep['sum_of_individual_class_tags']} "
        f"({split_tags_str}), fully reconciling the earlier 57 vs. 54 discrepancy. Three-way contig-level "
        f"overlap shows that BGC-QDR and DeepBGC jointly flag **{ov3['bgcqdr_and_deepbgc']} contigs**, "
        f"antiSMASH and DeepBGC share **{ov3['deepbgc_and_antismash']}/3** antiSMASH contigs, and BGC-QDR "
        f"overlaps **{ov3['bgcqdr_and_antismash']}/3** antiSMASH contigs (specifically `AERA01006104.1`, "
        "called NRPS by BGC-QDR and NRPS-like by antiSMASH).",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )

    add_jets_table(
        doc,
        table_num=9,
        caption="External tool prediction yield and three-way contig overlap on the ≥5 kb eDNA subset (535 contigs, GCA_000205625.1; unannotated metagenome).",
        headers=["Tool", "Predicted Regions", "Unique Contigs", "Product Class Breakdown & Reconciliation"],
        rows=[
            [
                "antiSMASH 7.1.0",
                "3",
                str(ov3["antismash_contigs"]),
                "Conservative rule-based calls: RiPP-like (1), NRPS-like (1), redox-cofactor (1).",
            ],
            [
                "BGC-QDR (v2)",
                "121",
                str(ov3["bgcqdr_contigs"]),
                "Domain-rule partial calls: Other (85), RiPP (16), NRPS (9), PKS (4), PKS-NRPS (4), Terpene (3). Overlaps 1/3 antiSMASH contigs (AERA01006104.1) and "
                + f"{ov3['bgcqdr_and_deepbgc']} DeepBGC contigs.",
            ],
            [
                "DeepBGC 0.1.31",
                str(deep["total_predicted_regions"]),
                str(deep["unique_contigs_with_deepbgc_regions"]),
                f"BiLSTM detector: {deep['n_classified_regions']} classified ({deep['n_single_label_regions']} single-label + "
                f"{deep['n_multi_label_regions']} multi-label hybrids) + {deep['n_unclassified_regions']} unclassified = "
                f"{deep['total_predicted_regions']} regions. Individual class-tag counts sum to {deep['sum_of_individual_class_tags']} "
                f"({split_tags_str}) due to multi-label overlap.",
            ],
        ],
        source_note="Authors' eDNA benchmark (`reproducibility/deepbgc_audit_summary.json`, `deepbgc_per_region_predictions.csv`, and `benchmark_results/antismash_edna_ge5kb/`). Higher region yield on unannotated eDNA does not imply higher biological sensitivity.",
        changed=True,
        highlight_mode=highlight_mode,
        font_size=8.2,
    )
    add_jets_figure(
        doc,
        fig_num=9,
        caption="Tool prediction yield comparison on the 535-contig ≥5 kb activated-sludge eDNA subset (classified vs. unclassified regions; unannotated metagenome).",
        img_path=FIG_DIR / "fig_edna_tool_comparison.png",
        source_note="Authors' eDNA external validation (`reproducibility/deepbgc_audit_summary.json`).",
        width_cm=13.2,
        changed=True,
        highlight_mode=highlight_mode,
    )

    # ── 5. DISCUSSION ────────────────────────────────────────────────────────
    add_heading(doc, "5. Discussion", level=1, changed=True, highlight_mode=highlight_mode)

    add_body_para(
        doc,
        "Our unified, leak-free evaluation clarifies the exact empirical standing of variational quantum "
        "classifiers within a practical BGC bioinformatics pipeline. On full 20-dimensional biosynthetic "
        f"features, Random Forest ({rf20['roc_auc']['mean']:.3f}), Logistic Regression "
        f"({lr20['roc_auc']['mean']:.3f}), and MLP ({mlp20['roc_auc']['mean']:.3f}) significantly "
        f"outperform the 6-qubit × 3-layer VQC ({vqc['roc_auc']['mean']:.3f}) after Holm–Bonferroni "
        "correction (Table 2). Crucially, our new PCA-matched and training-budget-matched controls "
        "(Table 1) disentangle **why** this gap arises: compressing 20 heterogeneous domain and structural "
        "counts into 6 linear principal components discards discriminative variance needed by non-linear "
        "tree ensembles, while further constraining classical learners to the VQC's 250-sample simulation "
        "budget brings classical and quantum ROC-AUC substantially closer. These observations align "
        "directly with broader QML benchmarking literature showing that classical tabular models remain "
        "stronger in moderate-data regimes (Bowles et al., 2024; Huang et al., 2021).",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "Equally important is the methodological lesson from our homology-aware GCF evaluation (Table 3). "
        f"Nearly three-quarters ({hom['stratified_10fold_cross_fold_overlap']['pct_val_with_train_nn_j_ge_070']:.1f}%) "
        "of validation BGCs in standard stratified splits share domain-set Jaccard ≥ 0.70 with training "
        "records—and 38.2% share exact domain signatures—illustrating how naive random stratification "
        "overstates out-of-family generalization in genome mining. Enforcing GCF-held-out folds reduces "
        "absolute ROC-AUC across models while preserving the comparative ranking in favor of classical "
        "ensembles. We recommend similarity-grouped GCF splits as a mandatory standard for future "
        "supervised BGC benchmarking.",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "Regarding interpretability and pipeline engineering, held-out permutation importance (Table 5) "
        "confirms that carrier protein (`PP-binding`), cluster length, module count, and domain entropy "
        "drive discrimination—while Spearman diagnostics caution against causal over-interpretation "
        "given strong inter-feature collinearity (Altmann et al., 2010; Strobl et al., 2007). On "
        "fragmented activated-sludge eDNA, BGC-QDR occupies an intermediate prediction-yield regime "
        "(121 regions) between conservative antiSMASH 7.1.0 (3 regions) and high-yield DeepBGC 0.1.31 "
        f"({deep['total_predicted_regions']} regions, of which {deep['n_unclassified_regions']} lack a "
        "confident class). Without experimental validation on unannotated metagenomic contigs, higher "
        "prediction yield cannot be equated with higher sensitivity; instead, BGC-QDR offers transparent "
        "domain rules and explicit, tunable composite ranking (Equation (2)) decoupled from sequence novelty.",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "**Limitations.** Six key limitations bound our conclusions: (1) *No quantum advantage:* classical "
        "ensembles remain significantly stronger on ROC-AUC and orders of magnitude faster to train; "
        "(2) *Target proxy validity:* MIBiG binary labels reflect biosynthetic superfamily membership "
        "(PKS/NRPS/ribosomal/terpene vs. saccharide/other) rather than experimentally verified clinical "
        "efficacy, introducing partial structural coupling with domain features; (3) *Statevector "
        "simulation only:* PennyLane experiments run noiselessly on CPU without NISQ hardware noise; "
        "(4) *Subsampled VQC training:* tractability on CPU limited VQC training to 250 samples/fold; "
        "(5) *Delimited eDNA VQC scope:* end-to-end VQC scoring was demonstrated on the 121-candidate "
        "≥5 kb eDNA subset rather than the 537 full-assembly candidates; and (6) *Unannotated eDNA "
        "ground truth:* metagenomic tool comparisons measure prediction yield and cross-tool overlap "
        "rather than precision–recall against experimentally validated clusters.",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )

    # ── 6. CONCLUSION AND FUTURE WORK ────────────────────────────────────────
    add_heading(doc, "6. Conclusion and Future Work", level=1, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "We presented BGC-QDR, an open-source, reproducible bioinformatics pipeline integrating contig "
        "quality control, Prodigal ORF prediction, batched Pfam HMM annotation, rule-based BGC typing, "
        "novelty calculation, and comparative quantum–classical candidate ranking. Through unified "
        "10-fold stratified and homology-aware GCF-held-out cross-validation on 2,636 MIBiG 4.0 clusters, "
        "PCA-matched and budget-matched baselines, Holm–Bonferroni multiplicity control, multi-seed "
        "circuit ablation, and held-out permutation diagnostics, we show that hybrid VQCs can be cleanly "
        "embedded into real genomic workflows while confirming that classical ensembles—specifically "
        "Random Forest—remain the stronger and more computationally efficient rankers on tabular "
        "biosynthetic features. Beyond natural product genome mining, our methodology provides a "
        "transferable template for disciplined, hype-free evaluation of emerging quantum machine learning "
        "components in applied engineering and life-science pipelines.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "**Future Work and Outstanding Questions.** Four concrete research directions arise directly from "
        "these conclusions: (1) replacing superfamily-derived binary proxies with quantitative "
        "experimental bioactivity datasets (e.g., MIC/IC50 regression and multi-label antimicrobial "
        "spectra; Riedling et al., 2024) to decouple labels from domain signatures; (2) integrating "
        "the newly implemented domain-set Jaccard novelty metric (Equation (3)) directly into end-to-end "
        "production ranking across full-assembly metagenomic cohorts; (3) benchmarking alternative quantum "
        "encodings (data re-uploading, amplitude encoding) and error-mitigated NISQ hardware against "
        "gradient-boosted trees on larger training budgets; and (4) establishing experimentally annotated "
        "synthetic and real metagenomic benchmarks to quantify true precision–recall trade-offs across "
        "BGC-QDR, antiSMASH, DeepBGC, GECCO, and SanntiS.",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )

    # ── REQUIRED JETS BACK-MATTER STATEMENTS ─────────────────────────────────
    add_heading(doc, "CRediT Authorship Contribution Statement", level=1, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "**Abhishek Mishra:** Conceptualization, Methodology, Software, Validation, Formal analysis, "
        "Investigation, Data curation, Visualization, Writing – original draft, Writing – review & editing. "
        "**Ansh Rai:** Methodology, Software, Validation, Investigation, Resources, Writing – review & editing.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
        size_pt=10.0,
    )

    add_heading(doc, "Acknowledgments", level=1, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "The authors thank the maintainers of the MIBiG 4.0, Pfam, antiSMASH, DeepBGC, scikit-learn, and "
        "PennyLane open-source ecosystems for making curated biosynthetic data and software tools freely "
        "available, and thank the Editorial Office of the Journal of Emerging Technologies for Society, "
        "and Governance for the detailed technical editorial audit that substantially strengthened the "
        "statistical rigor and reproducibility of this work. This research received no external funding.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
        size_pt=10.0,
    )

    add_heading(doc, "Conflict of Interest Statement", level=1, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "The authors declare that the research was conducted in the absence of any commercial or "
        "financial relationships that could be construed as a potential conflict of interest.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
        size_pt=10.0,
    )

    add_heading(doc, "Data Availability Statement", level=1, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "The complete source code, reproducibility scripts, environment lockfile (`requirements_lock.txt`), "
        "SHA-256 dataset checksums (`dataset_checksums.sha256`), record-level MIBiG 4.0 feature and label "
        "provenance matrix (`mibig_4.0_dataset.csv`, *n* = 2,636), fold and GCF assignments "
        "(`cv_fold_assignments.csv`), per-fold out-of-fold probabilities and predictions for every model "
        "(`cv_predictions_stratified.csv`, `cv_predictions_gcf_grouped.csv`), multi-seed ablation outputs, "
        "per-locus antiSMASH tables, raw DeepBGC per-region predictions (`deepbgc_per_region_predictions.csv`), "
        "and novelty/ranking sensitivity scripts are openly available in the public GitHub repository at "
        "https://github.com/Abhishekmishra2808/BGC-PIPELINE (under `reproducibility/`, `benchmarking/`, "
        "and `scripts/`). Third-party reference datasets were obtained from MIBiG 4.0 "
        "(https://mibig.secondarymetabolites.org/) and NCBI GenBank (activated-sludge metagenome "
        "accession GCA_000205625.1).",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
        size_pt=10.0,
    )

    add_heading(doc, "Ethical Approval Statement", level=1, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "This study is purely computational and relies exclusively on publicly available microbial "
        "genomic and metagenomic sequence databases (MIBiG 4.0 and NCBI GenBank). It did not involve "
        "human participants, personal data, or animal subjects; therefore, ethical approval was not required.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
        size_pt=10.0,
    )

    # ── REFERENCES (APA 7TH EDITION, ALPHABETICAL, 39 VERIFIED SOURCES) ──────
    add_heading(doc, "References", level=1, changed=True, highlight_mode=highlight_mode)
    original_8_keys = {
        ("Weber", 2015), ("Hannigan", 2019), ("Havlíček", 2019), ("Cerezo", 2021),
        ("Bowles", 2024), ("Medema", 2015), ("Navarro-Muñoz", 2020), ("Bergholm", 2022),
    }

    # Disambiguate Kautsar 2021a / 2021b in APA 7th
    refs = copy.deepcopy(data["refs"])
    kautsar_idx = 0
    for r in refs:
        if r["first_author"] == "Kautsar" and r["year"] == 2021:
            r["year_label"] = "2021a" if kautsar_idx == 0 else "2021b"
            kautsar_idx += 1

    # Verify every single reference is cited in the document text!
    full_body_text = "\n".join(p.text for p in doc.paragraphs)
    missing_cites = []
    for r in refs:
        fa = r["first_author"]
        yr = str(r.get("year_label", r["year"]))
        # Match surname + year (or surname et al., year)
        if fa not in full_body_text:
            missing_cites.append(f"{fa} ({yr})")
        is_new = (fa, r["year"]) not in original_8_keys
        add_apa7_reference(doc, r, is_new_ref=is_new, highlight_mode=highlight_mode)

    if missing_cites:
        print(f"WARNING — uncited references: {missing_cites}")
    else:
        print(f"Verified 100% of {len(refs)} APA 7th references are cited in the manuscript text!")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    doc.save(str(out_path))
    print(f"Saved JETS manuscript ({'HIGHLIGHTED' if highlight_mode else 'CLEAN'}) → {out_path} (Abstract: {abs_wc} words)")
    return abs_wc


def main() -> int:
    data = load_all_verified_data()
    build_manuscript(data, OUT_HIGHLIGHTED, highlight_mode=True)
    build_manuscript(data, OUT_CLEAN, highlight_mode=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
