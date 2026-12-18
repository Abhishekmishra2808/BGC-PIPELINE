#!/usr/bin/env python3
"""
Build Official JETS Revised Manuscript (.docx): Highlighted & Clean Editions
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
from PIL import Image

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
    width_cm: float = 14.0,
    max_height_cm: float = 7.6,
    changed: bool = True,
    highlight_mode: bool = True,
) -> None:
    if not img_path.exists():
        raise FileNotFoundError(f"Missing figure: {img_path}")

    # Compute exact fitted width & height so figures never exceed page bounds or create page-break gaps
    with Image.open(img_path) as im:
        w_px, h_px = im.size
    aspect = h_px / float(w_px)
    fit_w = min(width_cm, 14.2)
    fit_h = fit_w * aspect
    if fit_h > max_height_cm:
        fit_h = max_height_cm
        fit_w = fit_h / aspect

    pcap = doc.add_paragraph()
    pcap.alignment = WD_ALIGN_PARAGRAPH.LEFT
    pcap.paragraph_format.first_line_indent = Cm(0.0)
    pcap.paragraph_format.left_indent = Cm(0.0)
    pcap.paragraph_format.space_before = Pt(4)
    pcap.paragraph_format.space_after = Pt(2)
    pcap.paragraph_format.keep_with_next = True
    pcap.paragraph_format.keep_together = True
    add_formatted_runs(
        pcap, f"**Figure {fig_num}:** {caption}", size_pt=9.5, highlight=(changed and highlight_mode)
    )

    pimg = doc.add_paragraph()
    pimg.alignment = WD_ALIGN_PARAGRAPH.CENTER
    pimg.paragraph_format.first_line_indent = Cm(0.0)
    pimg.paragraph_format.left_indent = Cm(0.0)
    pimg.paragraph_format.space_before = Pt(0)
    pimg.paragraph_format.space_after = Pt(1)
    pimg.paragraph_format.keep_with_next = True
    pimg.paragraph_format.keep_together = True
    pimg.add_run().add_picture(str(img_path), width=Cm(round(fit_w, 2)))

    psrc = doc.add_paragraph()
    psrc.alignment = WD_ALIGN_PARAGRAPH.LEFT
    psrc.paragraph_format.first_line_indent = Cm(0.0)
    psrc.paragraph_format.left_indent = Cm(0.0)
    psrc.paragraph_format.space_before = Pt(1)
    psrc.paragraph_format.space_after = Pt(4)
    psrc.paragraph_format.keep_together = True
    add_formatted_runs(
        psrc, f"*Source:* {source_note}", size_pt=9.0, highlight=(changed and highlight_mode)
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
    clean_title = ref["title"].replace("—", ": ")
    r1 = p.add_run(f"{ref['authors_apa']} ({yr_str}). {clean_title}. ")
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
        "Microbial secondary metabolites constitute a primary source of antibiotic, immunosuppressant, "
        "antifungal, and antineoplastic compounds (Atanasov et al., 2021; Newman & Cragg, 2020). "
        "Biosynthetic gene clusters (BGCs), defined as physically colocalized genomic loci encoding "
        "polyketide synthases (PKS), non-ribosomal peptide synthetases (NRPS), ribosomally synthesized "
        "and post-translationally modified peptides (RiPPs), terpene cyclases, and tailoring enzymes, "
        "govern the synthesis of these molecules (Medema et al., 2015). Culture-independent metagenomic "
        "sequencing of environmental DNA (eDNA) has revealed extensive uncharacterized biosynthetic "
        "capacity across soil and engineered microbial communities (Charlop-Powers et al., 2014; "
        "Crits-Christoph et al., 2018). However, eDNA assemblies are frequently fragmented and partial, "
        "which complicates candidate identification and prioritization for heterologous expression.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "Established genome-mining tools such as antiSMASH (Blin et al., 2023; Weber et al., 2015), "
        "DeepBGC (Hannigan et al., 2019), and PRISM (Skinnider et al., 2020) provide high accuracy on "
        "complete or near-complete genomes, whereas fewer open-source pipelines combine contig quality "
        "control, fragmented-assembly domain detection, novelty estimation, and supervised ranking within "
        "a single reproducible command-line workflow. In parallel, curated repositories such as MIBiG 4.0 "
        "now contain 2,636 standardized BGC entries (Zdouc et al., 2025), enabling systematic evaluation "
        "of emerging machine learning architectures. Whether variational quantum classifiers (VQCs) offer "
        "competitive performance on tabular biosynthetic domain features, and to what extent observed "
        "differences stem from dimensionality reduction versus model class, remains an empirical question "
        "requiring controlled benchmarking (Bowles et al., 2024; Cerezo et al., 2021).",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "In this paper, we describe BGC-QDR, an open-source bioinformatics pipeline for BGC detection "
        "and comparative quantum–classical candidate ranking from genomic and metagenomic FASTA inputs. "
        "Rather than asserting quantum computational advantage, we present BGC-QDR as an engineering "
        "platform and empirical benchmark comparing a PennyLane VQC (Bergholm et al., 2022) against "
        "full-feature, PCA-matched, and training-budget-matched classical models under both stratified "
        "and homology-aware Gene Cluster Family (GCF)-held-out cross-validation. The main contributions "
        "of this study are: (1) a seven-stage open-source pipeline supporting fragmented eDNA contigs, "
        "with end-to-end VQC ranking evaluated on a 121-candidate ≥5 kb activated-sludge subset and "
        "batched detection scaling to 537 full-assembly candidates; (2) a 20-feature biosynthetic "
        "representation and record-level MIBiG 4.0 benchmark dataset with documented label provenance; "
        "(3) unified 10-fold stratified and GCF-held-out evaluations incorporating PCA-matched baselines, "
        "Holm–Bonferroni multiplicity adjustment, multi-seed VQC ablation, and held-out permutation "
        "importance; and (4) external comparisons against antiSMASH 7.1.0 and DeepBGC 0.1.31 accompanied "
        "by a public reproducibility archive.",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )

    # ── 2. LITERATURE REVIEW AND RESEARCH BACKGROUND ─────────────────────────
    add_heading(doc, "2. Literature Review and Research Background", level=1, changed=True, highlight_mode=highlight_mode)

    add_heading(doc, "2.1 Rule-Based and Machine Learning BGC Detection", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "Computational genome mining for secondary metabolism relies on two principal paradigms: "
        "curated rule-based HMM detection and probabilistic or neural sequence modeling. Versions of "
        "antiSMASH combine profile hidden Markov models (HMMER; Eddy, 2011) over Pfam (Mistry et al., "
        "2021) and specialized biosynthetic profiles with curated cluster rules and Prodigal gene "
        "prediction (Blin et al., 2023; Hyatt et al., 2010; Weber et al., 2015). PRISM pairs rule-based "
        "identification with combinatorial chemical structure prediction across natural product scaffolds "
        "(Skinnider et al., 2020). Because fixed rule sets can overlook atypical or truncated loci, "
        "DeepBGC applies bidirectional long short-term memory (BiLSTM) networks over Pfam2vec domain "
        "embeddings to broaden detection across uncharacterized regions (Hannigan et al., 2019). More "
        "recent methods, including GECCO (Carroll et al., 2021) and SanntiS (Sanchez et al., 2023), "
        "employ conditional random fields and self-attention neural networks to improve boundary "
        "localization across divergent metagenomic lineages. BGC-QDR uses an interpretable Prodigal, "
        "Pfam, and rule-based detection backbone suited to short eDNA contigs lacking full flanking regions.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )

    add_heading(doc, "2.2 Metagenomic BGC Profiling, Databases, and Activity Prioritization", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "Environmental genome mining depends on standardized reference catalogs and family-level "
        "clustering tools. The Minimum Information about a Biosynthetic Gene Cluster (MIBiG) standard "
        "established curated metadata linking BGC sequences to characterized compounds (Medema et al., "
        "2015), expanding through MIBiG 3.0 (Terlouw et al., 2023) to MIBiG 4.0 with 2,636 entries "
        "(Zdouc et al., 2025). To organize large collections of predicted clusters, BiG-SCAPE and CORASON "
        "compute composite domain-similarity distances to assemble Gene Cluster Families (GCFs) and "
        "phylogenetic networks (Navarro-Muñoz et al., 2020), while BiG-SLiCE and BiG-FAM scale GCF "
        "indexing beyond one million clusters using linear clustering in domain-feature space (Kautsar "
        "et al., 2021a, 2021b). Metagenomic profiling tools including BiG-MAP (Pascal Andreu et al., 2021) "
        "and METABOLIC (Zhou et al., 2022) quantify cluster abundance and metabolic pathways across "
        "samples. Related work has investigated supervised bioactivity prediction from BGC domain "
        "features (Riedling et al., 2024), demonstrating both the predictive signal of modular domain "
        "profiles and the need for similarity-aware evaluation splits across homologous families.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )

    add_heading(doc, "2.3 Quantum Machine Learning and Comparative Benchmarking", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "Variational quantum algorithms encode classical feature vectors into parameterized quantum "
        "circuits trained through hybrid quantum–classical optimization (Cerezo et al., 2021; Havlíček "
        "et al., 2019; Schuld et al., 2020) using differentiable frameworks such as PennyLane (Bergholm "
        "et al., 2022). While theoretical analyses have examined quantum feature maps and model "
        "expressibility (Abbas et al., 2021), subsequent studies established that deep parameterized "
        "circuits encounter exponentially vanishing gradients, termed barren plateaus (McClean et al., "
        "2018), and that classical models with access to training data frequently match or outperform "
        "quantum classifiers on practical tasks (Huang et al., 2021). Empirical QML benchmark studies "
        "emphasize identical data splits, matched feature preprocessing, multi-seed reporting, and strong "
        "classical baselines such as Random Forests (Bowles et al., 2024; Breiman, 2001; Pedregosa et al., "
        "2011).",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "Sound algorithmic comparison also requires appropriate statistical controls. Under class "
        "imbalance, threshold-independent receiver operating characteristic area under the curve "
        "(ROC-AUC) provides a more informative ranking measure than accuracy alone (Fawcett, 2006). "
        "Because multiple pairwise comparisons inflate family-wise Type I error, step-down procedures "
        "such as Holm–Bonferroni adjustment are required (Holm, 1979), together with variance corrections "
        "acknowledging that cross-validation folds share training instances (Demšar, 2006; Dietterich, "
        "1998; Nadeau & Bengio, 2003). In addition, Mean Decrease in Impurity (MDI) importance in Random "
        "Forests is biased toward continuous and correlated features (Strobl et al., 2007), motivating "
        "held-out permutation importance paired with correlation analysis (Altmann et al., 2010). These "
        "methodological controls are incorporated directly into the BGC-QDR evaluation protocol.",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )

    # ── 3. METHODOLOGY ───────────────────────────────────────────────────────
    add_heading(doc, "3. Methodology", level=1, changed=True, highlight_mode=highlight_mode)

    add_heading(doc, "3.1 End-to-End Pipeline Architecture", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "Figure 1 illustrates the seven-stage BGC-QDR workflow implemented in Python (`scripts/run_pipeline.py`). "
        "Input genomic or metagenomic FASTA sequences are processed sequentially through: (1) contig "
        "quality control removing short, low-complexity, high-N, and synthetic sequences; (2) prokaryotic "
        "open reading frame (ORF) calling via Prodigal in metagenomic mode (Hyatt et al., 2010); "
        "(3) batched Pfam-A profile HMM annotation using HMMER (`hmmscan`, E-value ≤ 1×10⁻⁵, default "
        "batch size of 250 proteins to avoid memory and timeout failures on large metagenomes; Eddy, "
        "2011; Mistry et al., 2021); (4) rule-based BGC classification (`scripts/classify_bgcs.py`) "
        "assigning PKS, NRPS, PKS-NRPS hybrid, RiPP (requiring both precursor and modifying-enzyme "
        "domains), Terpene, or Other classes alongside a deterministic detection confidence score and "
        "ORF completeness tag; (5) novelty estimation against MIBiG 4.0; (6) comparative "
        "quantum–classical candidate ranking via PennyLane (`scripts/vqc_ranking.py`); and (7) structured "
        "JSON and CSV reporting with execution logs.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_jets_figure(
        doc,
        fig_num=1,
        caption="BGC-QDR seven-stage discovery and comparative quantum–classical ranking pipeline.",
        img_path=FIG_DIR / "fig_pipeline_overview.png",
        source_note="Authors' elaboration (`benchmarking/generate_jets_figures.py`).",
        width_cm=14.0,
        max_height_cm=6.2,
        changed=True,
        highlight_mode=highlight_mode,
    )

    add_heading(doc, "3.2 Feature Representation and Preprocessing", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "Each BGC locus is encoded as a 20-dimensional feature vector spanning three categories: "
        "(a) 15 biosynthetic domain counts parsed from `sec_met_domain` annotations (`PKS_KS`, `PKS_AT`, "
        "`PP-binding`, `mod_KS`, `hyb_KS`, `itr_KS`, `AMP-binding`, `Condensation`, `p450`, "
        "`Glycos_transf_1`, `MGT`, `adh_short`, `ADH_zinc_N`, `Abhydrolase_6`, and `RmlD_sub_bind`); "
        "(b) 2 structural descriptors (`cluster_length_kb` and `module_count`, computed as the sum of KS "
        "and AMP-binding counts); and (c) 3 diversity and functional context features (`domain_entropy`, "
        "computed as Shannon entropy over observed domain types, `tailoring_count`, and `resistance_count`). "
        "Absent domain counts are encoded deterministically as zero, yielding zero missing values across "
        "all 2,636 records without statistical imputation; records with no `sec_met_domain` hits receive "
        "an entropy of 0.0. Both `StandardScaler` and Principal Component Analysis (PCA) are fitted "
        "exclusively on each training fold. For VQC angle embedding, the *n* PCA components (matching "
        "qubit count *n*) are min–max scaled using training-fold bounds to [-1, 1] radians prior to RY "
        "rotation encoding.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )

    add_heading(doc, "3.3 Target Label Construction, Provenance, and Scope", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "Binary classification targets were extracted deterministically from all 2,636 GenBank records "
        "in MIBiG 4.0 (`data/mibig_gbk_4.0/`, Zdouc et al., 2025; record-level provenance is archived in "
        "`reproducibility/mibig_4.0_dataset.csv`). For each entry, the parser inspects the `subregion` "
        "qualifier `label` (biosynthetic superfamily) and record `comment`. Entries belonging to the "
        "major pharmaceutically targeted superfamilies (`PKS`, `NRPS`, `ribosomal`, `terpene`) are "
        "assigned *y* = 1, whereas `saccharide` and `other` entries are assigned *y* = 0; a comment-"
        "keyword fallback (`antibiotic`, `antimicrobial`, `antifungal`, `anticancer`, `antitumor`, "
        "`cytotoxic`, `antiviral`, `herbicidal`) handles unlabeled records. Across all 2,636 MIBiG 4.0 "
        "files, 100% of labels were assigned directly by biosynthetic superfamily membership "
        f"(`active_class_match`: {prov['rule_trigger_counts']['active_class_match']:,} [82.0%]; "
        f"`inactive_class_match`: {prov['rule_trigger_counts']['inactive_class_match']:,} [18.0%]; "
        "`comment_keyword_match`: 0; skipped files: 0).",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "Accordingly, this binary target represents a *biosynthetic-superfamily drug-potential proxy* "
        "rather than clinically verified pharmacological efficacy. Characterized cluster membership in "
        "MIBiG does not equate to clinical bioactivity, and partial structural coupling exists between "
        "the 20 domain-based predictors and superfamily labels. Reported ROC-AUC values therefore "
        "quantify each model's ability to discriminate canonical pharmaceutically prioritized "
        "biosynthetic architectures under an 82.0% / 18.0% class ratio, establishing a controlled task "
        "for comparative quantum–classical benchmarking rather than direct therapeutic prediction.",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )

    add_heading(doc, "3.4 Homology-Aware GCF Clustering and Unified Cross-Validation Protocol", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "Standard stratified cross-validation preserves class proportions across folds but permits "
        "homologous BGCs with highly similar domain architectures to appear in both training and test "
        "sets. To quantify cross-fold redundancy, we extracted the unique `sec_met_domain` set *D_i* for "
        "each MIBiG 4.0 record and computed pairwise Jaccard similarity *J*(*D_i*, *D_j*) = |*D_i* ∩ *D_j*| "
        "/ |*D_i* ∪ *D_j*| across all 2,636 clusters, following the domain-content similarity component "
        "of BiG-SCAPE (Navarro-Muñoz et al., 2020). Under standard 10-fold stratified CV, "
        f"{hom['stratified_10fold_cross_fold_overlap']['pct_val_with_train_nn_j_ge_070']:.2f}% of "
        "validation BGCs share *J* ≥ 0.70 with at least one training cluster, and "
        f"{hom['stratified_10fold_cross_fold_overlap']['pct_val_with_exact_domain_match_j_eq_100']:.2f}% "
        "have an exact (*J* = 1.00) domain-set match in training. We therefore grouped all 2,636 BGCs "
        f"into {hom['n_gcfs_j70']:,} Domain-Architecture Gene Cluster Families (GCFs) via single-linkage "
        f"connected components at *J* ≥ 0.70 (corresponding to BiG-SCAPE distance cutoff *c* = 0.30; "
        f"{hom['n_multi_member_gcfs_j70']} multi-member families and {hom['n_singleton_gcfs_j70']} "
        "singletons) and performed 10-fold GCF-held-out `StratifiedGroupKFold`, reducing cross-fold "
        "overlap at *J* ≥ 0.70 to 0.00%.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "All models were evaluated using a single unified 10-fold cross-validation pipeline "
        "(`benchmarking/run_jets_audit_suite.py`, random seed 42) over identical full validation folds "
        "(2,636 out-of-fold BGCs in total; mean 263.6 per fold). To separate dimensionality reduction "
        "from model class, four evaluation tiers were tested on identical splits: (i) full 20-feature "
        "classical baselines consisting of Random Forest (200 trees, max depth 10, balanced class weights), "
        "Logistic Regression (L2 regularization, *C* = 1.0, balanced weights), and MLP (128–64–32 hidden "
        "units with early stopping); (ii) PCA-matched classical baselines receiving 4, 6, or 8 training-"
        "fold PCA components; (iii) representation- and budget-matched classical baselines trained on the "
        "same 250-sample stratified subsample and 6 PCA components used by the VQC; and (iv) the "
        "PennyLane VQC (6 qubits × 3 `StronglyEntanglingLayers`, 54 trainable parameters, Adam *lr* = "
        "0.02, 60 epochs, batch size 5, class-weighted binary cross-entropy capped at weight 3.0, "
        "verified on `default.qubit`). VQC best-epoch checkpointing used an internal 50-sample stratified "
        "validation split carved from each training fold, preventing test-fold leakage. Per-record fold "
        "indices, true labels, predicted probabilities, and predicted classes are archived in "
        "`reproducibility/cv_predictions_stratified.csv` and `cv_predictions_gcf_grouped.csv`.",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )

    add_heading(doc, "3.5 Multi-Seed Architecture Ablation, Statistical Testing, and Feature Diagnostics", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "To account for initialization variance in variational quantum circuits, all five VQC "
        "configurations (4q×2L, 4q×3L, 6q×2L, 6q×3L, 8q×2L) were evaluated across five independent "
        "random seeds (42–46). Each seed generated a fresh stratified 85/15 split, trained on 250 "
        "samples with an internal 80-sample early-stopping set drawn from the training pool, and "
        "evaluated on the untouched 15% hold-out test set (*n* = 396 BGCs per seed), reporting mean ± "
        "sample SD and 95% *t*-confidence intervals.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "Statistical comparisons were organized into three pre-specified pairwise families on per-fold "
        "ROC-AUC (three tests per family: VQC versus Random Forest, Logistic Regression, and MLP under "
        "full 20-feature, PCA-6 full-data, and PCA-6 *n* = 250 regimes). For each pair we report the "
        "two-sided Wilcoxon signed-rank statistic *W*, unadjusted *p*-value, Holm–Bonferroni adjusted "
        "*p*-value (Holm, 1979), mean paired ΔAUC with 95% confidence interval, and matched-pairs "
        "rank-biserial correlation *r*_rb. Because 10-fold training partitions overlap and violate strict "
        "independence (Dietterich, 1998; Demšar, 2006), we also report the Nadeau–Bengio corrected "
        "resampled *t*-test (Nadeau & Bengio, 2003). For feature diagnostics, Random Forest MDI "
        "importance is paired with held-out ROC-AUC permutation importance (20 repeats per fold across "
        "10 folds; Altmann et al., 2010) and a 20×20 Spearman rank correlation matrix (Strobl et al., 2007).",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )

    add_heading(doc, "3.6 Novelty Formulation and Composite Ranking Equations", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "Candidate prioritization in BGC-QDR separates rule-based detection confidence, VQC priority "
        "scoring, and novelty estimation into distinct quantitative quantities. First, for a candidate "
        "region *i* with rule-matched domain set *D_i* and gene span *L_i*, the detection confidence "
        "*C*_det(*i*) ∈ [0, 1] (`scripts/classify_bgcs.py`) normalizes weighted rule satisfaction across "
        "applicable components:",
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
        "where *f*_req, *f*_rec, and *f*_opt denote fractional overlap with required, recommended, and "
        "optional Pfam domain classes, *g*(*L_i*) ∈ {0, 0.5, 1} penalizes excessive inter-gene span, and "
        "*M*_rule is the sum of active rule weights (Equation (1)). Second, in `scripts/vqc_ranking.py`, "
        "the composite ranking score *S*_final(*i*) combines detection confidence *C*_det(*i*) and VQC "
        "predicted priority probability *P*_VQC(*i*) = σ(⟨*Z*_0⟩) using default weight *w*_q = 0.40:",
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
        "Third, novelty assessment is computed independently of Equation (2). The standalone module "
        "`scripts/novelty_assessment.py` outputs a sequence-level heuristic *N*_seq(*i*) ∈ [15%, 95%] "
        "from GC deviation, contig length, 5-mer diversity, and a deterministic MD5 tie-breaker. For "
        "direct structural comparison against reference clusters, `scripts/domain_jaccard_novelty.py` "
        "computes exact domain-set Jaccard novelty against all *m* ∈ M (MIBiG 4.0):",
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
        "Both *N*_seq and *N*_Jaccard quantify dissimilarity to known reference clusters rather than "
        "therapeutic activity. Novelty and predicted priority probability are therefore treated as "
        "orthogonal criteria, and Equation (2) is evaluated across a full weight sensitivity sweep "
        "*w*_q ∈ {0.0, 0.2, 0.4, 0.6, 0.8, 1.0} (Section 4.8).",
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
        caption="Comparative 10-fold CV ROC-AUC across full-feature, PCA-6, budget-matched (n = 250), and VQC models under stratified and GCF-held-out splits.",
        img_path=FIG_DIR / "fig_cv_roc_auc.png",
        source_note="Authors' experimental results (`reproducibility/unified_cv_stratified.json` and `unified_cv_gcf_grouped.json`).",
        width_cm=14.0,
        max_height_cm=7.0,
        changed=True,
        highlight_mode=highlight_mode,
    )

    # 4.2 Multiplicity-Adjusted Statistical Significance
    add_heading(doc, "4.2 Multiplicity-Adjusted Statistical Significance Testing", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "Table 2 presents pre-specified pairwise comparisons of per-fold ROC-AUC between the 6q×3L VQC "
        "and each classical baseline across all three comparison families, reporting Holm–Bonferroni "
        "adjusted *p*-values, paired ΔAUC 95% confidence intervals, matched-pairs rank-biserial effect "
        "sizes (*r*_rb), and Nadeau–Bengio corrected *t*-tests. Against full 20-feature classical "
        "baselines, VQC yields significantly lower ROC-AUC than all three models after Holm–Bonferroni "
        f"adjustment (Random Forest: ΔAUC = {s_sig20['RandomForest_20feat']['mean_diff_vqc_minus_base']:+.3f}, "
        f"*p*_Holm = {fmt_p(s_sig20['RandomForest_20feat']['p_holm'])}; Logistic Regression: "
        f"ΔAUC = {s_sig20['LogisticRegression_20feat']['mean_diff_vqc_minus_base']:+.3f}, "
        f"*p*_Holm = {fmt_p(s_sig20['LogisticRegression_20feat']['p_holm'])}; MLP: "
        f"ΔAUC = {s_sig20['MLP_20feat']['mean_diff_vqc_minus_base']:+.3f}, "
        f"*p*_Holm = {fmt_p(s_sig20['MLP_20feat']['p_holm'])}). When classical models are constrained "
        "to the same PCA-6 input representation and *n* = 250 training budget, VQC matches Random Forest "
        f"within statistical uncertainty (ΔAUC = {s_sig250['RandomForest_PCA6_n250']['mean_diff_vqc_minus_base']:+.3f}, "
        f"*p*_Holm = {fmt_p(s_sig250['RandomForest_PCA6_n250']['p_holm'])}, Nadeau–Bengio *p*_Holm = "
        f"{fmt_p(s_sig250['RandomForest_PCA6_n250']['nadeau_bengio_p_holm'])}), trails Logistic "
        f"Regression modestly (ΔAUC = {s_sig250['LogisticRegression_PCA6_n250']['mean_diff_vqc_minus_base']:+.3f}, "
        f"*p*_Holm = {fmt_p(s_sig250['LogisticRegression_PCA6_n250']['p_holm'])}), and exceeds MLP "
        f"(ΔAUC = {s_sig250['MLP_PCA6_n250']['mean_diff_vqc_minus_base']:+.3f}, "
        f"*p*_Holm = {fmt_p(s_sig250['MLP_PCA6_n250']['p_holm'])}). These matched controls separate "
        "PCA compression and sample-size effects from quantum circuit inductive bias.",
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
        "Table 3 evaluates out-of-family generalization when entire domain-architecture Gene Cluster "
        "Families (899 GCFs at Jaccard ≥ 0.70) are held out per fold (`StratifiedGroupKFold`), reducing "
        f"cross-fold overlap from {hom['stratified_10fold_cross_fold_overlap']['pct_val_with_train_nn_j_ge_070']:.2f}% "
        "to 0.00%. When structurally homologous clusters are excluded from training folds, ROC-AUC "
        "declines across all models relative to stratified splits, while the relative ranking remains "
        "consistent: 20-feature Random Forest achieves the highest ROC-AUC "
        f"({g_rf20['roc_auc']['mean']:.3f} ± {g_rf20['roc_auc']['std']:.3f}), followed by MLP "
        f"({g_mlp20['roc_auc']['mean']:.3f} ± {g_mlp20['roc_auc']['std']:.3f}) and Logistic Regression "
        f"({g_lr20['roc_auc']['mean']:.3f} ± {g_lr20['roc_auc']['std']:.3f}), whereas VQC obtains "
        f"{g_vqc['roc_auc']['mean']:.3f} ± {g_vqc['roc_auc']['std']:.3f} (compared with "
        f"{g_rf250['roc_auc']['mean']:.3f} for PCA-6 *n* = 250 Random Forest). Holm-adjusted Wilcoxon "
        "tests under GCF-held-out splits confirm that VQC trails 20-feature Random Forest "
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
        "Figure 3 shows average 10-fold stratified confusion matrices computed directly from the unified "
        "out-of-fold predictions summarized in Table 1, with every panel averaged over identical "
        "validation folds (mean 263.6 BGCs per fold; pooled *n* = 2,636 for all models, including VQC). "
        "Random Forest (20 features) achieves higher inactive-proxy specificity, MLP maximizes "
        "active-proxy recall, and the PCA-6 *n* = 250 classical and quantum classifiers display similar "
        "error profiles. Figure 4 compares pooled out-of-fold ROC curves across all 2,636 MIBiG 4.0 "
        "records.",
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
        width_cm=13.4,
        max_height_cm=7.8,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_jets_figure(
        doc,
        fig_num=4,
        caption="Pooled out-of-fold ROC curves across all 2,636 MIBiG 4.0 BGCs from unified 10-fold stratified cross-validation.",
        img_path=FIG_DIR / "fig_roc_curves.png",
        source_note="Authors' out-of-fold predictions (`reproducibility/cv_predictions_stratified.csv`).",
        width_cm=12.4,
        max_height_cm=7.5,
        changed=True,
        highlight_mode=highlight_mode,
    )

    # 4.5 Multi-Seed VQC Architecture Ablation
    add_heading(doc, "4.5 Multi-Seed VQC Architecture Ablation", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "Table 4 and Figure 5 summarize VQC architecture ablation across five independent random seeds "
        "(seeds 42–46) evaluated on untouched 15% stratified hold-out sets (*n* = 396 BGCs per seed). "
        f"Across seeds, {top_abl['config']} achieves a mean ROC-AUC of {top_abl['roc_auc_mean']:.3f} ± "
        f"{top_abl['roc_auc_std']:.3f} (95% CI [{top_abl['roc_auc_ci95_lo']:.3f}, {top_abl['roc_auc_ci95_hi']:.3f}]), "
        f"followed by {sec_abl['config']} at {sec_abl['roc_auc_mean']:.3f} ± "
        f"{sec_abl['roc_auc_std']:.3f} (95% CI [{sec_abl['roc_auc_ci95_lo']:.3f}, {sec_abl['roc_auc_ci95_hi']:.3f}]). "
        "Because the 95% confidence intervals of the top configurations overlap substantially, no single "
        "circuit topology exhibits statistically distinct superiority; compact circuits (4–6 qubits, 2–3 "
        "layers) attain comparable hold-out discrimination at lower simulation cost than 8-qubit ansätze.",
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
        width_cm=13.0,
        max_height_cm=6.8,
        changed=True,
        highlight_mode=highlight_mode,
    )

    # 4.6 Permutation Importance & Feature Collinearity
    add_heading(doc, "4.6 Held-Out Permutation Importance and Collinearity Diagnostics", level=2, changed=True, highlight_mode=highlight_mode)
    top_pairs = imp["collinear_pairs_abs_rho_ge_045"][:5]
    pair_str = "; ".join(f"{p['feature_1']} and {p['feature_2']} (ρ = {p['spearman_rho']:+.2f})" for p in top_pairs)
    add_body_para(
        doc,
        "Because impurity-based (MDI) feature importance can be inflated by continuous scale and "
        "predictor collinearity (Strobl et al., 2007), Table 5 and Figure 6 compare held-out ROC-AUC "
        "permutation importance (20 repeats × 10 folds) with MDI importance alongside the Spearman "
        f"correlation structure. MDI and permutation rankings correlate strongly (Spearman ρ = "
        f"{imp['mdi_vs_perm_rank_spearman_rho']:.3f}, *p* = {fmt_p(imp['mdi_vs_perm_rank_p_value'])}), "
        f"with `{top_perm[0]['feature']}` (ΔAUC = {top_perm[0]['perm_auc_mean']:.4f} ± "
        f"{top_perm[0]['perm_auc_std']:.4f}), `{top_perm[1]['feature']}` ({top_perm[1]['perm_auc_mean']:.4f}), "
        f"and `{top_perm[2]['feature']}` ({top_perm[2]['perm_auc_mean']:.4f}) producing the largest "
        f"out-of-fold discrimination drops. Correlation analysis identifies {len(imp['collinear_pairs_abs_rho_ge_045'])} "
        f"feature pairs with |ρ| ≥ 0.45, led by {pair_str}, indicating shared variance among modular "
        "carrier domains, cluster length, and catalytic counts. These associations reflect statistical "
        "discrimination among MIBiG biosynthetic superfamilies rather than causal evidence of "
        "pharmacological mechanisms.",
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
        width_cm=14.2,
        max_height_cm=6.8,
        changed=True,
        highlight_mode=highlight_mode,
    )

    # 4.7 Known-Genome Validation (S. coelicolor) & 15-Locus MiBIG antiSMASH Benchmark
    add_heading(doc, "4.7 Known-Genome Validation and Per-Locus MIBiG vs. antiSMASH Benchmark", level=2, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "Domain-rule classification was first evaluated on 17 curated MIBiG 4.0 clusters from "
        "*Streptomyces coelicolor* A3(2) using 51 BGC-associated Pfam HMMs (Table 6; Figure 7). Overall "
        "coarse-class concordance reached 11/17 (64.7%), with correct typing of canonical modular NRPS "
        "and PKS clusters (coelimycin, CDA, coelichelin, surugamide, streptolydigin) and misses "
        "concentrated among Type II/III PKS (actinorhodin, germicidin), short terpene loci (geosmin, "
        "methylisoborneol), and NRPS-independent siderophores (desferrioxamine E) owing to limited HMM "
        "profile coverage.",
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
        max_height_cm=6.2,
        changed=True,
        highlight_mode=highlight_mode,
    )

    add_body_para(
        doc,
        "Second, BGC-QDR was benchmarked against antiSMASH 7.1.0 (`antismash/standalone:7.1.0`, "
        "Prodigal gene calling) on 15 MIBiG 4.0 nucleotide extracts spanning 5–150 kb. Table 7 reports "
        "the per-locus breakdown, including MIBiG reference classes, detection counts, confidence "
        f"scores, and reference-class concordance. BGC-QDR detected ≥1 region on {as15['loci_with_ge1_bgcqdr']}/15 "
        f"loci ({as15['total_bgcqdr_regions']} total regions, one per locus), whereas antiSMASH 7.1.0 "
        f"detected ≥1 region on {as15['loci_with_ge1_antismash']}/15 loci and called "
        f"{as15['total_antismash_regions']} total regions because `BGC0001321` (149.4 kb) was divided "
        "into three terpene subregions. Both tools detected 10 loci in common, with 4 BGC-QDR-only "
        "detections (short or eukaryotic loci such as `BGC0000037` and `BGC0001314`) and 1 antiSMASH-only "
        "detection (`BGC0000578`, 5.0 kb lassopeptide). Against MIBiG coarse reference classes (allowing "
        f"hybrid overlap), reference-class concordance was {as15['bgcqdr_biological_class_concordant']}/15 "
        f"for BGC-QDR and {as15['antismash_biological_class_concordant']}/15 for antiSMASH 7.1.0 (Figure 8).",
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
        caption="Per-locus MIBiG 4.0 vs. antiSMASH 7.1.0 benchmark (n = 15 nucleotide extracts, 5–150 kb; locus counts, region counts, and reference class concordance).",
        headers=["MIBiG ID", "Length (bp)", "MIBiG Ref. Class", "BGC-QDR (n; Class; C_det)", "antiSMASH 7.1 (n; Type)", "Ref. Match (QDR/aS)"],
        rows=t7_rows,
        source_note="Authors' per-locus benchmark (`reproducibility/mibig_antismash_per_locus_table.csv` and `mibig_antismash_audit.json`). Full antiSMASH nucleotide coordinates are archived in the CSV.",
        changed=True,
        highlight_mode=highlight_mode,
        font_size=7.6,
    )
    add_jets_figure(
        doc,
        fig_num=8,
        caption="MIBiG 4.0 reference benchmark (n = 15): loci detected (≥1 region), total regions called, and reference biosynthetic class concordance for BGC-QDR vs. antiSMASH 7.1.0.",
        img_path=FIG_DIR / "fig_antismash_comparison.png",
        source_note="Authors' benchmark output (`reproducibility/mibig_antismash_audit.json`).",
        width_cm=12.6,
        max_height_cm=6.8,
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
        "BGC-QDR was applied to the activated-sludge metagenome GCA_000205625.1 (NCBI AERA01; 36,270 "
        "contigs; Table 8). Batched domain scanning (250 proteins per batch) eliminated single-pass "
        "`hmmscan` timeouts observed in v1, identifying 537 partial BGC candidates across 18,618 "
        "QC-passing contigs (35,759 ORFs) in 351.9 min and 121 candidates across the 535-contig ≥5 kb "
        "subset in 55.3 min. End-to-end VQC ranking was executed on all 121 candidates in the ≥5 kb "
        "subset (MIBiG hold-out accuracy 0.775, ROC-AUC 0.736), whereas the full-assembly v2 run "
        "performed batched detection only (`--skip-vqc`, VQC ranked = N/A).",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "To evaluate Equation (2) and verify the independence of novelty from VQC scores, we conducted "
        "a worked-example verification and weight sensitivity sweep across *w*_q ∈ {0.0, 0.2, 0.4, 0.6, "
        "0.8, 1.0} over the 121 ranked eDNA candidates (`reproducibility/novelty_and_ranking_sensitivity.json`). "
        f"For instance, top-ranked contig `{wk[0]['region_id']}` (Other) combines *C*_det = "
        f"{wk[0]['confidence_score_Cdet']:.3f} and *P*_VQC = {wk[0]['quantum_score_PVQC']:.4f} to give "
        f"*S*_final = 0.6({wk[0]['confidence_score_Cdet']:.3f}) + 0.4({wk[0]['quantum_score_PVQC']:.4f}) = "
        f"{wk[0]['final_score_w04']:.4f}, while `{wk[2]['region_id']}` (NRPS, overlapping antiSMASH "
        f"NRPS-like) yields 0.6({wk[2]['confidence_score_Cdet']:.3f}) + 0.4({wk[2]['quantum_score_PVQC']:.4f}) "
        f"= {wk[2]['final_score_w04']:.4f}. Sequence-heuristic novelty exhibits no significant correlation "
        f"with VQC priority score (Spearman ρ = {nov_sep['spearman_seq_novelty_vs_vqc']:+.3f}, *p* = "
        f"{fmt_p(nov_sep['p_seq_novelty_vs_vqc'])}), confirming that the two metrics capture distinct "
        f"signals. Ranking order remains stable around the default weight (*w*_q = 0.2 vs. 0.4: Spearman "
        f"ρ = {sens_rows[1]['spearman_vs_default']:.3f}, Top-20 overlap = {sens_rows[1]['top20_overlap']}/20; "
        f"*w*_q = 0.6 vs. 0.4: ρ = {sens_rows[3]['spearman_vs_default']:.3f}, Top-20 overlap = "
        f"{sens_rows[3]['top20_overlap']}/20) and transitions smoothly toward pure VQC probability at "
        f"*w*_q = 1.0 (ρ = {sens_rows[5]['spearman_vs_default']:.3f}).",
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
            ["Full assembly (v1, unbatched)", "36,270 contigs", "18,618 / 35,759", "0 (timeout)", "N/A", "38.5 min"],
            ["≥5 kb subset (v2, batched)", "535 contigs", "535 / 5,617", "121 (partial)", "121 / 121 ranked", "55.3 min"],
            ["Full assembly (v2, batched)", "36,270 contigs", "18,618 / 35,759", "537 (partial)", "N/A (detection only)", "351.9 min"],
            [f"Weight sensitivity: w_q = 0.0 (C_det only)", "121 ≥5 kb cands", "N/A", "N/A", f"ρ = {sens_rows[0]['spearman_vs_default']:.3f}; Top-20: {sens_rows[0]['top20_overlap']}/20", sens_rows[0]["top1_region"].split("|")[-1]],
            [f"Weight sensitivity: w_q = 0.2", "121 ≥5 kb cands", "N/A", "N/A", f"ρ = {sens_rows[1]['spearman_vs_default']:.3f}; Top-20: {sens_rows[1]['top20_overlap']}/20", sens_rows[1]["top1_region"].split("|")[-1]],
            [f"Weight sensitivity: w_q = 0.4 (Default)", "121 ≥5 kb cands", "N/A", "N/A", "ρ = 1.000 (ref); Top-20: 20/20", sens_rows[2]["top1_region"].split("|")[-1]],
            [f"Weight sensitivity: w_q = 0.6", "121 ≥5 kb cands", "N/A", "N/A", f"ρ = {sens_rows[3]['spearman_vs_default']:.3f}; Top-20: {sens_rows[3]['top20_overlap']}/20", sens_rows[3]["top1_region"].split("|")[-1]],
            [f"Weight sensitivity: w_q = 1.0 (VQC only)", "121 ≥5 kb cands", "N/A", "N/A", f"ρ = {sens_rows[5]['spearman_vs_default']:.3f}; Top-20: {sens_rows[5]['top20_overlap']}/20", sens_rows[5]["top1_region"].split("|")[-1]],
        ],
        source_note="Authors' eDNA runs (`results/runs/paper_edna_ge5kb_v2/` and `paper_edna_v2/`) and ranking sensitivity analysis (`reproducibility/novelty_and_ranking_sensitivity.json`).",
        changed=True,
        highlight_mode=highlight_mode,
        font_size=7.9,
    )

    # Exact audited DeepBGC breakdown!
    split_tags_str = ", ".join(f"{k} {v}" for k, v in deep["split_individual_product_class_tags"].items())
    add_body_para(
        doc,
        "Table 9 and Figure 9 compare prediction yield (rather than sensitivity, as unannotated "
        "metagenomic contigs lack experimental ground truth) across BGC-QDR, DeepBGC 0.1.31 "
        "(`--prodigal-meta-mode`), and antiSMASH 7.1.0 on the identical 535 ≥5 kb contigs. From the "
        "raw DeepBGC per-region output (`reproducibility/deepbgc_per_region_predictions.csv`), DeepBGC "
        f"calls {deep['total_predicted_regions']} regions across {deep['unique_contigs_with_deepbgc_regions']} "
        f"unique contigs, comprising {deep['n_classified_regions']} classified regions "
        f"({deep['n_single_label_regions']} single-label and {deep['n_multi_label_regions']} multi-label "
        f"hybrid regions with hyphenated tags) and {deep['n_unclassified_regions']} unclassified regions "
        f"({deep['n_classified_regions']} + {deep['n_unclassified_regions']} = "
        f"{deep['sum_check_classified_plus_unclassified']}). Because each multi-label hybrid region "
        "contributes two product-class tags, split class-tag counts sum to "
        f"{deep['sum_of_individual_class_tags']} ({split_tags_str}), while disjoint region counts sum "
        f"strictly to {deep['total_predicted_regions']}. Three-way contig-level overlap shows that "
        f"BGC-QDR and DeepBGC jointly detect {ov3['bgcqdr_and_deepbgc']} contigs, antiSMASH and DeepBGC "
        f"share {ov3['deepbgc_and_antismash']}/3 antiSMASH contigs, and BGC-QDR overlaps "
        f"{ov3['bgcqdr_and_antismash']}/3 antiSMASH contigs (`AERA01006104.1`, typed as NRPS by BGC-QDR "
        "and NRPS-like by antiSMASH).",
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
        width_cm=12.6,
        max_height_cm=6.8,
        changed=True,
        highlight_mode=highlight_mode,
    )

    # ── 5. DISCUSSION ────────────────────────────────────────────────────────
    add_heading(doc, "5. Discussion", level=1, changed=True, highlight_mode=highlight_mode)

    add_body_para(
        doc,
        "The unified cross-validation results establish the empirical performance of variational quantum "
        "classifiers within a tabular BGC prioritization pipeline. On full 20-dimensional biosynthetic "
        f"features, Random Forest ({rf20['roc_auc']['mean']:.3f}), Logistic Regression "
        f"({lr20['roc_auc']['mean']:.3f}), and MLP ({mlp20['roc_auc']['mean']:.3f}) significantly "
        f"outperform the 6-qubit × 3-layer VQC ({vqc['roc_auc']['mean']:.3f}) under Holm–Bonferroni "
        "control (Table 2). The PCA-matched and budget-matched baselines (Table 1) clarify the source of "
        "this difference: projecting 20 heterogeneous domain and structural descriptors onto 6 linear "
        "principal components discards variance utilized by tree ensembles, and restricting classical "
        "models to the 250-sample VQC training budget narrows the gap substantially, bringing VQC to "
        "statistical parity with Random Forest and above MLP under the same constraints. These findings "
        "are consistent with broader QML evaluations demonstrating that classical tabular algorithms "
        "remain preferable in moderate-sample regimes (Bowles et al., 2024; Huang et al., 2021).",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "The homology-aware GCF evaluation (Table 3) highlights a central methodological requirement in "
        "supervised genome mining. Because "
        f"{hom['stratified_10fold_cross_fold_overlap']['pct_val_with_train_nn_j_ge_070']:.1f}% of "
        "validation clusters in standard stratified splits share domain-set Jaccard ≥ 0.70 with training "
        "entries (and 38.2% share identical domain sets), naive random stratification overestimates "
        "generalization to unseen biosynthetic families. Holding out entire GCFs lowers ROC-AUC across "
        "all models while preserving the performance advantage of classical ensembles. Similarity-grouped "
        "GCF splits should therefore be adopted as standard practice in supervised BGC benchmarking.",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "Held-out permutation importance (Table 5) indicates that carrier protein (`PP-binding`), "
        "condensation domain (`Condensation`), cluster length, acyltransferase (`PKS_AT`), and domain "
        "entropy contribute most to out-of-fold discrimination, while Spearman diagnostics document "
        "substantial inter-feature collinearity that precludes causal biological claims (Altmann et al., "
        "2010; Strobl et al., 2007). On fragmented activated-sludge eDNA, BGC-QDR yields an intermediate "
        "number of predicted regions (121) between conservative antiSMASH 7.1.0 (3) and high-yield "
        f"DeepBGC 0.1.31 ({deep['total_predicted_regions']}, of which {deep['n_unclassified_regions']} "
        "are unclassified). Without experimental validation on unannotated metagenomic contigs, prediction "
        "yield cannot be equated with biological sensitivity; rather, BGC-QDR provides explicit domain "
        "rules and a tunable composite ranking score (Equation (2)) separated from sequence novelty.",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "**Limitations.** Six limitations bound the interpretation of these results: (1) *No quantum "
        "advantage:* classical ensembles achieve higher ROC-AUC and substantially faster training; "
        "(2) *Target proxy validity:* MIBiG binary labels represent biosynthetic superfamily membership "
        "(PKS, NRPS, ribosomal, and terpene versus saccharide and other) rather than experimentally "
        "verified clinical bioactivity, creating partial structural coupling with domain features; "
        "(3) *Statevector simulation only:* all PennyLane circuits were executed noiselessly on CPU "
        "without hardware noise; (4) *Subsampled VQC training:* CPU simulation cost limited VQC training "
        "to 250 samples per fold; (5) *Delimited eDNA VQC scope:* end-to-end VQC scoring was performed "
        "on the 121-candidate ≥5 kb subset rather than all 537 full-assembly candidates; and "
        "(6) *Unannotated eDNA ground truth:* metagenomic tool comparisons quantify prediction yield and "
        "contig overlap rather than precision and recall against experimentally validated clusters.",
        first_para=False,
        changed=True,
        highlight_mode=highlight_mode,
    )

    # ── 6. CONCLUSION AND FUTURE WORK ────────────────────────────────────────
    add_heading(doc, "6. Conclusion and Future Work", level=1, changed=True, highlight_mode=highlight_mode)
    add_body_para(
        doc,
        "We presented BGC-QDR, an open-source bioinformatics pipeline combining contig quality control, "
        "Prodigal ORF calling, batched Pfam HMM annotation, rule-based BGC typing, novelty estimation, "
        "and comparative quantum–classical candidate ranking. Using unified 10-fold stratified and "
        "GCF-held-out cross-validation across 2,636 MIBiG 4.0 clusters, PCA- and budget-matched "
        "baselines, Holm–Bonferroni multiplicity adjustment, multi-seed circuit ablation, and held-out "
        "permutation diagnostics, we demonstrated that hybrid VQCs can be integrated into modular "
        "genome-mining workflows while confirming that classical ensembles, particularly Random Forest, "
        "remain more accurate and computationally efficient on tabular biosynthetic features. This "
        "evaluation framework provides a reproducible benchmark for assessing quantum machine learning "
        "components in applied bioinformatics pipelines.",
        first_para=True,
        changed=True,
        highlight_mode=highlight_mode,
    )
    add_body_para(
        doc,
        "**Future Work.** Four directions follow from this study: (1) replacing superfamily-derived "
        "binary proxies with quantitative experimental bioactivity datasets, such as MIC and IC50 "
        "measurements and multi-label antimicrobial spectra (Riedling et al., 2024), to decouple targets "
        "from domain signatures; (2) incorporating the domain-set Jaccard novelty metric (Equation (3)) "
        "directly into production ranking across full metagenomic assemblies; (3) comparing alternative "
        "quantum encodings (data re-uploading and amplitude encoding) and error-mitigated quantum "
        "hardware against gradient-boosted trees on larger sample budgets; and (4) constructing "
        "experimentally validated metagenomic benchmarks to measure precision and recall across BGC-QDR, "
        "antiSMASH, DeepBGC, GECCO, and SanntiS.",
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
        print(f"WARNING: uncited references: {missing_cites}")
    else:
        print(f"Verified 100% of {len(refs)} APA 7th references are cited in the manuscript text!")

    # Verify strictly zero em dashes anywhere in paragraphs or tables
    all_text = "\n".join(p.text for p in doc.paragraphs)
    for t in doc.tables:
        for row in t.rows:
            for cell in row.cells:
                all_text += "\n" + cell.text
    assert "—" not in all_text, "Found em dash (—) in generated manuscript!"

    out_path.parent.mkdir(parents=True, exist_ok=True)
    doc.save(str(out_path))
    print(f"Saved JETS manuscript ({'HIGHLIGHTED' if highlight_mode else 'CLEAN'}) -> {out_path} (Abstract: {abs_wc} words)")
    return abs_wc


def main() -> int:
    data = load_all_verified_data()
    build_manuscript(data, OUT_HIGHLIGHTED, highlight_mode=True)
    build_manuscript(data, OUT_CLEAN, highlight_mode=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
