# Paths: set SW_DATA to the directory holding the three RefSeq assemblies (public;
# accessions in Supplementary Methods) and SW_OUT to a writable working directory.

# -*- coding: utf-8 -*-
"""Step 4: render Table_S2_new.docx (three-line table, Times New Roman 10 pt) from
outputs/table_rows.json. Section 1 portrait carries the caption, section 2 landscape
carries the table, section 3 portrait carries the notes."""
import os
import json, sys
sys.stdout.reconfigure(encoding="utf-8")
from docx import Document
from docx.enum.section import WD_ORIENT, WD_SECTION
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt, Cm

OUT, OUTP = os.environ.get("SW_OUT", "sw_out"), os.environ.get("SW_OUT", "sw_out") + "/outputs"
rows = json.load(open(OUTP + "/table_rows.json"))
FONT = "Times New Roman"
BODY_PT = 10

def set_font(run, size=BODY_PT, bold=False, italic=False):
    run.font.name = FONT
    run.font.size = Pt(size)
    run.bold = bold
    run.italic = italic
    run.element.rPr.rFonts.set(qn("w:eastAsia"), FONT)

def para(doc, text="", size=BODY_PT, bold=False, italic=False, after=4, before=0, align=None):
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(after)
    p.paragraph_format.space_before = Pt(before)
    p.paragraph_format.line_spacing = 1.0
    if align is not None:
        p.alignment = align
    if text:
        set_font(p.add_run(text), size, bold, italic)
    return p

def cell_write(cell, lines, size=BODY_PT, bold=False, align=WD_ALIGN_PARAGRAPH.LEFT):
    cell.text = ""
    p = cell.paragraphs[0]
    p.alignment = align
    p.paragraph_format.space_after = Pt(1)
    p.paragraph_format.space_before = Pt(1)
    p.paragraph_format.line_spacing = 1.0
    for i, line in enumerate(lines):
        if i:
            p.add_run().add_break()
        set_font(p.add_run(line), size, bold)

def cell_rule(cell, edge, sz):
    tcPr = cell._tc.get_or_add_tcPr()
    borders = tcPr.find(qn("w:tcBorders"))
    if borders is None:
        borders = OxmlElement("w:tcBorders")
        tcPr.append(borders)
    el = OxmlElement("w:" + edge)
    el.set(qn("w:val"), "single"); el.set(qn("w:sz"), str(sz))
    el.set(qn("w:space"), "0"); el.set(qn("w:color"), "000000")
    borders.append(el)

def kill_table_borders(table):
    tblPr = table._tbl.tblPr
    b = OxmlElement("w:tblBorders")
    for edge in ("top", "left", "bottom", "right", "insideH", "insideV"):
        el = OxmlElement("w:" + edge)
        el.set(qn("w:val"), "none"); el.set(qn("w:sz"), "0")
        el.set(qn("w:space"), "0"); el.set(qn("w:color"), "auto")
        b.append(el)
    tblPr.append(b)

doc = Document()
st = doc.styles["Normal"]
st.font.name = FONT
st.font.size = Pt(BODY_PT)
st.element.rPr.rFonts.set(qn("w:eastAsia"), FONT)

# ---- section 1: portrait, caption ----
s1 = doc.sections[0]
s1.orientation = WD_ORIENT.PORTRAIT
s1.page_width, s1.page_height = Cm(21.0), Cm(29.7)
s1.left_margin = s1.right_margin = Cm(2.0)
s1.top_margin = s1.bottom_margin = Cm(2.2)

p = para(doc, after=8)
set_font(p.add_run("Table S2. "), BODY_PT, bold=True)
set_font(p.add_run(
    "Core succinate-to-propionate (scp) genes and the propanediol dehydratase genes pduCDE in "
    "Phascolarctobacterium succinatutens YIT 12067 (RefSeq GCF_000188175.1) and P. faecium JCM 30894 "
    "(RefSeq GCF_003945365.1): measured alignment values that replace the previously unverified annotations."))

# ---- section 2: landscape, table ----
s2 = doc.add_section(WD_SECTION.NEW_PAGE)
s2.orientation = WD_ORIENT.LANDSCAPE
s2.page_width, s2.page_height = Cm(29.7), Cm(21.0)
s2.left_margin = s2.right_margin = Cm(1.2)
s2.top_margin = s2.bottom_margin = Cm(1.5)
USABLE = 29.7 - 2.4

HEAD = ["Gene (EC)", "Query protein", "Target\nproteome", "Best hit", "Best-hit location",
        "Identity\n(%)", "Aln length\n(aa)", "Query\ncoverage (%)", "Bit\nscore", "E-value\n(estimated)",
        "Interpretation"]
WID = [3.00, 3.95, 1.65, 3.95, 3.45, 1.20, 1.25, 1.45, 1.10, 1.95, 4.05]
scale = USABLE / sum(WID)
WID = [w * scale for w in WID]

BLOCK_TITLE = {
 "A": ("A. Scp locus — pairwise comparison between the two genomes (forward and reverse searches)",
       "reciprocal best hits; identity and alignment length are identical in both directions, coverage is quoted per query"),
 "B": ("B. PduCDE — each Salmonella enterica serovar Typhimurium LT2 subunit as query against both proteomes, with the LT2 self-search as positive control",
       "rows marked “not detected” give the best value obtained anywhere in that proteome (no prefilter cut-off)"),
 "C": ("C. Controls and annotation cross-checks",
       "controls 1–3 bound the sensitivity of the negative result; controls 4–5 document and resolve the annotation trap"),
}

table = doc.add_table(rows=0, cols=len(HEAD))
table.alignment = WD_TABLE_ALIGNMENT.CENTER
table.autofit = False
kill_table_borders(table)

hdr = table.add_row()
for i, (h, w) in enumerate(zip(HEAD, WID)):
    c = hdr.cells[i]
    c.width = Cm(w)
    cell_write(c, h.split("\n"), bold=True, align=WD_ALIGN_PARAGRAPH.CENTER)
    cell_rule(c, "top", 12)
    cell_rule(c, "bottom", 6)

cur = None
for r in rows:
    if r["block"] != cur:
        cur = r["block"]
        title, sub = BLOCK_TITLE[cur]
        sep = table.add_row()
        merged = sep.cells[0].merge(sep.cells[len(HEAD) - 1])
        cell_write(merged, [title, sub], bold=False)
        merged.paragraphs[0].runs[0].bold = True
        cell_rule(merged, "top", 6)
    row = table.add_row()
    target = r["target"].replace("YIT12067", "YIT 12067").replace("JCM30894", "JCM 30894").replace("LT2", "S. enterica LT2")
    loc = r["hit_location"]
    _contig, _rest = loc.split(":", 1)
    _coords, _strand = _rest.split("(", 1)
    loc = "\n".join([_contig, _coords, "(" + _strand])
    vals = [
        [r["gene"]] + ([r["ec"]] if r["ec"] else []),
        [r["query_locus"].replace("; ", "\n"), f"{r['query_protein']} ({r['query_len']} aa)"],
        [target],
        [r["hit_locus"].replace("; ", "\n"), f"{r['hit_protein']} ({r['hit_len']} aa)"],
        loc.split("\n"),
        [f"{r['identity_pct']:.1f}"],
        [str(r["aln_len"])],
        [f"{r['coverage_pct']:.1f}"],
        [f"{r['bit_score']:.0f}"],
        [r["evalue"]],
        [r["interp"]],
    ]
    for i, (v, w) in enumerate(zip(vals, WID)):
        c = row.cells[i]
        c.width = Cm(w)
        al = WD_ALIGN_PARAGRAPH.CENTER if i in (5, 6, 7, 8, 9) else WD_ALIGN_PARAGRAPH.LEFT
        cell_write(c, v, align=al)

for c in table.rows[-1].cells:
    cell_rule(c, "bottom", 12)
for row in table.rows:
    trPr = row._tr.get_or_add_trPr()
    trPr.append(OxmlElement("w:cantSplit"))
table.rows[0]._tr.get_or_add_trPr().append(OxmlElement("w:tblHeader"))

# ---- section 3: portrait, notes ----
s3 = doc.add_section(WD_SECTION.NEW_PAGE)
s3.orientation = WD_ORIENT.PORTRAIT
s3.page_width, s3.page_height = Cm(21.0), Cm(29.7)
s3.left_margin = s3.right_margin = Cm(2.0)
s3.top_margin = s3.bottom_margin = Cm(2.2)

p = para(doc, after=4)
set_font(p.add_run("Table S2 (continued). Notes."), BODY_PT, bold=True)

NOTES = [
 ("Note 1 — how the values were produced. ",
  "Alignments come from the local workflow described in Supplementary Methods (Alignment): a k-mer prefilter "
  "(k = 4) over the complete proteome, followed by Bio.Align.PairwiseAligner local alignment with BLOSUM62, "
  "gap open −11 and gap extend −1. They are not BLAST searches. Identity is the percentage of identical "
  "columns within the aligned region; alignment length is the number of columns of that region; query "
  "coverage is the number of query residues inside the alignment divided by the query length; the bit score "
  "is (λS − ln K)/ln 2 and the E-value is the Karlin–Altschul estimate E = K·m·n·exp(−λS) with λ = 0.267, "
  "K = 0.041, m = query length and n = total residues of the searched proteome (1 983 proteins / 612 617 "
  "residues for YIT 12067, 2 288 / 727 266 for JCM 30894, 4 554 / 1 427 167 for LT2)."),
 ("Note 2 — decision rule. ",
  "A gene is called present when E < 1 × 10⁻⁵, identity ≥ 30% and query coverage ≥ 70%; a row that fails "
  "any one of the three is reported with the best value actually obtained anywhere in that proteome, so "
  "that “not detected” is a measured number and not the absence of a hit. For blocks B and C every proteome "
  "was also scanned without the prefilter cut-off and the best value from that complete scan is the one "
  "tabulated."),
 ("Note 3 — gene assignment. ",
  "scpA, scpB and scpC were located by the RefSeq annotation (gene symbol, product text, EC number where "
  "present) and assigned to each other by reciprocal best hit, not by annotation text alone. Two "
  "consequences are visible above: for scpB the JCM 30894 protein is encoded twice (PFJ30894_RS04435 and "
  "PFJ30894_RS04455 share the accession WP_044491883.1), and for scpC the JCM 30894 gene that carries the "
  "same “succinate CoA transferase” annotation (PFJ30894_RS03730) is a paralogue at 49.7% identity, while "
  "the orthologue is PFJ30894_RS04410, annotated “acetyl-CoA hydrolase/transferase family protein” "
  "(control 4 and control 5)."),
 ("Note 4 — controls. ",
  "Controls 1–3 show that the same workflow recovers genuine homologues at 45–46% identity: both genomes "
  "retain a pduL remnant (HMPREF9443_RS00975, PFJ30894_RS08210) that is found unambiguously (E ≈ 3 × 10⁻³⁸), "
  "so the negative pduCDE result is not an artefact of weak search sensitivity. The LT2 self-searches in "
  "block B recover the query protein exactly (identity 100%, coverage 100%), which shows that the prefilter "
  "and the refinement stage both reach the correct target."),
 ("Note 5 — provenance. ",
  "The outputs file and line from which each numeric value was read is given in the “source_row” column of "
  "the machine-readable companion Table_S2_new.tsv; the searches themselves are archived under outputs/ "
  "(candidates/ for the top-50 prefiltered results, exhaustive/ for the prefilter-free control scans). "
  "E = 0.0 denotes an estimate below the double-precision floor, and locus-tag coordinates are the GFF3 "
  "extents of the CDS on the RefSeq contig."),
]
for head_, body in NOTES:
    p = para(doc, after=5)
    set_font(p.add_run(head_), BODY_PT, bold=True)
    set_font(p.add_run(body))

p = para(doc, after=4, before=6)
set_font(p.add_run("Abbreviations: "), BODY_PT, bold=True)
set_font(p.add_run("Aln, alignment; aa, amino acids; RBH, reciprocal best hit; scp, succinate-to-propionate "
                   "pathway; pdu, propanediol utilisation; LT2, Salmonella enterica serovar Typhimurium str. LT2."))

doc.save(OUT + "/Table_S2_new.docx")
print("docx written:", OUT + "/Table_S2_new.docx", "| rows:", len(rows))

# structural self-check
d = Document(OUT + "/Table_S2_new.docx")
t = d.tables[0]
print("sections:", [(round(s.page_width.cm,1), round(s.page_height.cm,1)) for s in d.sections])
print("table rows:", len(t.rows), "cols:", len(t.columns))
print("col widths (cm):", [round(c.width.cm, 2) if c.width else None for c in t.rows[0].cells])
print("first data row:", [c.text.replace("\n", " | ") for c in t.rows[2].cells])
print("last row:", [c.text.replace("\n", " | ") for c in t.rows[-1].cells])
# ---- width self-check with real Times New Roman advance widths (units per 1000 em) ----
AW = {c: 500 for c in "0123456789"}
AW.update(dict(zip("ABCDEFGHIJKLMNOPQRSTUVWXYZ", [722,667,667,722,611,556,722,722,333,389,722,611,889,722,722,556,722,667,556,611,722,722,944,722,722,611])))
AW.update(dict(zip("abcdefghijklmnopqrstuvwxyz", [444,500,444,500,444,333,500,500,278,278,500,278,778,500,500,500,500,333,389,278,500,500,722,500,500,444])))
AW.update({" ": 250, "_": 500, "-": 333, ".": 250, "(": 333, ")": 333, "/": 278, ":": 278, ",": 250, ";": 278, "%": 833, "\u2014": 1000, "\u2013": 500, "\u2019": 333, "\u00b7": 250, "\u2265": 549, "\u2212": 564, "\u00d7": 564, "\u03bb": 500, "\u2248": 549, "\u201c": 444, "\u201d": 444, "\u00b0": 400})
def wcm(s, pt=BODY_PT):
    return sum(AW.get(ch, 500) for ch in s) / 1000.0 * pt / 72.0 * 2.54
viol = []
for ri, row in enumerate(t.rows):
    if len(set(id(x._tc) for x in row.cells)) == 1:
        continue
    for ci, c in enumerate(row.cells):
        lim = WID[ci] if ci < len(WID) else USABLE
        for line in c.text.split("\n"):
            for tok in line.split(" "):
                w = wcm(tok)
                if w > lim - 0.10:
                    viol.append((ri, ci, tok, round(w, 2), round(lim, 2)))
print("unbreakable tokens wider than their column:", len(viol))
for v in viol[:12]:
    print("  ", v)
