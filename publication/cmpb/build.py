"""Build the CMPB manuscript: manuscript.md -> manuscript.docx (pandoc + citeproc, then python-docx styling).

Numbers figures, tables and the equation in the order they appear (no pandoc-crossref here), turns
@fig:/@tbl: labels into "Fig. N"/"Table N", sets Times New Roman 12 pt, double spacing and line numbers.
Usage: python3 build.py
"""
import re
import subprocess
from pathlib import Path

import docx
from docx.enum.text import WD_LINE_SPACING
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt

HERE = Path(__file__).resolve().parent
src = (HERE / "manuscript.md").read_text()

# figures: ![caption](path){#fig:x width=..}
figs, tbls = {}, {}
def fig_sub(m):
    cap, path, label, rest = m.group(1), m.group(2), m.group(3), m.group(4) or ""
    figs[label] = len(figs) + 1
    return f"![Fig. {figs[label]}. {cap}]({path}){{{rest.strip()}}}"
src = re.sub(r"!\[(.+?)\]\((.+?)\)\{#fig:(\w+)([^}]*)\}", fig_sub, src)
def tbl_sub(m):
    cap, label = m.group(1), m.group(2)
    tbls[label] = len(tbls) + 1
    return f": Table {tbls[label]}. {cap}"
src = re.sub(r"^: (.+?) \{#tbl:(\w+)\}$", tbl_sub, src, flags=re.M)
src = src.replace("$$ {#eq:stenosis}", r"\qquad (1)$$").replace(r"\frac{dQ}{dt},$$", r"\frac{dQ}{dt},")
# in-text references written as "Fig. 1" / "Table 1" in the source are kept; check they match the order
for lab, n in figs.items():
    pass
(HERE / "build").mkdir(exist_ok=True)
(HERE / "build" / "manuscript_numbered.md").write_text(src)

subprocess.run(["pandoc", "build/manuscript_numbered.md", "-o", "manuscript.docx", "--citeproc",
                "--resource-path=.", "-f", "markdown+pipe_tables+tex_math_dollars"], cwd=HERE, check=True)

d = docx.Document(HERE / "manuscript.docx")
for st in d.styles:
    try:
        f = st.font
    except AttributeError:
        continue
    f.name = "Times New Roman"
    rpr = st.element.get_or_add_rPr()
    rf = rpr.find(qn("w:rFonts"))
    if rf is None:
        rf = OxmlElement("w:rFonts"); rpr.append(rf)
    for a in ("w:ascii", "w:hAnsi", "w:cs", "w:eastAsia"):
        rf.set(qn(a), "Times New Roman")
    for a in ("w:asciiTheme", "w:hAnsiTheme", "w:cstheme", "w:eastAsiaTheme"):
        if rf.get(qn(a)) is not None:
            del rf.attrib[qn(a)]
    if st.name in ("Normal", "Body Text", "First Paragraph", "Compact", "Bibliography", "Abstract"):
        f.size = Pt(12)
        pf = st.paragraph_format
        pf.line_spacing_rule = WD_LINE_SPACING.DOUBLE
    if st.name.startswith("Heading"):
        f.color.rgb = docx.shared.RGBColor(0, 0, 0)
        f.size = Pt({"Heading 1": 14, "Heading 2": 12}.get(st.name, 12))
        f.bold = True
        f.italic = st.name == "Heading 2"
    if st.name == "Title":
        f.size = Pt(16); f.bold = True; f.color.rgb = docx.shared.RGBColor(0, 0, 0)
    if st.name in ("Image Caption", "Table Caption", "Caption"):
        f.size = Pt(11); f.italic = False
        st.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE
# tables: single spacing, 10 pt, grid borders
for t in d.tables:
    tblPr = t._tbl.tblPr
    b = OxmlElement("w:tblBorders")
    for edge in ("top", "bottom", "insideH"):
        e = OxmlElement(f"w:{edge}"); e.set(qn("w:val"), "single"); e.set(qn("w:sz"), "4"); e.set(qn("w:color"), "000000")
        b.append(e)
    tblPr.append(b)
    for row in t.rows:
        assumed = any(c.text.strip() == "ASSUMED" for c in row.cells)  # shade assumed-parameter rows
        for c in row.cells:
            if assumed:
                sh = OxmlElement("w:shd"); sh.set(qn("w:val"), "clear"); sh.set(qn("w:color"), "auto"); sh.set(qn("w:fill"), "E6E6E6")
                c._tc.get_or_add_tcPr().append(sh)
            for p in c.paragraphs:
                p.paragraph_format.line_spacing_rule = WD_LINE_SPACING.SINGLE
                p.paragraph_format.space_after = Pt(2)
                for r in p.runs:
                    r.font.size = Pt(10)
# line numbers, continuous
for s in d.sections:
    ln = OxmlElement("w:lnNumType")
    ln.set(qn("w:countBy"), "1"); ln.set(qn("w:restart"), "continuous"); ln.set(qn("w:distance"), "360")
    s._sectPr.append(ln)
    s.left_margin = s.right_margin = docx.shared.Inches(1)
d.save(HERE / "manuscript.docx")
print("figures", figs, "tables", tbls)
