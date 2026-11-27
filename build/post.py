"""Post-process the pandoc docx: Times New Roman 12 pt, uniform 1-inch margins (one
section), numbered native Word equations on tab stops, corresponding-author footnote
with an asterisk, ruled tables, full-width figures, page numbers."""
import re, copy, sys
from lxml import etree
from docx import Document
from docx.shared import Pt, Inches, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

SRC, DST = sys.argv[1], sys.argv[2]
doc = Document(SRC)
W = lambda t: qn('w:' + t)
M = '{http://schemas.openxmlformats.org/officeDocument/2006/math}'
TNR = 'Times New Roman'

# ---------------------------------------------------------------- page set-up
for s in doc.sections:
    s.page_width, s.page_height = Inches(8.5), Inches(11)
    s.left_margin = s.right_margin = s.top_margin = s.bottom_margin = Inches(1)
    s.header_distance = s.footer_distance = Inches(0.5)

def set_fonts(rpr):
    f = rpr.find(W('rFonts'))
    if f is None:
        f = OxmlElement('w:rFonts'); rpr.insert(0, f)
    for a in ['ascii', 'hAnsi', 'cs', 'eastAsia']:
        f.set(W(a), TNR)
    for a in ['asciiTheme', 'hAnsiTheme', 'cstheme', 'eastAsiaTheme']:
        if f.get(W(a)) is not None:
            del f.attrib[W(a)]

# ---------------------------------------------------------------- styles
st = doc.styles
set_fonts(st.element.find(W('docDefaults')).find(W('rPrDefault')).find(W('rPr')))
for s in st:
    try:
        if s.type in (1, 2, 3):
            s.font.name = TNR
            set_fonts(s.element.get_or_add_rPr())
            s.font.color.rgb = RGBColor(0, 0, 0)
    except Exception:
        pass

def pstyle(name, size=12, bold=False, align=WD_ALIGN_PARAGRAPH.JUSTIFY, before=0, after=6, line=1.5):
    try:
        s = st[name]
    except KeyError:
        s = st.add_style(name, 1)
    s.font.size = Pt(size); s.font.bold = bold; s.font.italic = False; s.font.name = TNR
    set_fonts(s.element.get_or_add_rPr())
    pf = s.paragraph_format
    pf.alignment = align; pf.space_before = Pt(before); pf.space_after = Pt(after); pf.line_spacing = line
    pf.first_line_indent = Inches(0); pf.left_indent = Inches(0); pf.right_indent = Inches(0)
    return s

for n in ['Normal', 'Body Text', 'First Paragraph', 'Compact']:
    pstyle(n)
pstyle('Paper Title', 16, True, WD_ALIGN_PARAGRAPH.CENTER, 0, 12, 1.15)
pstyle('Author Line', 12, False, WD_ALIGN_PARAGRAPH.CENTER, 6, 8, 1.15)
pstyle('Affiliation', 11, False, WD_ALIGN_PARAGRAPH.CENTER, 0, 4, 1.15)
for h, b in [('Heading 1', 14), ('Heading 2', 10), ('Heading 3', 8)]:
    s = pstyle(h, 12, True, WD_ALIGN_PARAGRAPH.LEFT, b, 6, 1.5)
    s.paragraph_format.keep_with_next = True
pstyle('Image Caption', 11, False, WD_ALIGN_PARAGRAPH.JUSTIFY, 4, 12, 1.15)
pstyle('Table Caption', 11, False, WD_ALIGN_PARAGRAPH.JUSTIFY, 6, 4, 1.15)
pstyle('Captioned Figure', 12, False, WD_ALIGN_PARAGRAPH.CENTER, 8, 0, 1.0).paragraph_format.keep_with_next = True
pstyle('Footnote Text', 10, False, WD_ALIGN_PARAGRAPH.LEFT, 0, 0, 1.0)
eq_style = pstyle('Equation Para', 12, False, WD_ALIGN_PARAGRAPH.CENTER, 4, 4, 1.0)

body = doc.element.body

# ---------------------------------------------------------------- equations
def mkrun(text=None, tab=False):
    r = OxmlElement('w:r')
    if tab:
        r.append(OxmlElement('w:tab'))
    if text:
        t = OxmlElement('w:t'); t.text = text; r.append(t)
    return r

neq = 0
for p in list(body.iter(W('p'))):
    txt = ''.join(t.text or '' for t in p.iter(W('t'))).strip()
    m = re.fullmatch(r'EQNUM(\d+)', txt)
    if not m:
        continue
    prev = p.getprevious()
    omp = prev.find(M + 'oMathPara') if prev is not None else None
    assert omp is not None, txt
    # borderless 3-cell table: [spacer | display equation | (n)] keeps Word display style
    tbl = OxmlElement('w:tbl'); tpr = OxmlElement('w:tblPr')
    tw = OxmlElement('w:tblW'); tw.set(W('w'), '9360'); tw.set(W('type'), 'dxa'); tpr.append(tw)
    jc = OxmlElement('w:jc'); jc.set(W('val'), 'center'); tpr.append(jc)
    bd = OxmlElement('w:tblBorders')
    for side in ['top', 'left', 'bottom', 'right', 'insideH', 'insideV']:
        e = OxmlElement('w:' + side); e.set(W('val'), 'nil'); bd.append(e)
    tpr.append(bd)
    lay = OxmlElement('w:tblLayout'); lay.set(W('type'), 'fixed'); tpr.append(lay)
    cm = OxmlElement('w:tblCellMar')
    for side in ['left', 'right']:
        e = OxmlElement('w:' + side); e.set(W('w'), '0'); e.set(W('type'), 'dxa'); cm.append(e)
    tpr.append(cm)
    tbl.append(tpr)
    grid = OxmlElement('w:tblGrid')
    widths = [720, 7920, 720]
    for wd in widths:
        g = OxmlElement('w:gridCol'); g.set(W('w'), str(wd)); grid.append(g)
    tbl.append(grid)
    tr = OxmlElement('w:tr'); trpr = OxmlElement('w:trPr'); cs = OxmlElement('w:cantSplit'); trpr.append(cs); tr.append(trpr)
    for k, wd in enumerate(widths):
        tc = OxmlElement('w:tc'); tcpr = OxmlElement('w:tcPr')
        w_ = OxmlElement('w:tcW'); w_.set(W('w'), str(wd)); w_.set(W('type'), 'dxa'); tcpr.append(w_)
        va = OxmlElement('w:vAlign'); va.set(W('val'), 'center'); tcpr.append(va); tc.append(tcpr)
        cp = OxmlElement('w:p'); cppr = OxmlElement('w:pPr')
        ps = OxmlElement('w:pStyle'); ps.set(W('val'), eq_style.style_id); cppr.append(ps)
        jc2 = OxmlElement('w:jc'); jc2.set(W('val'), ['left', 'center', 'right'][k]); cppr.append(jc2)
        cp.append(cppr)
        if k == 1:
            cp.append(omp)
        elif k == 2:
            cp.append(mkrun('(%s)' % m.group(1)))
        tc.append(cp); tr.append(tc)
    tbl.append(tr)
    newp = tbl
    prev.addnext(newp); body.remove(prev); body.remove(p); neq += 1
print('numbered equations:', neq)
assert not [p for p in body.iter(W('t')) if p.text and 'EQNUM' in p.text]

# ---------------------------------------------------------------- footnote mark '*'
# use the 'chicago' footnote numbering format (*, †, ...) so the single footnote shows '*'
for sp in body.iter(W('sectPr')):
    fp_ = sp.find(W('footnotePr'))
    if fp_ is None:
        fp_ = OxmlElement('w:footnotePr'); sp.insert(0, fp_)
    nf = OxmlElement('w:numFmt'); nf.set(W('val'), 'chicago'); fp_.append(nf)
sx = doc.settings.element
fp2 = sx.find(W('footnotePr'))
if fp2 is None:
    fp2 = OxmlElement('w:footnotePr'); sx.append(fp2)
nf = OxmlElement('w:numFmt'); nf.set(W('val'), 'chicago'); fp2.insert(0, nf)
for rel in doc.part.rels.values():
    if rel.reltype.endswith('/footnotes'):
        part = rel.target_part
        fx = etree.fromstring(part.blob)
        for rf in fx.iter(W('rFonts')):
            for a_ in ['ascii', 'hAnsi', 'cs']:
                rf.set(W(a_), TNR)
        part._blob = etree.tostring(fx, xml_declaration=True, encoding='UTF-8', standalone=True)

# ---------------------------------------------------------------- tables
for tbl in doc.tables:
    if tbl._tbl.find('.//' + M + 'oMathPara') is not None:
        continue
    tpr = tbl._tbl.tblPr
    tw = tpr.find(W('tblW'))
    if tw is None:
        tw = OxmlElement('w:tblW'); tpr.append(tw)
    tw.set(W('w'), '5000'); tw.set(W('type'), 'pct')
    old = tpr.find(W('tblBorders'))
    if old is not None:
        tpr.remove(old)
    b = OxmlElement('w:tblBorders')
    for side, sz in [('top', '8'), ('bottom', '8'), ('insideH', '2')]:
        e = OxmlElement('w:' + side); e.set(W('val'), 'single'); e.set(W('sz'), sz); e.set(W('color'), '000000'); b.append(e)
    tpr.append(b)
    for i, row in enumerate(tbl.rows):
        for cell in row.cells:
            for p in cell.paragraphs:
                pf = p.paragraph_format
                pf.alignment = WD_ALIGN_PARAGRAPH.LEFT; pf.line_spacing = 1.0
                pf.space_after = Pt(1); pf.space_before = Pt(1)
                for r in p.runs:
                    r.font.size = Pt(10); r.font.name = TNR
                    if i == 0:
                        r.font.bold = True

# ---------------------------------------------------------------- paragraphs
for p in doc.paragraphs:
    if p.style.name == 'Image Caption' and p.runs:
        m = re.match(r'(Figure \d+\.)(.*)', p.runs[0].text, re.S)
        if m:
            p.runs[0].text = m.group(2)
            nr = copy.deepcopy(p.runs[0]._r); nr.find(W('t')).text = m.group(1)
            p.runs[0]._r.addprevious(nr); p.runs[0].font.bold = True
    if re.match(r'^\d+\. ', p.text):          # reference list
        pf = p.paragraph_format
        pf.left_indent = Inches(0.4); pf.first_line_indent = Inches(-0.4)
        pf.alignment = WD_ALIGN_PARAGRAPH.LEFT; pf.line_spacing = 1.15; pf.space_after = Pt(4)
        for r in p.runs:
            r.font.size = Pt(11)
    if p.text.startswith('Table ') or (p.runs and p.runs[0].bold and p.runs[0].text.startswith('Table')):
        p.paragraph_format.keep_with_next = True
        p.paragraph_format.line_spacing = 1.15
for r in body.iter(W('rPr')):
    if r.find(W('rFonts')) is not None:
        set_fonts(r)

# ---------------------------------------------------------------- figures at text width
for sh in doc.inline_shapes:
    ratio = sh.height / sh.width
    wd = Inches(6.5) if ratio * 6.5 <= 8.2 else Inches(8.2 / ratio)
    sh.width = wd; sh.height = int(wd * ratio)

# ---------------------------------------------------------------- page numbers
for s in doc.sections:
    fp = s.footer.paragraphs[0] if s.footer.paragraphs else s.footer.add_paragraph()
    fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = fp.add_run(); r.font.size = Pt(11); r.font.name = TNR
    for tag, txt in [('begin', None), (None, 'PAGE'), ('end', None)]:
        if tag:
            fc = OxmlElement('w:fldChar'); fc.set(W('fldCharType'), tag); r._r.append(fc)
        else:
            it = OxmlElement('w:instrText'); it.set(qn('xml:space'), 'preserve'); it.text = txt; r._r.append(it)

# ---------------------------------------------------------------- schema-order fixes (pandoc OMML / tables)
for mcpr in body.iter(M + 'mcPr'):
    cnt = mcpr.find(M + 'count')
    if cnt is not None:
        mcpr.remove(cnt); mcpr.insert(0, cnt)
for mrpr in body.iter(M + 'rPr'):
    scr = mrpr.find(M + 'scr'); sty = mrpr.find(M + 'sty')
    if scr is not None and sty is not None:
        mrpr.remove(scr); sty.addprevious(scr)
    nor = mrpr.find(M + 'nor')
    if nor is not None and sty is not None:
        mrpr.remove(sty)
TBLPR_ORDER = ['tblStyle', 'tblpPr', 'tblOverlap', 'bidiVisual', 'tblStyleRowBandSize', 'tblStyleColBandSize', 'tblW', 'jc',
               'tblCellSpacing', 'tblInd', 'tblBorders', 'shd', 'tblLayout', 'tblCellMar', 'tblLook', 'tblCaption', 'tblDescription']
for tpr in body.iter(W('tblPr')):
    kids = list(tpr)
    for k in kids: tpr.remove(k)
    kids.sort(key=lambda e: TBLPR_ORDER.index(etree.QName(e).localname) if etree.QName(e).localname in TBLPR_ORDER else 99)
    seen = set()
    for k in kids:
        n = etree.QName(k).localname
        if n in seen: continue
        seen.add(n); tpr.append(k)
    jc = tpr.find(W('jc'))
    if jc is not None and jc.get(W('val')) == 'start': jc.set(W('val'), 'left')

DPR = ['begChr', 'sepChr', 'endChr', 'grow', 'shp', 'ctrlPr']
for dpr in body.iter(M + 'dPr'):
    kids = list(dpr)
    for k in kids: dpr.remove(k)
    for k in sorted(kids, key=lambda e: DPR.index(etree.QName(e).localname) if etree.QName(e).localname in DPR else 99): dpr.append(k)
for pm in body.iter(W('pgMar')):
    if pm.get(W('gutter')) is None: pm.set(W('gutter'), '0')
try:
    nume = doc.part.numbering_part.element
    for ns_ in nume.iter(W('nsid')):
        v = ns_.get(W('val'))
        if v and len(v) < 8: ns_.set(W('val'), v.rjust(8, '0'))
except Exception as ex:
    print('numbering', ex)
sx = doc.settings.element
z = sx.find(W('zoom'))
if z is not None:
    sx.remove(z)
    first = sx.find(W('view'))
    (first.addnext(z) if first is not None else sx.insert(0, z))
STYLE_ORDER = ['name', 'aliases', 'basedOn', 'next', 'link', 'autoRedefine', 'hidden', 'uiPriority', 'semiHidden', 'unhideWhenUsed',
               'qFormat', 'locked', 'personal', 'personalCompose', 'personalReply', 'rsid', 'pPr', 'rPr', 'tblPr', 'trPr', 'tcPr', 'tblStylePr']
TCPR_ORDER = ['cnfStyle', 'tcW', 'gridSpan', 'hMerge', 'vMerge', 'tcBorders', 'shd', 'noWrap', 'tcMar', 'textDirection', 'tcFitText', 'vAlign', 'hideMark']
def reorder(el, order):
    kids = list(el)
    for k in kids: el.remove(k)
    for k in sorted(kids, key=lambda e: order.index(etree.QName(e).localname) if etree.QName(e).localname in order else 99): el.append(k)
for sty in doc.styles.element.iter(W('style')):
    reorder(sty, STYLE_ORDER)
for tcp in doc.styles.element.iter(W('tcPr')):
    reorder(tcp, TCPR_ORDER)
for tcp in body.iter(W('tcPr')):
    reorder(tcp, TCPR_ORDER)

SET_ORDER = "writeProtection view zoom removePersonalInformation removeDateAndTime doNotDisplayPageBoundaries displayBackgroundShape printPostScriptOverText printFractionalCharacterWidth printFormsData embedTrueTypeFonts embedSystemFonts saveSubsetFonts saveFormsData mirrorMargins alignBordersAndEdges bordersDoNotSurroundHeader bordersDoNotSurroundFooter gutterAtTop hideSpellingErrors hideGrammaticalErrors activeWritingStyle proofState formsDesign attachedTemplate linkStyles stylePaneFormatFilter stylePaneSortMethod documentType mailMerge revisionView trackRevisions doNotTrackMoves doNotTrackFormatting documentProtection autoFormatOverride styleLockTheme styleLockQFSet defaultTabStop autoHyphenation consecutiveHyphenLimit hyphenationZone doNotHyphenateCaps showEnvelope summaryLength clickAndTypeStyle defaultTableStyle evenAndOddHeaders bookFoldRevPrinting bookFoldPrinting bookFoldPrintingSheets drawingGridHorizontalSpacing drawingGridVerticalSpacing displayHorizontalDrawingGridEvery displayVerticalDrawingGridEvery doNotUseMarginsForDrawingGridOrigin drawingGridHorizontalOrigin drawingGridVerticalOrigin doNotShadeFormData noPunctuationKerning characterSpacingControl printTwoOnOne strictFirstAndLastChars noLineBreaksAfter noLineBreaksBefore savePreviewPicture doNotValidateAgainstSchema saveInvalidXml ignoreMixedContent alwaysShowPlaceholderText doNotDemarcateInvalidXml saveXmlDataOnly useXSLTWhenSaving saveThroughXslt showXMLTags alwaysMergeEmptyNamespace updateFields hdrShapeDefaults footnotePr endnotePr compat docVars rsids mathPr attachedSchema themeFontLang clrSchemeMapping doNotIncludeSubdocsInStats doNotAutoCompressPictures forceUpgrade captions readModeInkLockDown smartTagType schemaLibrary shapeDefaults doNotEmbedSmartTags decimalSymbol listSeparator".split()
reorder(doc.settings.element, SET_ORDER)

PPR_ORDER = "pStyle keepNext keepLines pageBreakBefore framePr widowControl numPr suppressLineNumbers pBdr shd tabs suppressAutoHyphens kinsoku wordWrap overflowPunct topLinePunct autoSpaceDE autoSpaceDN bidi adjustRightInd snapToGrid spacing ind contextualSpacing mirrorIndents suppressOverlap jc textDirection textAlignment textboxTightWrap outlineLvl divId cnfStyle rPr sectPr pPrChange".split()
for ppr in list(doc.styles.element.iter(W('pPr'))) + list(body.iter(W('pPr'))):
    reorder(ppr, PPR_ORDER)

doc.save(DST)
print('saved', DST)
