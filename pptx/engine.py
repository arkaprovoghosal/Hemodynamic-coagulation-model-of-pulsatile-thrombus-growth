"""Slide engine for the editable figure deck (native charts, shapes)."""
import json, copy
import numpy as np
from lxml import etree
from pptx import Presentation
from pptx.util import Inches, Pt, Emu
from pptx.dml.color import RGBColor
from pptx.chart.data import XyChartData, CategoryChartData
from pptx.enum.chart import XL_CHART_TYPE, XL_LEGEND_POSITION, XL_MARKER_STYLE, XL_TICK_LABEL_POSITION
from pptx.enum.shapes import MSO_SHAPE, MSO_CONNECTOR
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.enum.dml import MSO_LINE_DASH_STYLE
from pptx.oxml.ns import qn

TNR = 'Times New Roman'
prs = Presentation(); prs.slide_width = Inches(13.333); prs.slide_height = Inches(7.5)
BLANK = prs.slide_layouts[6]
INK = INK2 = RGBColor(0, 0, 0)
rgb = lambda h: RGBColor.from_string(h)
SEQ = ['f3f7fd', 'b9d3f2', '5d9be3', '2a78d6', '164f96', '0b2e5c']
DIV = ['164f96', '5d9be3', 'e9e8e4', 'f09a72', 'b8401a']

def interp_cmap(stops, t):
    t = min(max(t, 0.0), 1.0) * (len(stops) - 1); i = min(int(t), len(stops) - 2); f = t - i
    a = np.array([int(stops[i][k:k + 2], 16) for k in (0, 2, 4)]); b = np.array([int(stops[i + 1][k:k + 2], 16) for k in (0, 2, 4)])
    c = (a + (b - a) * f).round().astype(int)
    return '%02X%02X%02X' % tuple(c)

def text(slide, x, y, w, h, s, size=14, bold=True, align=PP_ALIGN.LEFT, color=INK, italic=False, anchor=MSO_ANCHOR.TOP, name=None):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame; tf.word_wrap = True; tf.vertical_anchor = anchor
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    p = tf.paragraphs[0]; p.alignment = align
    r = p.add_run(); r.text = s; f = r.font; f.size = Pt(size); f.bold = bold; f.italic = italic; f.name = TNR; f.color.rgb = color
    if name: tb.name = name
    return tb


_NEXT_ID = [100000]
def fast_rects(group, rects):
    """rects: list of (x, y, w, h, hexcolor) in inches; appended as raw XML (python-pptx id lookup is quadratic)."""
    tmpl = group.shapes.add_shape(MSO_SHAPE.RECTANGLE, 0, 0, Inches(0.1), Inches(0.1))
    tmpl.fill.solid(); tmpl.fill.fore_color.rgb = RGBColor(0, 0, 0); tmpl.line.fill.background(); tmpl.shadow.inherit = False
    el = tmpl._element; parent = el.getparent(); parent.remove(el)
    st_ = el.find(qn('p:style'))
    if st_ is not None: el.remove(st_)
    for (x, y, w, h, col) in rects:
        e = copy.deepcopy(el); _NEXT_ID[0] += 1
        e.find('.//' + qn('p:cNvPr')).set('id', str(_NEXT_ID[0])); e.find('.//' + qn('p:cNvPr')).set('name', 'cell %d' % _NEXT_ID[0])
        off = e.find('.//' + qn('a:off')); ext = e.find('.//' + qn('a:ext'))
        off.set('x', str(int(Inches(x)))); off.set('y', str(int(Inches(y)))); ext.set('cx', str(int(Inches(w + 0.012)))); ext.set('cy', str(int(Inches(h + 0.012))))
        e.find('.//' + qn('a:srgbClr')).set('val', col)
        ln = e.find('.//' + qn('a:ln'))
        for c_ in list(ln): ln.remove(c_)
        ln.set('w', '6350'); sf = etree.SubElement(ln, qn('a:solidFill')); etree.SubElement(sf, qn('a:srgbClr')).set('val', col)
        parent.append(e)
    # recompute group extents
    xs = [r[0] for r in rects]; ys = [r[1] for r in rects]; xe = [r[0] + r[2] for r in rects]; ye = [r[1] + r[3] for r in rects]
    gx, gy, gw, gh = int(Inches(min(xs))), int(Inches(min(ys))), int(Inches(max(xe) - min(xs))), int(Inches(max(ye) - min(ys)))
    xfrm = group._element.find(qn('p:grpSpPr')).find(qn('a:xfrm'))
    if xfrm is None:
        xfrm = etree.SubElement(group._element.find(qn('p:grpSpPr')), qn('a:xfrm'))
    for tag, a, b in [('a:off', gx, gy), ('a:ext', gw, gh), ('a:chOff', gx, gy), ('a:chExt', gw, gh)]:
        el2 = xfrm.find(qn(tag))
        if el2 is None: el2 = etree.SubElement(xfrm, qn(tag))
        if tag in ('a:off', 'a:chOff'): el2.set('x', str(a)); el2.set('y', str(b))
        else: el2.set('cx', str(a)); el2.set('cy', str(b))

def header(slide, panel):
    text(slide, 0.5, 0.3, 12.3, 0.6, 'Figure %d%s  %s' % (panel['fig'], panel['panel'], panel['title']), 24, True, name='Title')

def style_axis(ax, title, log=False, vmin=None, vmax=None):
    ax.has_major_gridlines = False
    ax.format.line.width = Pt(1.25)
    ax.format.line.color.rgb = INK2
    ax.tick_labels.font.size = Pt(16); ax.tick_labels.font.name = TNR; ax.tick_labels.font.color.rgb = INK; ax.tick_labels.font.bold = True
    ax.has_title = True; ax.axis_title.text_frame.text = title
    for p in ax.axis_title.text_frame.paragraphs:
        for r in p.runs:
            r.font.size = Pt(18); r.font.name = TNR; r.font.bold = True; r.font.color.rgb = INK
    if vmin is not None: ax.minimum_scale = vmin
    if vmax is not None: ax.maximum_scale = vmax
    if log:
        ax.tick_labels.number_format = '0E+0'; ax.tick_labels.number_format_is_linked = False
        sc = ax._element.find(qn('c:scaling'))
        lb = etree.SubElement(sc, qn('c:logBase')); lb.set('val', '10')
        sc.remove(lb); sc.insert(0, lb)
    ax.tick_label_position = XL_TICK_LABEL_POSITION.LOW

DASH = {'dash': MSO_LINE_DASH_STYLE.DASH, 'sysDot': MSO_LINE_DASH_STYLE.ROUND_DOT, 'dashDot': MSO_LINE_DASH_STYLE.DASH_DOT}
MARK = {'circle': XL_MARKER_STYLE.CIRCLE, 'square': XL_MARKER_STYLE.SQUARE, 'triangle': XL_MARKER_STYLE.TRIANGLE, 'diamond': XL_MARKER_STYLE.DIAMOND, 'star': XL_MARKER_STYLE.STAR}

def xy_slide(panel):
    s = prs.slides.add_slide(BLANK); header(s, panel)
    cd = XyChartData()
    for se in panel['series']:
        ser = cd.add_series(se['name'])
        pts = list(zip(se['x'], se['y']))
        if len(pts) == 1: pts = pts * 2          # single-point series: duplicate so every renderer draws the marker
        for a, b in pts:
            ser.add_data_point(a, b)
    gf = s.shapes.add_chart(XL_CHART_TYPE.XY_SCATTER_LINES_NO_MARKERS, Inches(0.5), Inches(1.1), Inches(12.3), Inches(6.1), cd)
    gf.name = 'Chart %d%s' % (panel['fig'], panel['panel'])
    ch = gf.chart; ch.font.name = TNR; ch.font.size = Pt(14)
    ch.has_legend = True; ch.legend.position = XL_LEGEND_POSITION.RIGHT; ch.legend.include_in_layout = False
    ch.legend.font.size = Pt(15); ch.legend.font.name = TNR; ch.legend.font.bold = True
    for se, plot_ser in zip(panel['series'], ch.plots[0].series):
        plot_ser.smooth = False
        ln = plot_ser.format.line
        if se['line']:
            ln.color.rgb = rgb(se['color']); ln.width = Pt(1.75)
            if se.get('dash'): ln.dash_style = DASH[se['dash']]
        else:
            ln.fill.background()
        mk = plot_ser.marker
        if se.get('marker'):
            mk.style = MARK[se['marker']]; mk.size = int(se.get('size', 7)) + 2
            mk.format.fill.solid(); mk.format.fill.fore_color.rgb = rgb(se['color'])
            mk.format.line.color.rgb = rgb(se.get('edge', 'FFFFFF')); mk.format.line.width = Pt(1.5)
        else:
            mk.style = XL_MARKER_STYLE.NONE
    style_axis(ch.category_axis, panel['xlab'], panel['logx'], panel.get('xmin'), panel.get('xmax'))
    style_axis(ch.value_axis, panel['ylab'], panel['logy'], panel.get('ymin'), panel.get('ymax'))
    for se, plot_ser in zip(panel['series'], ch.plots[0].series):
        if se.get('label'):
            dl = plot_ser.points[0].data_label; dl.has_text_frame = True; dl.text_frame.text = se['label']
            dl.position = __import__('pptx.enum.chart', fromlist=['XL_LABEL_POSITION']).XL_LABEL_POSITION.RIGHT
            for p in dl.text_frame.paragraphs:
                for r in p.runs: r.font.size = Pt(13); r.font.name = TNR
    # blanks as gaps
    dba = ch._chartSpace.find('.//' + qn('c:dispBlanksAs'))
    return s

def heat_slide(panel):
    s = prs.slides.add_slide(BLANK); header(s, panel)
    x = np.array(panel['x']); y = np.array(panel['y']); z = np.array(panel['z'])
    sx, sy = panel['step']; x = x[::sx]; z = z[::sy, ::sx]; y = y[::sy]
    stops = panel.get('stops') or (DIV if panel.get('diverging') else (SEQ[::-1] if panel.get('reverse') else SEQ))
    X0, Y0, Wp, Hp = 1.5, 1.2, 9.6, 5.0
    nx, ny = len(x), len(y); cw, chh = Wp / nx, Hp / ny
    grp = s.shapes.add_group_shape(); grp.name = 'Heat map cells (ungroup to edit)'
    rects = []
    for j in range(ny):
        for i in range(nx):
            t = (z[j, i] - panel['vmin']) / (panel['vmax'] - panel['vmin'])
            rects.append((X0 + i * cw, Y0 + Hp - (j + 1) * chh, cw, chh, interp_cmap(stops, t)))
    fast_rects(grp, rects)
    fr = s.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(X0), Inches(Y0), Inches(Wp), Inches(Hp))
    fr.fill.background(); fr.line.color.rgb = INK2; fr.line.width = Pt(0.75); fr.shadow.inherit = False; fr.name = 'Plot frame'
    from matplotlib.ticker import MaxNLocator
    def ticks(vals, n=5):
        t = MaxNLocator(n).tick_values(vals.min(), vals.max())
        return t[(t >= vals.min() - 1e-9) & (t <= vals.max() + 1e-9)]
    for v in ticks(x):
        px = X0 + (v - x.min()) / (x.max() - x.min()) * Wp
        text(s, px - 0.5, Y0 + Hp + 0.08, 1.0, 0.3, '%g' % round(float(v), 2), 14, align=PP_ALIGN.CENTER, color=INK2)
    for v in ticks(y):
        py = Y0 + Hp - (v - y.min()) / (y.max() - y.min()) * Hp
        text(s, X0 - 1.05, py - 0.15, 0.95, 0.3, '%g' % round(float(v), 2), 14, align=PP_ALIGN.RIGHT, color=INK2)
    text(s, X0, Y0 + Hp + 0.45, Wp, 0.4, panel['xlab'], 16, align=PP_ALIGN.CENTER, name='x-axis label')
    yl = text(s, X0 - 1.45 - 2.3, Y0 + Hp / 2 - 0.2, 5.0, 0.4, panel['ylab'], 16, align=PP_ALIGN.CENTER, name='y-axis label'); yl.rotation = -90
    # colour bar
    cb = s.shapes.add_group_shape(); cb.name = 'Colour bar'
    CX, CW = X0 + Wp + 0.4, 0.3; nb = 40
    fast_rects(cb, [(CX, Y0 + Hp - (k + 1) * Hp / nb, CW, Hp / nb, interp_cmap(stops, (k + 0.5) / nb)) for k in range(nb)])
    for v in MaxNLocator(5).tick_values(panel['vmin'], panel['vmax']):
        if v < panel['vmin'] - 1e-9 or v > panel['vmax'] + 1e-9: continue
        py = Y0 + Hp - (v - panel['vmin']) / (panel['vmax'] - panel['vmin']) * Hp
        text(s, CX + CW + 0.1, py - 0.15, 0.9, 0.3, '%g' % round(float(v), 3), 13, color=INK2)
    cl = text(s, CX + CW + 0.95 - 2.0, Y0 + Hp / 2 - 0.2, 4.4, 0.4, panel['cbar'], 15, align=PP_ALIGN.CENTER, name='Colour-bar label'); cl.rotation = -90
    return s

