"""Editable PowerPoint deck of every figure of the revised Paper I: one slide per panel,
native XY charts (Edit Data), shapes for schematics, cell groups for maps. All text black."""
import sys, pickle, json, numpy as np
sys.path.insert(0, __import__('os').environ.get('PAPER1_ROOT', '..') + '/pptx'); sys.path.insert(0, __import__('os').environ.get('PAPER1_ROOT', '..') + '/analysis'); sys.path.insert(0, __import__('os').environ.get('PAPER1_ROOT', '..') + '/solver')
from engine import *
D = __import__('os').environ.get('PAPER1_ROOT', '..') + '/data/'
C = dict(blue='0000E0', orange='FF8000', green='008000', red='E00000', violet='C000C0', brown='8B4513', ink='000000')
SEQ_O = ['FFFFFF', 'FFFFFF', 'F9A86B', 'E0632A', 'A3360C', '5C1A03']
SEQ_B = ['FFFFFF', 'CFE0F5', '7FB0E6', '2F74C9', '123F8A', '061D45']
def shade(stops, n):
    return [interp_cmap(stops, v) for v in np.linspace(0.35, 1.0, n)]
def ld(n):
    try: return pickle.load(open(D + n + '.pkl', 'rb'))
    except FileNotFoundError: print('missing', n); return None
def ds(a, n=300):
    a = np.asarray(a, float); k = max(1, len(a) // n); return a[::k]
def Ser(name, x, y, color, line=True, dash=None, marker=None, size=6, edge=None):
    x = np.asarray(x, float); y = np.asarray(y, float); m = np.isfinite(x) & np.isfinite(y)
    return dict(name=name, x=[float(v) for v in x[m]], y=[float(v) for v in y[m]], color=color, line=line, dash=dash, marker=marker, size=size, edge=edge or ('FFFFFF' if color != 'FFFFFF' else '000000'))
def XY(fig, panel, title, series, xlab, ylab, logx=False, logy=False, xmin=None, xmax=None, ymin=None, ymax=None):
    xy_slide(dict(fig=fig, panel=panel, title=title, series=series, xlab=xlab, ylab=ylab, logx=logx, logy=logy,
                  xmin=xmin, xmax=xmax, ymin=ymin, ymax=ymax))

def box(s, x, y, w, h, t1, t2, fc):
    b = s.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    b.fill.solid(); b.fill.fore_color.rgb = rgb(fc); b.line.color.rgb = INK; b.line.width = Pt(1.5); b.shadow.inherit = False; b.name = t1
    tf = b.text_frame; tf.word_wrap = True; tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    p = tf.paragraphs[0]; p.alignment = PP_ALIGN.CENTER; r = p.add_run(); r.text = t1
    r.font.bold = True; r.font.size = Pt(18); r.font.name = TNR; r.font.color.rgb = INK
    p2 = tf.add_paragraph(); p2.alignment = PP_ALIGN.CENTER; r2 = p2.add_run(); r2.text = t2
    r2.font.size = Pt(16); r2.font.bold = True; r2.font.name = TNR; r2.font.color.rgb = INK
    return b
def arrow(s, x0, y0, x1, y1, color='000000', w=2.0, name='arrow'):
    c = s.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(x0), Inches(y0), Inches(x1), Inches(y1))
    c.line.color.rgb = rgb(color); c.line.width = Pt(w); c.name = name
    ln = c.line._get_or_add_ln(); te = etree.SubElement(ln, qn('a:tailEnd')); te.set('type', 'triangle')
    return c

# ---------------------------------------------------------------- title
s0 = prs.slides.add_slide(BLANK)
text(s0, 0.8, 2.2, 11.7, 1.4, 'A Reduced-Order Coupled Haemodynamic–Coagulation Model of Pulsatile Thrombus Growth', 34, True, PP_ALIGN.CENTER)
text(s0, 0.8, 3.9, 11.7, 0.6, 'Editable figures (native PowerPoint charts and shapes)', 22, True, PP_ALIGN.CENTER)
text(s0, 0.8, 4.7, 11.7, 0.6, 'Arindam Phani, Subhayan Guha Thakurta, Arkaprovo Ghosal', 20, False, PP_ALIGN.CENTER)
text(s0, 0.8, 5.6, 11.7, 0.9, 'Charts: right-click → Edit Data to change values; legends, markers, axis titles and scales are editable and movable. '
     'Maps are grouped coloured cells with separate text boxes for ticks, labels and colour bar (ungroup to edit).', 16, False, PP_ALIGN.CENTER)

# ---------------------------------------------------------------- Figure 1
s = prs.slides.add_slide(BLANK); text(s, 0.5, 0.3, 12.3, 0.6, 'Figure 1a  Vessel segment, injury, wall layer and boundary conditions', 24, True, name='Title')
ves = s.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(1.6), Inches(2.6), Inches(7.4), Inches(2.0))
ves.fill.solid(); ves.fill.fore_color.rgb = rgb('FFFFFF'); ves.line.color.rgb = INK; ves.line.width = Pt(2.5); ves.shadow.inherit = False; ves.name = 'Lumen'
for y, name, rot in [(2.6, 'Thrombus (upper)', 180), (4.15, 'Thrombus (lower)', 0)]:
    t = s.shapes.add_shape(MSO_SHAPE.TRAPEZOID, Inches(3.3), Inches(y), Inches(2.6), Inches(0.45))
    t.fill.solid(); t.fill.fore_color.rgb = rgb(C['red']); t.line.fill.background(); t.shadow.inherit = False; t.name = name; t.rotation = rot
inj = s.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(3.4), Inches(4.7), Inches(0.9), Inches(0.25))
inj.fill.solid(); inj.fill.fore_color.rgb = rgb(C['brown']); inj.line.fill.background(); inj.shadow.inherit = False; inj.name = 'Injury'
text(s, 3.0, 5.05, 2.0, 0.4, 'injury χ(x)', 18, True, PP_ALIGN.CENTER)
text(s, 3.6, 3.4, 2.4, 0.4, 'thrombus ϕ(x,τ)', 18, True, PP_ALIGN.CENTER)
arrow(s, 1.8, 3.6, 2.8, 3.6, C['blue'], 3, 'flow arrow'); text(s, 1.8, 3.0, 1.2, 0.4, 'A, Q', 18, True, PP_ALIGN.CENTER)
text(s, 6.1, 2.85, 2.8, 0.4, 'core: a, e10, e2', 18, True, PP_ALIGN.CENTER)
text(s, 1.1, 4.75, 1.0, 0.4, 'x = 0', 18, True, PP_ALIGN.CENTER); text(s, 8.5, 4.75, 1.0, 0.4, 'x = L', 18, True, PP_ALIGN.CENTER)
text(s, 0.3, 1.8, 1.8, 0.4, 'p_in(t)', 18, True, PP_ALIGN.CENTER); arrow(s, 1.0, 2.3, 1.6, 2.8, '000000', 2, 'inlet arrow')
wk = box(s, 9.5, 3.0, 3.2, 1.2, 'Windkessel', 'R1, R2, C, p_v', 'FFFFFF')
arrow(s, 9.0, 3.6, 9.5, 3.6, '000000', 2, 'outlet')
zl = box(s, 9.2, 1.0, 3.8, 1.4, 'Wall layer h', 'e10w, e5w, e2w, aw;  k_m ∝ γ_w^(1/3)', 'FFFFFF')
text(s, 0.5, 6.5, 12.3, 0.6, 'All elements are separate shapes and text boxes; drag to rearrange.', 16)
s = prs.slides.add_slide(BLANK); text(s, 0.5, 0.3, 12.3, 0.6, 'Figure 1b  Coupling map', 24, True, name='Title')
W_, H_ = 3.6, 1.3
P_ = {'hd': (0.5, 1.4, 'Pulsatile haemodynamics', 'A, Q (fast, t)', 'FFFFFF'), 'sh': (4.85, 1.4, 'Lumen wall shear', 'γ_w, τ_w from q_l, A_l', 'FFFFFF'),
      'ex': (9.2, 1.4, 'Lévêque exchange', 'w_E ∝ |γ_w|^(1/3)', 'FFFFFF'), 'G': (0.5, 5.2, 'Hydraulic conductance', 'G = G_l(ϕ) + G_c(κ, ϕ)', 'FFFFFF'),
      'th': (4.85, 5.2, 'Thrombus (Cahn–Hilliard)', 'ϕ (slow, τ = Λt)', 'FFFFFF'), 'ch': (9.2, 5.2, 'Wall-layer chemistry', 'Xa, Va, IIa, aw (LF kinetics)', 'FFFFFF')}
for k, (x, y, a, b, fc) in P_.items(): box(s, x, y, W_, H_, a, b, fc)
arrow(s, 4.1, 2.05, 4.85, 2.05); arrow(s, 8.45, 2.05, 9.2, 2.05)
arrow(s, 11.0, 2.7, 11.0, 5.2); text(s, 11.15, 3.6, 1.8, 0.7, 'dilution of Xa, IIa', 16, True)
arrow(s, 6.65, 2.7, 6.65, 5.2); text(s, 4.9, 3.6, 1.65, 0.7, 'erosion ⟨τ_w/τ_e − 1⟩+', 16, True, PP_ALIGN.RIGHT)
arrow(s, 7.9, 2.7, 9.6, 5.2); text(s, 7.2, 3.3, 1.3, 0.7, 'shear activation', 16, True, PP_ALIGN.CENTER)
arrow(s, 9.2, 5.6, 8.45, 5.6); text(s, 8.2, 4.75, 1.2, 0.4, 'growth S', 16, True, PP_ALIGN.CENTER)
arrow(s, 8.45, 6.15, 9.2, 6.15); text(s, 7.0, 6.65, 3.6, 0.4, 'membrane θ(ϕ), surface s', 16, True, PP_ALIGN.CENTER)
arrow(s, 4.85, 5.85, 4.1, 5.85); text(s, 4.0, 5.0, 1.0, 0.4, 'G(ϕ)', 16, True, PP_ALIGN.CENTER)
arrow(s, 2.3, 5.2, 2.3, 2.7); text(s, 2.45, 3.7, 2.2, 0.6, 'friction −AQ/(ρG)', 16, True)

# ---------------------------------------------------------------- Figures 2-8 (match manuscript panels)
SEQ_O = ['FFFFFF', 'FFE0C0', 'FFA040', 'E05000', 'A00000', '500000']
SEQ_B = ['FFFFFF', 'D0E0FF', '80A8FF', '2060E0', '0030A0', '001050']
K5 = [(C['ink'], None), (C['blue'], 'dash'), (C['red'], 'dashDot'), (C['green'], 'sysDot'), (C['violet'], 'dash')]
V = ld('verify_steady_wave_cycle_energy'); G = ld('grid'); L = ld('lambda'); M = ld('main')
n2 = json.load(open(D + 'num_fig2.json'))
st = V['steady']
XY(2, 'a', 'Steady flow against the exact solution', [Ser('exact solution', st[400]['xe'][::20] * 1e3, st[400]['pe'][::20] / 1e3, C['ink']),
   Ser('numerical, N = 50', st[50]['x'][::3] * 1e3, st[50]['p'][::3] / 1e3, C['red'], False, marker='circle'),
   Ser('numerical, N = 200', st[200]['x'][::25] * 1e3, st[200]['p'][::25] / 1e3, C['blue'], False, marker='square')], 'axial position x (mm)', 'pressure p (kPa)')
ser = []
for key, c, d, lab in [('frictionless', C['blue'], None, 'without wall friction'), ('friction', C['red'], 'dash', 'with wall friction')]:
    w = V['wave'][key]
    ser += [Ser(lab + ', x = L/4', ds(w['T']) * 1e3, ds(w['p1']), c, True, d), Ser(lab + ', x = 3L/4', ds(w['T']) * 1e3, ds(w['p2']), c, True, d)]
XY(2, 'b', 'Linear pressure pulse', ser, 'time t (ms)', 'pressure pulse p − p0 (Pa)', xmin=0, xmax=60)
ser = []
for lab, k, c, m in [('thrombus field φ', 'phi', C['red'], 'circle'), ('thrombus volume V', 'V', C['violet'], 'diamond'), ('outlet flow waveform', 'Q', C['blue'], 'square'), ('pressure waveform', 'p', C['green'], 'triangle')]:
    ser.append(Ser(lab, [50, 100, 200, 400], n2['E'][k], c, True, None, m))
XY(2, 'c', 'Grid convergence (reference N = 800)', ser, 'number of grid cells N', 'relative error', True, True)
ser = [Ser(lab, L[key]['tau'] / 60, L[key]['V'] * 1e6, c, True, d) for key, (c, d), lab in
       zip(['Lam=1', 'Lam=10', 'Lam=20', 'Lam=40'], K5, ['no acceleration (Λ = 1)', 'Λmax = 10', 'Λmax = 20 (used)', 'Λmax = 40'])]
XY(2, 'd', 'Slow-time acceleration', ser, 'time after injury τ (min)', 'thrombus volume V (mL)', xmin=0, xmax=20)

c = V['cycle']; t = (c['t'] - c['t'][0]) / (c['t'][-1] - c['t'][0])
sel = [(0, C['ink'], None, 'inlet, x = 0'), (2, C['blue'], 'dash', 'mid-segment, x = L/2'), (4, C['red'], 'dashDot', 'outlet, x = L')]
XY(3, 'a', 'Pressure over one healthy cycle', [Ser(l, ds(t), ds(c['p'][:, j]) / 1e3, col, True, d) for j, col, d, l in sel], 'time in cardiac cycle t/Tc', 'pressure p (kPa)', xmin=0, xmax=1)
XY(3, 'b', 'Flow over one healthy cycle', [Ser(l, ds(t), ds(c['Q'][:, j]) * 1e6, col, True, d) for j, col, d, l in sel], 'time in cardiac cycle t/Tc', 'flow rate Q (mL/s)', xmin=0, xmax=1)
XY(3, 'c', 'Mechanical power', [Ser('power entering at inlet', ds(t), ds(c['P0']) * 1e3, C['blue']), Ser('power leaving at outlet', ds(t), ds(c['PL']) * 1e3, C['red'], True, 'dash'),
   Ser('rate of change of stored energy', ds(t), ds(c['dEdt']) * 1e3, C['ink'], True, 'dashDot')], 'time in cardiac cycle t/Tc', 'mechanical power (mW)', xmin=0, xmax=1)
bb = M['baseline']; keys = np.array(sorted(bb['snaps'])); sn = bb['snaps'][keys[np.argmin(abs(keys - 300))]]; x = bb['x'] * 1e3
XY(3, 'd', 'Wall-layer and core chemistry 5 min after injury', [Ser('factor Va, wall layer', x, np.maximum(sn['e5w'], 1e-6), C['violet'], True, 'dash'),
   Ser('thrombin, wall layer', x, np.maximum(sn['e2w'], 1e-6), C['red']), Ser('factor Xa, wall layer', x, np.maximum(sn['e10w'], 1e-6), C['blue'], True, 'dashDot'),
   Ser('thrombin, lumen core', x, np.maximum(sn['e2'], 1e-6), C['red'], True, 'sysDot')], 'axial position x (mm)', 'concentration (nM)', False, True, 30, 90, 1e-5, 1e3)

n4 = json.load(open(D + 'num_fig4.json')); rows = pickle.load(open(D + 'fig4_rows.pkl', 'rb'))
gg = np.array(n4['curve_g'])
ser = [Ser('RT = 1 (threshold TF*)', gg, n4['curve_TF'], C['ink']), Ser('predicted lag = 10 min', gg, n4['curve10'], C['ink'], True, 'dash')]
for dp, col, mk, nm, lt in [(0.0, C['blue'], 'square', 'steady inflow', '9999FF'), (5.33e3, C['red'], 'circle', 'pulsatile inflow', 'FF9999')]:
    for ig, tag in [(True, 'burst within 10 min'), (False, 'no burst')]:
        w = [r for r in rows if r['dp'] == dp and r['ign'] == ig]
        if w: ser.append(Ser('%s, %s' % (nm, tag), [r['gm'] for r in w], [r['TF'] for r in w], col if ig else lt, False, marker=mk, size=8, edge=col))
XY(4, 'a', 'When does a thrombin burst occur?', ser, 'mean wall shear rate (1/s)', 'tissue factor TF (fmol/cm²)', True, True, 100, 2500, 0.005, 1.5)
ser = [Ser('equality', np.logspace(0.9, 3, 30), np.logspace(0.9, 3, 30), C['ink'], True, 'dash')]
for dp, col, mk, nm in [(0.0, C['blue'], 'square', 'steady inflow'), (5.33e3, C['red'], 'circle', 'pulsatile inflow')]:
    w = [r for r in rows if r['dp'] == dp and r['ign'] and np.isfinite(r['lag_th'])]
    ser.append(Ser(nm, [r['lag'] for r in w], [r['lag_th'] for r in w], col, False, marker=mk, size=8))
XY(4, 'b', 'Lag: Proposition 3 against simulation', ser, 'simulated lag to 1 nM thrombin (s)', 'predicted lag (s)', True, True, 8, 1000, 8, 1000)
import theory, model
P0 = model.baseline(); gb = pickle.load(open(D + 'gamma_cycles.pkl', 'rb'))[(1.0, 5.33e3)]
tfs = np.logspace(np.log10(0.06), 1.2, 60); lg = []
for v in tfs:
    Q = dict(P0); Q['TF'] = v; lg.append(theory.ignition(Q, gb)['lag'])
ws = [r for r in rows if r['fR'] == 1.0 and r['dp'] == 5.33e3 and r['ign']]
lt = n4['tf_lag_sim']
XY(4, 'c', 'Lag against tissue factor at baseline flow', [Ser('Proposition 3', tfs, lg, C['ink']),
   Ser('simulation, no growth', [r['TF'] for r in ws], [r['lag'] for r in ws], C['red'], False, marker='circle', size=8),
   Ser('simulation, with growth', [a for a, _ in lt], [b_ for _, b_ in lt], '9999FF', False, marker='square', size=8, edge=C['blue'])],
   'tissue factor TF (fmol/cm²)', 'lag to 1 nM thrombin (s)', True, True, 0.04, 15, 1.5, 3000)

x = bb['x'] * 1e3; tq = np.arange(0, 30.01, 0.5); PHI = np.array([bb['snaps'][k]['phi'] for k in keys])
Z = np.array([np.interp(tq * 60, keys, PHI[:, i]) for i in range(len(x))]).T; m = (x >= 30) & (x <= 90)
heat_slide(dict(fig=5, panel='a', title='Thrombus occupancy φ(x, τ)', x=list(x[m]), y=list(tq), z=np.clip(Z[:, m], 0, 1).tolist(),
                step=(1, 1), vmin=0, vmax=1, stops=SEQ_O, xlab='axial position x (mm)', ylab='time after injury τ (min)', cbar='φ'))
sn_ = lambda tm: bb['snaps'][keys[np.argmin(abs(keys - 60 * tm))]]
T4 = [1, 5, 15, 30]
XY(5, 'b', 'Occupancy profiles', [Ser('τ = %d min' % tm, x, sn_(tm)['phi'], cc, True, d) for tm, (cc, d) in zip(T4, K5)], 'axial position x (mm)', 'thrombus occupancy φ', xmin=30, xmax=90)
XY(5, 'c', 'Wall thrombin profiles', [Ser('τ = %d min' % tm, x, np.maximum(sn_(tm)['e2w'], 1e-4), cc, True, d) for tm, (cc, d) in zip(T4, K5)],
   'axial position x (mm)', 'wall thrombin (nM)', False, True, 30, 90, 1e-3, 300)
tau = bb['tau'] / 60
XY(5, 'd', 'Peak occupancy and volume', [Ser('peak φ', tau, bb['phimax'], C['red']), Ser('volume V/V30', tau, bb['V'] / bb['V'][-1], C['blue'], True, 'dash')],
   'time after injury τ (min)', 'normalised value', xmin=0, xmax=30, ymin=0, ymax=1.15)
XY(5, 'e', 'Ignition', [Ser('thrombin', np.maximum(bb['tau'], 1), bb['e2wmax'], C['red']), Ser('factor Va', np.maximum(bb['tau'], 1), bb['e5wmax'], C['violet'], True, 'dash')],
   'time after injury τ (s)', 'peak wall level (nM)', True, True, 1, 1800, 1e-3, 2e3)
ext = np.array([(x[bb['snaps'][k]['phi'] > 0.1].min(), x[bb['snaps'][k]['phi'] > 0.1].max()) if (bb['snaps'][k]['phi'] > 0.1).any() else (np.nan, np.nan) for k in keys])
XY(5, 'f', 'Edges of the deposit', [Ser('downstream edge', keys / 60, ext[:, 1], C['red'], True, None, 'circle', 5), Ser('upstream edge', keys / 60, ext[:, 0], C['blue'], True, 'dash', 'square', 5)],
   'time after injury τ (min)', 'deposit edge (mm)', xmin=0, xmax=30, ymin=34, ymax=82)

oo = M['occlusive']; P = bb['P']
ser = []; ser2 = []
for (k, wv), (cc, d) in zip(sorted(bb['waves'].items()), K5):
    tt = np.linspace(0, 1, len(wv['Q']), endpoint=False)
    ser.append(Ser('τ = %d min' % round(k / 60), ds(tt), ds(wv['Q']) * 1e6, cc, True, d)); ser2.append(Ser('τ = %d min' % round(k / 60), ds(tt), ds(wv['p34']) / 1e3, cc, True, d))
XY(6, 'a', 'Outlet flow over one cycle', ser, 'time in cycle t/Tc', 'outlet flow (mL/s)', xmin=0, xmax=1)
XY(6, 'b', 'Pressure at 3L/4 over one cycle', ser2, 'time in cycle t/Tc', 'pressure at x = 3L/4 (kPa)', xmin=0, xmax=1)
XY(6, 'c', 'Waveform measures relative to healthy', [Ser('mean flow', tau, bb['Qmean'] / bb['Qmean'][0], C['ink']), Ser('first harmonic', tau, bb['Q1'] / bb['Q1'][0], C['blue'], True, 'dash'),
   Ser('peak-to-trough', tau, bb['Qpp'] / bb['Qpp'][0], C['red'], True, 'dashDot'), Ser('pulse pressure', tau, bb['pp07'] / bb['pp07'][0], C['green'], True, 'sysDot')],
   'time after injury τ (min)', 'fraction of healthy value', xmin=0, xmax=30, ymin=0, ymax=1.05)
w1 = 2 * np.pi / P['Tc']; Zwk = lambda w: P['R1'] + P['R2'] / (1 + 1j * w * P['R2'] * P['C']); Rs0 = bb['Rs'][0]
XY(6, 'd', 'Lumped transfer function against the full model', [Ser('mean flow, full model', tau, bb['Qmean'] / bb['Qmean'][0], C['ink']), Ser('1st harmonic, full model', tau, bb['Q1'] / bb['Q1'][0], C['blue']),
   Ser('mean flow, lumped (E1)', tau, (Rs0 + P['R1'] + P['R2']) / (bb['Rs'] + P['R1'] + P['R2']), C['ink'], True, 'dash'),
   Ser('1st harmonic, lumped (E1)', tau, np.abs(Rs0 + Zwk(w1)) / np.abs(bb['Rs'] + Zwk(w1)), C['blue'], True, 'dash')], 'time after injury τ (min)', 'fraction of healthy value', xmin=0, xmax=30, ymin=0.5, ymax=1.03)
XY(6, 'e', 'Viscous dissipation', [Ser('in the open lumen', tau, bb['Dv'] * 1e3, C['blue']), Ser('inside the clot', tau[bb['Dth'] > 1e-12], bb['Dth'][bb['Dth'] > 1e-12] * 1e3, C['red'], True, 'dash')],
   'time after injury τ (min)', 'viscous dissipation (mW)', False, True, 0, 30, 1e-6, 100)
to = oo['tau'] / 60
XY(6, 'f', 'Without erosion (ke = 0)', [Ser('peak φ, ke = 0', to, oo['phimax'], C['red']), Ser('mean flow, ke = 0', to, oo['Qmean'] / oo['Qmean'][0], C['blue'], True, 'dash'),
   Ser('mean flow, baseline', tau, bb['Qmean'] / bb['Qmean'][0], C['ink'], True, 'sysDot')], 'time after injury τ (min)', 'occupancy or flow fraction', xmin=0, xmax=30, ymin=0, ymax=1.15)

R = ld('sens_ks')
XY(7, 'a', 'Shear activation: thrombus volume', [Ser('ks = %g /s' % v, R['ks=%g' % v]['tau'] / 60, R['ks=%g' % v]['V'] * 1e6, cc, True, d) for v, (cc, d) in zip([0, 2, 20], K5)],
   'time after injury τ (min)', 'thrombus volume V (mL)', xmin=0, xmax=30, ymin=0, ymax=0.9)
XY(7, 'b', 'Shear activation: mean flow', [Ser('ks = %g /s' % v, R['ks=%g' % v]['tau'] / 60, R['ks=%g' % v]['Qmean'] / R['ks=%g' % v]['Qmean'][0], cc, True, d) for v, (cc, d) in zip([0, 2, 20], K5)],
   'time after injury τ (min)', 'mean flow / healthy', xmin=0, xmax=30, ymin=0.8, ymax=1.01)
R = ld('sens_kappa'); kap = sorted({R[k]['P']['kappa'] for k in R})
XY(7, 'c', 'Clot permeability', [Ser('mural (baseline)', kap, [R['base k=%g' % k]['Qmean'][-1] / R['base k=%g' % k]['Qmean'][0] for k in kap], C['blue'], True, 'dash', 'square', 7),
   Ser('occluding (ke = 0)', kap, [R['occl k=%g' % k]['Qmean'][-1] / R['occl k=%g' % k]['Qmean'][0] for k in kap], C['red'], True, None, 'circle', 7)],
   'clot permeability κ∥ (m²)', 'mean flow / healthy at 30 min', True, True)
R = ld('sens_dp'); ks_ = sorted(R, key=lambda k: R[k]['P']['dp']); dp = [R[k]['P']['dp'] / 1e3 for k in ks_]
f0 = lambda f: np.array([f(R[k]) for k in ks_]) / f(R[ks_[0]])
XY(7, 'd', 'Pulse pressure at fixed mean pressure', [Ser('peak occupancy', dp, f0(lambda r: r['phimax'][-1]), C['ink'], True, None, 'circle'),
   Ser('thrombus volume', dp, f0(lambda r: r['V'][-1]), C['green'], True, 'sysDot', 'triangle'),
   Ser('resistance added', dp, f0(lambda r: r['Rs'][-1] - r['Rs'][0]), C['red'], True, 'dash', 'square'),
   Ser('fall in mean flow', dp, f0(lambda r: 1 - r['Qmean'][-1] / r['Qmean'][0]), C['blue'], True, 'dashDot', 'diamond')],
   'pulse pressure Δp (kPa)', 'ratio to value at Δp = 0', ymin=0.7, ymax=1.12)
R = ld('sens_tf'); ks_ = sorted(R, key=lambda k: R[k]['P']['TF'])
XY(7, 'e', 'Tissue factor: thrombus volume', [Ser('TF = %g' % R[k]['P']['TF'], R[k]['tau'] / 60, R[k]['V'] * 1e6, cc, True, d) for k, (cc, d) in zip(ks_, K5)],
   'time after injury τ (min)', 'thrombus volume V (mL)', xmin=0, xmax=30)
XY(7, 'f', 'Tissue factor: mean flow', [Ser('TF = %g' % R[k]['P']['TF'], R[k]['tau'] / 60, R[k]['Qmean'] / R[k]['Qmean'][0], cc, True, d) for k, (cc, d) in zip(ks_, K5)],
   'time after injury τ (min)', 'mean flow / healthy', xmin=0, xmax=30, ymin=0.76, ymax=1.01)

import glob, plateau as PL
runs = [pickle.load(open(f, 'rb')) for f in sorted(glob.glob(D + 'regime/*.pkl'))]
gam0 = c['gam_mean'][100]; tau0 = P0['mu'] * gam0
mur = [(r['P']['ks'] / r['P']['kpla'], r['P']['ke'] / r['P']['kg'], r) for r in runs if r['Qmean'][-1] / r['Qmean'][0] > 0.1]
occ = [(r['P']['ks'] / r['P']['kpla'], r['P']['ke'] / r['P']['kg'], r) for r in runs if r['Qmean'][-1] / r['Qmean'][0] <= 0.1]
XY(8, 'a', 'Regime map (Er = 0 plotted at 1e-4; Sa = 0 at 0.4)', [Ser('mural thrombus', [max(a, 0.4) for a, _, _ in mur], [max(e, 1e-4) for _, e, _ in mur], C['blue'], False, marker='circle', size=8),
   Ser('occluding thrombus', [max(a, 0.4) for a, _, _ in occ], [max(e, 1e-4) for _, e, _ in occ], C['ink'], False, marker='square', size=8)],
   'shear-activation number Sa = ks/kpla', 'erosion number Er = ke/kg', True, True, 0.25, 100, 5e-5, 2)
eg = np.logspace(np.log10(1.5e-3), np.log10(0.6), 40); ser = []
for sa, (cc, d), mk in zip([0, 4, 40], K5, ['circle', 'square', 'triangle']):
    P = model.baseline(); P['ks'] = sa * P['kpla']; pr = []
    for e in eg:
        P['ke'] = e * P['kg']; pr.append(PL.plateau(P, gam0, tau0))
    ser.append(Ser('Sa = %g, balance (27)' % sa, eg, pr, cc, True, d))
    pts = [(e, r['phimax'][-1]) for a, e, r in mur if abs(a - sa) < 1e-9 and e > 0]
    ser.append(Ser('Sa = %g, simulation' % sa, [p[0] for p in pts], [p[1] for p in pts], cc, False, marker=mk, size=8))
XY(8, 'b', 'Plateau occupancy: growth–erosion balance against simulation', ser, 'erosion number Er', 'plateau occupancy', True, False, 1.5e-3, 0.6, 0.78, 1.0)
bx = np.logspace(-3, 0.5, 60)
pts = [(PL.blockage(r['P'], r['x'], r['final']['phi'])[0], r['Qmean'][-1] / r['Qmean'][0]) for _, _, r in mur]
XY(8, 'c', 'Collapse of the flow loss onto the blockage number', [Ser('1/(1 + B)', bx, 1 / (1 + bx), C['ink']),
   Ser('simulations (regime map)', [p[0] for p in pts], [p[1] for p in pts], C['blue'], False, marker='circle', size=7)],
   'blockage number B', 'mean flow / healthy', True, False, 1e-3, 3, 0.3, 1.05)

prs.save(__import__('os').environ.get('PAPER1_ROOT', '..') + '/pptx/Paper1_Figures_Editable.pptx')
print('slides:', len(prs.slides))
