"""Assemble the final manuscript markdown: fill computed numbers, tables, figures, equation and citation numbers."""
import re, json, pickle, numpy as np, sys, glob
sys.path.insert(0, __import__('os').environ.get('PAPER1_ROOT', '..') + '/build'); sys.path.insert(0, __import__('os').environ.get('PAPER1_ROOT', '..') + '/solver'); sys.path.insert(0, __import__('os').environ.get('PAPER1_ROOT', '..') + '/analysis')
from refs import REFS
import tables, model, theory
D = __import__('os').environ.get('PAPER1_ROOT', '..') + '/data/'; FIG = __import__('os').environ.get('PAPER1_ROOT', '..') + '/figs/'
md = open(__import__('os').environ.get('PAPER1_ROOT', '..') + '/build/manuscript.md').read()
J = lambda n: json.load(open(D + 'num_%s.json' % n))
n2, n3, n4, n6, n7, n8 = J('fig2'), J('fig3'), J('fig4'), J('fig6'), J('fig7'), J('fig8')
M = pickle.load(open(D + 'main.pkl', 'rb')); b = M['baseline']; P = b['P']
def sci(v, d=2):
    m, e = ('%.*e' % (d - 1, v)).split('e'); return '$%s\\times10^{%d}$' % (m, int(e))
def f(v, d=1): return '%.*f' % (d, v)

# admissibility over every run
amin, amax, phmin, phmax = 1, 0, 0, 0
for fn in glob.glob(D + '*.pkl'):
    R = pickle.load(open(fn, 'rb'))
    if not isinstance(R, dict): continue
    for r in R.values():
        if isinstance(r, dict) and 'amin' in r:
            amin = min(amin, r['amin']); amax = max(amax, r['amax']); phmin = min(phmin, r['phimin_all']); phmax = max(phmax, r['phimax_all'])
# baseline growth numbers
x = b['x'] * 1e3; keys = np.array(sorted(b['snaps'])); last = b['snaps'][keys[-1]]
m = last['phi'] > 0.1; i1 = np.argmax(b['phimax'] > 0.95 * b['phimax'][-1])
ext = np.array([(x[b['snaps'][k]['phi'] > 0.1].min(), x[b['snaps'][k]['phi'] > 0.1].max()) if (b['snaps'][k]['phi'] > 0.1).any() else (np.nan, np.nan) for k in keys])
late = keys / 60 >= 10; speed = np.polyfit(keys[late] / 60, ext[late, 1], 1)[0]
inj = (x >= 45) & (x <= 55)
tau_pl = np.mean([b['snaps'][k]['tau'][inj].max() for k in keys if k > 600])
lag_sim = np.interp(1.0, b['e2wmax'][:np.argmax(b['e2wmax'] > 1) + 1], b['tau'][:np.argmax(b['e2wmax'] > 1) + 1])
# fast time actually integrated (dtau / Lambda)
tt = b['tau']; fast = np.sum(np.diff(tt) / b['Lam'][1:])
# lumped quantities (Appendix E)
w1 = 2 * np.pi / P['Tc']; Ls = P['rho'] * P['L'] / P['A0']; Cs = P['L'] * 2 * P['A0']**1.5 / P['beta']
g = pickle.load(open(D + 'gamma_cycles.pkl', 'rb'))[(1.0, 5.33e3)]
th = theory.ignition(P, g)
lev_t = (P['lm']**2 / (np.mean(np.abs(g))**2 * P['DE']))**(1 / 3)
import plateau as PLT
_c = pickle.load(open(D + 'verify_steady_wave_cycle_energy.pkl', 'rb'))['cycle']
phistar = PLT.plateau(P, _c['gam_mean'][100], P['mu'] * _c['gam_mean'][100])
Bbase = PLT.blockage(P, b['x'], b['final']['phi'])[0]
LL = pickle.load(open(D + 'lambda.pkl', 'rb')); SD = pickle.load(open(D + 'sens_dp.pkl', 'rb'))
lam = n2['dV_Lam=10'], n2['dV_Lam=20'], n2['dV_Lam=40']
cl = n2['cpu_lam']; sp = [cl['Lam=1'] / cl[k] for k in ['Lam=10', 'Lam=20', 'Lam=40']]
gam = {k: v for k, v in n4['gam'].items()}
kq = n7['kap_occ']
fill = {
 'Cs': sci(Cs), 'Cs_frac': '%.2f' % (Cs / P['C']), 'Ls': sci(Ls), 'Ls_frac': '%.1f' % (100 * w1 * Ls / n6['Zwk1']),
 'Zwk0': sci(n6['Zwk0']), 'Zwk1': sci(n6['Zwk1']),
 'Dth1': '%.4f' % n6['Dth1'], 'Dth_orders': '%.0f' % n6['Dth_orders'], 'Dv0': f(n6['Dv0'], 2), 'Dv1': f(n6['Dv1'], 2),
 'dQmean': f(n6['dQmean']), 'dQpp': f(n6['dQpp']), 'dQ1': f(n6['dQ1']), 'dpp07': f(n6['dpp07']),
 'tf_pred': '%.2f' % n6['tf_pred'], 'tf_model': '%.2f' % n6['tf_model'],
 'occ_time': f(n6['occ_time']), 'occ_resid': f(n6['occ_resid']),
 'P0max': f(n3['P0max']), 'Qmean': sci(n3['Qmean']), 'Qpeak': sci(n3['Qpeak']), 'pin_min': f(n3['pin_min']), 'pin_max': f(n3['pin_max']),
 'gam0': '%.0f' % n3['gam0'], 'core_orders': '%.0f' % np.log10(n3['core_ratio']),
 'RT_base': '%.2f' % n4['RT_base'], 'lag_base': '%.0f' % lag_sim, 'ign_acc': '%.0f' % n4['ign_acc'], 'lag_err': '%.0f' % n4['lag_err'],
 'pulse_drop': '%.0f–%.0f' % (min(n4['pulse_drop']), max(n4['pulse_drop'])),
 'gam_lo': '%.0f' % gam['(4.0, 0.0)'], 'gam_mid': '%.0f' % gam['(1.0, 0.0)'], 'gam_hi': '%.0f' % gam['(0.25, 0.0)'],
 'V30': sci(b['V'][-1]), 'phimax30': '%.2f' % b['phimax'][-1], 'ext0': '%.0f' % ext[-1, 0], 'ext1': '%.0f' % ext[-1, 1],
 'front_speed': '%.1f' % speed, 'stage1': '%.1f' % (b['tau'][i1] / 60), 'nucl_min': '%.0f' % np.ceil(b['tau'][i1] / 60),
 'plateau': '%.2f' % b['phimax'][-1], 'tau_plateau': '%.0f' % tau_pl,
 'amin': '%.3f' % amin, 'amax': '%.3f' % amax, 'phimin': '%.3f' % phmin, 'phimax': '%.3f' % phmax,
 'c_num': '%.3f' % n2['c_num'], 'c_th': '%.3f' % n2['c_th'], 'c_err': '%.2f' % n2['c_err'], 'amp_fl': '%.1f' % n2['amp_fl'],
 'amp_fr': '%.4f' % n2['amp_fr'], 'amp_th': '%.4f' % n2['amp_th'],
 'st_errQ': sci(n2['st_errQ']), 'st_errp': sci(n2['st_errp']), 'st_ratio': '%.1f' % 2**n2['st_order'],
 'g_phi': f(n2['g_phi']), 'g_Q': '%.2f' % n2['g_Q'], 'g_p': '%.2f' % n2['g_p'], 'g_V': f(n2['g_V']),
 'g_order': ', '.join('%.1f' % v for v in n2['g_order']),
 'en_200': sci(n2['en']['200']), 'lam10': '%.2f' % lam[0], 'lam20': '%.2f' % lam[1], 'lam40': '%.2f' % lam[2],
 'sp10': '%.1f' % sp[0], 'sp20': '%.1f' % sp[1], 'sp40': '%.1f' % sp[2], 'dtw': '%.2f' % (100 * abs(np.interp(1200, LL['Lam=20 dtw=0.005']['tau'], LL['Lam=20 dtw=0.005']['V']) / np.interp(1200, LL['Lam=20']['tau'], LL['Lam=20']['V']) - 1)),
 'cpu': '%.0f' % b['cpu'], 'dt': sci(b['dt']).strip('$'), 'fast_time': '%.0f' % fast,
 'kap_base8': '%.2f' % n7['kap_base'][-1], 'kap_occ': ', '.join('%.3g' % v for v in kq),
 'ks_V0': sci(n7['ks_V0']), 'ks_V20': sci(n7['ks_V20']), 'ks_Q0': '%.2f' % n7['ks_Q0'], 'ks_Q20': '%.2f' % n7['ks_Q20'],
 'dp_V0': sci(n7['dp_V0']), 'dp_V8': sci(n7['dp_V8']), 'dp_Q0': f(n7['dp_Q0']), 'dp_Q8': f(n7['dp_Q8']),
 'dp_Rs': '%.0f' % (100 * (1 - (SD['dp=8']['Rs'][-1] - SD['dp=8']['Rs'][0]) / (SD['dp=0']['Rs'][-1] - SD['dp=0']['Rs'][0]))),
 'tf_lag01': '%.0f' % n7['tf_lag'][0], 'tf_lag10': '%.0f' % n7['tf_lag'][-1], 'tf_V01': sci(n7['tf_V'][0]), 'tf_V10': sci(n7['tf_V'][-1]),
 'rm_phimin': '%.3f' % n8['rm_phimin'], 'rm_phimax': '%.2f' % n8['rm_phimax'], 'rm_Qmin': '%.0f' % n8['rm_Qmin'], 'rm_Qmax': '%.0f' % n8['rm_Qmax'],
 'transit': '%.2f' % (2 * P['wx'] / (n3['Qmean'] / P['A0'])), 'wE_inv': '%.2f' % (1 / th['wE']), 'lev_t': '%.1f' % lev_t,
 'TABLE2': tables.table2(), 'TABLE3': tables.table3(np.mean(np.abs(g)), th['wE'], th['RT'], Bbase),
 'plat_err': '%.2f' % n8['plat_err'], 'plat_err_med': '%.3f' % n8['plat_err_med'], 'coll_err': '%.1f' % n8['coll_err'],
 'coll_err_med': '%.1f' % n8['coll_err_med'], 'n_coll': '%d' % n8['n_coll'], 'n_reg': '%d' % n8['n_reg'], 'S0': '%.3f' % n8['S0'],
 'erb0': sci(n8['erb_sa0'], 2), 'phimin_th': '%.3f' % (1 - n8['S0']**(2/3)), 'erb40': sci(n8['erb_sa40'], 2), 'phistar_base': '%.2f' % phistar, 'en_800': sci(n2['en']['800']),
}
for k, v in fill.items():
    md = md.replace('{{%s}}' % k, v)
left = re.findall(r'\{\{\w+\}\}', md); assert not left, left
caps = json.load(open(__import__('os').environ.get('PAPER1_ROOT', '..') + '/build/captions.json'))
for k, cap in caps.items():
    md = md.replace('FIG{%s}' % k, '![%s](%s%s.png){width=%s}' % (cap, FIG, k, '5.6in' if k == 'fig7' else '6.5in'))
assert 'FIG{' not in md
# equations
labels = re.findall(r'EQN\{(eq:\w+)\}', md)
eqn = {l: i + 1 for i, l in enumerate(labels)}
for l, n in eqn.items():
    md = md.replace('EQN{%s}' % l, 'EQNUM%d' % n)
md = re.sub(r'\(\[@(eq:\w+)\]\)', lambda mm: '(%d)' % eqn[mm.group(1)], md)
assert '@eq:' not in md, re.findall(r'.{30}@eq:\w+', md)
# citations in order of first appearance
order = []
for mm in re.finditer(r'\[(@[^\]]+)\]', md):
    for k in re.findall(r'@(\w+)', mm.group(1)):
        if k not in order: order.append(k)
num = {k: i + 1 for i, k in enumerate(order)}
missing = [k for k in order if k not in REFS]; assert not missing, missing
def rng(ns):
    ns = sorted(set(ns)); out = []; i = 0
    while i < len(ns):
        j = i
        while j + 1 < len(ns) and ns[j + 1] == ns[j] + 1: j += 1
        out.append(str(ns[i]) if j == i else ('%d,%d' % (ns[i], ns[j]) if j == i + 1 else '%d–%d' % (ns[i], ns[j])))
        i = j + 1
    return ','.join(out)
md = re.sub(r'\[(@[^\]]+)\]', lambda mm: '[%s]' % rng([num[k] for k in re.findall(r'@(\w+)', mm.group(1))]), md)
# references go before the appendices
refs = '# References\n\n' + '\n\n'.join('%d. %s' % (num[k], REFS[k]) for k in order) + '\n\n'
i = md.index('# Appendix A.'); md = md[:i] + refs + md[i:]
head = '''::: {custom-style="Paper Title"}
A Reduced-Order Coupled Haemodynamic–Coagulation Model of Pulsatile Thrombus Growth
:::

::: {custom-style="Author Line"}
Arindam Phani^1^, Subhayan Guha Thakurta^2^, and Arkaprovo Ghosal[^corr]^2^
:::

::: {custom-style="Affiliation"}
^1^Department of Mechanical Engineering, University of Calgary, Calgary, Alberta, Canada
:::

::: {custom-style="Affiliation"}
^2^Data-Driven Innovation (DDI), Applied Research Division, Red Deer Polytechnic, Red Deer, Alberta, Canada
:::

[^corr]: Corresponding author. Email: Arka.Ghosal@rdpolytech.ca

'''
open(__import__('os').environ.get('PAPER1_ROOT', '..') + '/build/paper1_final.md', 'w').write(head + md)
json.dump(dict(order=order, eqn=eqn, fill={k: v for k, v in fill.items() if not k.startswith('TABLE')}), open(__import__('os').environ.get('PAPER1_ROOT', '..') + '/build/numbering.json', 'w'), indent=0)
print(len(order), 'refs;', len(eqn), 'equations; unused refs:', len([k for k in REFS if k not in num]))
