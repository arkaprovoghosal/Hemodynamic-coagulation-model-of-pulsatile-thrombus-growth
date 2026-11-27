"""Figure 2: verification of the solver."""
import pickle, json, numpy as np, matplotlib.pyplot as plt
import style3 as S
S.setup()
D = __import__('os').environ.get('PAPER1_ROOT', '..') + '/data/'
V = pickle.load(open(D + 'verify_steady_wave_cycle_energy.pkl', 'rb'))
G = pickle.load(open(D + 'grid.pkl', 'rb'))
L = pickle.load(open(D + 'lambda.pkl', 'rb'))
num = {}
fig, axs = plt.subplots(2, 2, figsize=(S.TW, 5.0))
plt.subplots_adjust(left=0.10, right=0.98, top=0.95, bottom=0.10, wspace=0.32, hspace=0.42)

# (a) steady flow against the exact solution
ax = axs[0, 0]; st = V['steady']
ax.plot(st[400]['xe'] * 1e3, st[400]['pe'] / 1e3, color=S.K, label='exact solution')
for N, c, m in [(50, S.R, 'o'), (200, S.B, 's')]:
    sl = slice(None, None, 3 if N == 50 else 25)
    ax.plot(st[N]['x'][sl] * 1e3, st[N]['p'][sl] / 1e3, ls='none', marker=m, ms=5, mfc='none', mew=1.2, color=c, label='numerical, $N=%d$' % N)
ax.set_xlabel(r'axial position $x$ (mm)'); ax.set_ylabel(r'pressure $p$ (kPa)'); ax.set_xlim(-5, 205)
S.frame_legend(ax.legend(loc='upper right'))
ax.text(0.04, 0.06, 'steady flow, no thrombus', transform=ax.transAxes, fontsize=8.6)
num.update(st_errQ=st[200]['errQ'], st_errp=st[200]['errp'], st_order=np.log2(st[100]['errp'] / st[200]['errp']))
S.label(ax, 'a')

# (b) linear waves
ax = axs[0, 1]; wv = V['wave']
for key, c, ls, lab in [('frictionless', S.B, '-', 'without wall friction'), ('friction', S.R, '--', 'with wall friction')]:
    w = wv[key]
    ax.plot(w['T'] * 1e3, w['p1'], color=c, ls=ls, label=lab)
    ax.plot(w['T'] * 1e3, w['p2'], color=c, ls=ls)
ax.set_xlim(0, 60); ax.set_ylim(-4, 64); ax.set_xlabel(r'time $t$ (ms)'); ax.set_ylabel(r'pressure pulse $p-p_0$ (Pa)')
ax.text(20, 54, r'$x=L/4$', ha='center', fontsize=9); ax.text(30.5, 54, r'$x=3L/4$', ha='left', fontsize=9)
S.frame_legend(ax.legend(loc='center right', bbox_to_anchor=(1.0, 0.42)))
f = wv['frictionless']; r = wv['friction']
num.update(c_num=f['c_num'], c_th=f['c_th'], c_err=100 * abs(f['c_num'] / f['c_th'] - 1), amp_fl=100 * f['ratio'], amp_fr=r['ratio'], amp_th=r['ratio_th'])
S.label(ax, 'b')

# (c) grid convergence of the coupled problem
ax = axs[1, 0]
Ns = [50, 100, 200, 400, 800]; ref = G['N=800']; xr = ref['x']
def wave_at(g, k='Q'):
    w = g['waves'][600][k]; return np.linspace(0, 1, len(w), endpoint=False), w
tr, Qr = wave_at(ref); _, pr = wave_at(ref, 'p34')
E = {'phi': [], 'Q': [], 'p': [], 'V': []}
for N in Ns[:-1]:
    g = G['N=%d' % N]
    ph = np.interp(xr, g['x'], g['final']['phi'])
    E['phi'].append(np.sqrt(np.mean((ph - ref['final']['phi'])**2)) / np.sqrt(np.mean(ref['final']['phi']**2)))
    t, Q = wave_at(g); E['Q'].append(np.sqrt(np.mean((np.interp(tr, t, Q, period=1) - Qr)**2)) / np.sqrt(np.mean(Qr**2)))
    t, p = wave_at(g, 'p34'); E['p'].append(np.sqrt(np.mean((np.interp(tr, t, p, period=1) - pr)**2)) / np.sqrt(np.mean(pr**2)))
    E['V'].append(abs(g['V'][-1] / ref['V'][-1] - 1))
for k, c, m, ls, lab in [('phi', S.R, 'o', '-', r'thrombus field $\phi$'), ('V', S.M, 'D', '--', r'thrombus volume $V$'),
                         ('Q', S.B, 's', '-.', 'outlet flow waveform'), ('p', S.G, '^', ':', 'pressure waveform')]:
    ax.loglog(Ns[:-1], E[k], color=c, marker=m, ls=ls, label=lab)
nn = np.array([100, 400]); ax.loglog(nn, 0.5 * E['phi'][1] * (nn / 100.)**-2, color=S.K, lw=1.0, label='slope $-2$')
ax.set_xticks(Ns[:-1]); ax.set_xticklabels([str(n) for n in Ns[:-1]]); ax.minorticks_off(); ax.set_ylim(2e-4, 8); ax.set_yticks([1e-3, 1e-2, 1e-1])
ax.set_xlabel(r'number of grid cells $N$'); ax.set_ylabel('relative error')
S.frame_legend(ax.legend(loc='upper right', ncol=2, fontsize=7.6, columnspacing=0.8, handlelength=1.9))
num['E'] = {k: [float(v) for v in E[k]] for k in E}
num.update(g_phi=100 * E['phi'][2], g_Q=100 * E['Q'][2], g_p=100 * E['p'][2], g_V=100 * E['V'][2],
           g_order=[float(np.log2(E[k][2] / E[k][3])) for k in ['phi', 'V', 'Q', 'p']])
S.label(ax, 'c')

# (d) slow-time acceleration
ax = axs[1, 1]
for key, c, ls, lab in [('Lam=1', S.K, '-', r'no acceleration ($\Lambda=1$)'), ('Lam=10', S.B, '--', r'$\Lambda_{\max}=10$'),
                        ('Lam=20', S.R, '-.', r'$\Lambda_{\max}=20$ (used)'), ('Lam=40', S.G, ':', r'$\Lambda_{\max}=40$')]:
    r = L[key]; ax.plot(r['tau'] / 60, r['V'] * 1e6, color=c, ls=ls, lw=2.4 if key == 'Lam=1' else S.LW, label=lab)
ax.set_xlim(0, 20); ax.set_ylim(0, 0.7); ax.set_xlabel(r'time after injury $\tau$ (min)'); ax.set_ylabel(r'thrombus volume $V$ (mL)')
S.frame_legend(ax.legend(loc='lower right'))
ref = L['Lam=1']; Vr = lambda r, t: np.interp(t, r['tau'], r['V'])
for k in ['Lam=10', 'Lam=20', 'Lam=40', 'Lam=20 dtw=0.005']:
    num['dV_' + k] = 100 * abs(Vr(L[k], 1200) / Vr(ref, 1200) - 1)
num['cpu_lam'] = {k: L[k]['cpu'] for k in L}
num['en'] = {N: float(np.abs(V['energy'][N]['r']).max()) for N in V['energy']}
S.label(ax, 'd')
fig.savefig(__import__('os').environ.get('PAPER1_ROOT', '..') + '/figs/fig2.png')
json.dump(num, open(D + 'num_fig2.json', 'w'), default=float)
