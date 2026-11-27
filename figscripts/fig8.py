"""Figure 8: dimensionless regime map, plateau theory and the collapse of flow loss onto the blockage number."""
import sys, glob, pickle, json, numpy as np, matplotlib.pyplot as plt
from matplotlib.colors import Normalize
sys.path.insert(0, __import__('os').environ.get('PAPER1_ROOT', '..') + '/analysis'); sys.path.insert(0, __import__('os').environ.get('PAPER1_ROOT', '..') + '/solver')
import plateau as PL, model
import style3 as S
S.setup()
D = __import__('os').environ.get('PAPER1_ROOT', '..') + '/data/'
runs = [pickle.load(open(f, 'rb')) for f in sorted(glob.glob(D + 'regime/*.pkl'))]
cyc = pickle.load(open(D + 'verify_steady_wave_cycle_energy.pkl', 'rb'))['cycle']
P0 = model.baseline(); gam0 = cyc['gam_mean'][100]; tau0 = P0['mu'] * gam0
Er = lambda P: P['ke'] / P['kg']; Sa = lambda P: P['ks'] / P['kpla']
rows = []
for r in runs:
    P = r['P']; B, B1, Rs0 = PL.blockage(P, r['x'], r['final']['phi'])
    rows.append(dict(Er=Er(P), Sa=Sa(P), phi=r['phimax'][-1], q=r['Qmean'][-1] / r['Qmean'][0], q1=r['Q1'][-1] / r['Q1'][0],
                     B=B, B1=B1, occ=(r['Qmean'][-1] / r['Qmean'][0] < 0.1)))
# additional mural runs from the sensitivity groups, for the collapse
extra = []
for name in ['sens_ks', 'sens_tf', 'sens_dp', 'sens_kappa', 'main']:
    for k, r in pickle.load(open(D + name + '.pkl', 'rb')).items():
        if r['Qmean'][-1] / r['Qmean'][0] < 0.1 or 'snaps' not in r: pass
        if 'final' not in r: continue
        P = r['P']; B, B1, _ = PL.blockage(P, r['x'], r['final']['phi'])
        extra.append(dict(q=r['Qmean'][-1] / r['Qmean'][0], q1=r['Q1'][-1] / r['Q1'][0], B=B, B1=B1, occ=r['Qmean'][-1] / r['Qmean'][0] < 0.1, dp=P['dp']))

fig, axs = plt.subplots(1, 3, figsize=(S.TW, 3.0))
plt.subplots_adjust(left=0.085, right=0.985, top=0.76, bottom=0.17, wspace=0.50)
# (a) regime diagram in (Sa, Er)
ax = axs[0]
y0 = 6e-5   # where Er = 0 is drawn
norm = Normalize(0, 100)
for w in rows:
    y = w['Er'] if w['Er'] > 0 else y0
    x = w['Sa'] if w['Sa'] > 0 else 0.4
    if w['occ']:
        ax.plot(x, y, marker='s', ms=6.5, color=S.K, ls='none')
    else:
        ax.scatter(x, y, s=42, c=[100 * (1 - w['q'])], cmap=S.COOL, norm=norm, edgecolors=S.K, linewidths=0.7, zorder=3)
er_occ = max([w['Er'] for w in rows if w['occ']]); er_mur = min([w['Er'] for w in rows if not w['occ']])
from scipy.optimize import brentq
PHIC = 0.97
sab = np.logspace(np.log10(0.25), np.log10(100), 40); erb = []
for sa in sab:
    P = model.baseline(); P['ks'] = sa * P['kpla']
    def fz(le):
        P['ke'] = np.exp(le) * P['kg']; return PL.plateau(P, gam0, tau0) - PHIC
    erb.append(np.exp(brentq(fz, np.log(1e-7), np.log(1.0))))
erb = np.array(erb)
ax.fill_between(sab, 3e-5, erb, color='#FFE0E0', lw=0, zorder=0)
ax.plot(sab, erb, color=S.R, lw=1.3, zorder=1)
ax.text(0.33, 1.6e-4, r'$\phi^{*}=0.97$', color=S.K, fontsize=8.0, zorder=4)
ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xlim(0.25, 100); ax.set_ylim(3e-5, 8.0)
ax.set_xticks([0.4, 1, 10]); ax.set_xticklabels(['0', '1', '10'])
yt = [y0, 1e-3, 1e-2, 1e-1, 1]; ax.set_yticks(yt); ax.set_yticklabels(['0', r'$10^{-3}$', r'$10^{-2}$', r'$10^{-1}$', '1']); ax.minorticks_off()
ax.plot([], [], 's', color=S.K, ms=6, label='occluding (lumen closed)'); ax.scatter([], [], s=36, c='white', edgecolors=S.K, linewidths=0.7, label='mural (colour: flow loss)')
S.frame_legend(ax.legend(loc='upper right', fontsize=6.8, handletextpad=0.3, borderpad=0.3))
ax.set_xlabel(r'shear-activation number $\mathrm{Sa}=k_s/k_{\mathrm{pla}}$'); ax.set_ylabel(r'erosion number $\mathrm{Er}=k_e/k_g$')
sm = plt.cm.ScalarMappable(norm=norm, cmap=S.COOL)
cax = fig.add_axes([0.085, 0.865, 0.255, 0.03]); cb = fig.colorbar(sm, cax=cax, orientation='horizontal')
cb.set_ticks([0, 25, 50, 75, 100]); cax.xaxis.set_ticks_position('top'); cax.tick_params(labelsize=8, direction='out')
for t_ in cax.get_xticklabels(): t_.set_fontweight('bold')
cax.xaxis.set_label_position('top'); cax.set_xlabel('fall in mean flow (%)', fontsize=8.4, labelpad=3); cb.outline.set_linewidth(0.8)
S.label(ax, 'a', x=-0.27, y=1.02)
# (b) plateau occupancy against the erosion number
ax = axs[1]
eg = np.logspace(np.log10(1.5e-3), np.log10(0.6), 80)
for sa, c, m, ls in [(0, S.K, 'o', '-'), (4, S.B, 's', '--'), (40, S.R, '^', '-.')]:
    P = model.baseline(); P['ks'] = sa * P['kpla']
    pred = []
    for e in eg:
        P['ke'] = e * P['kg']; pred.append(PL.plateau(P, gam0, tau0))
    ax.semilogx(eg, pred, color=c, ls=ls, lw=1.2)
    pts = [w for w in rows if abs(w['Sa'] - sa) < 1e-9 and w['Er'] > 0]
    ax.semilogx([w['Er'] for w in pts], [w['phi'] for w in pts], marker=m, color=c, ms=5, ls='none', mfc='white', mew=1.2)
    ax.plot([], [], color=c, ls=ls, lw=1.2, marker=m, mfc='white', mew=1.2, label=r'$\mathrm{Sa}=%g$' % sa)
ax.set_xlim(1.5e-3, 0.6); ax.set_ylim(0.78, 1.0)
ax.set_xlabel(r'erosion number $\mathrm{Er}$'); ax.set_ylabel(r'plateau occupancy $\phi_{\max}$')
S.frame_legend(ax.legend(loc='lower left', fontsize=7.6))
S.label(ax, 'b', x=-0.27, y=1.02)
# (c) flow loss against the blockage number
ax = axs[2]
allw = [w for w in rows + extra if not w['occ']]
bb = np.logspace(-3, 0.5, 100)
ax.semilogx(bb, 1 / (1 + bb), color=S.K, label=r'$1/(1+\mathcal{B})$')
w1 = 2 * np.pi / P0['Tc']; Z1 = P0['R1'] + P0['R2'] / (1 + 1j * w1 * P0['R2'] * P0['C'])
Rs0 = PL.blockage(P0, runs[0]['x'], np.zeros_like(runs[0]['x']))[2]; th = np.angle(Rs0 + Z1)
ax.semilogx(bb, 1 / np.abs(1 + bb * np.exp(-1j * th)), color=S.B, ls='--', label=r'$|1+\mathcal{B}_1e^{-i\vartheta}|^{-1}$')
ax.semilogx([w['B'] for w in allw], [w['q'] for w in allw], 'o', color=S.K, ms=3.6, mfc='white', mew=1.0, label=r'mean flow vs $\mathcal{B}$')
hw = [w for w in allw if abs(w.get('dp', 5330.0) - 5330.0) < 1]
ax.semilogx([w['B1'] for w in hw], [w['q1'] for w in hw], 's', color=S.B, ms=3.6, mfc='white', mew=1.0, label=r'1st harmonic vs $\mathcal{B}_1$')
ax.set_xlim(1e-3, 3); ax.set_ylim(0.3, 1.05)
ax.set_xlabel(r'blockage number $\mathcal{B}$ or $\mathcal{B}_1$'); ax.set_ylabel('fraction of healthy flow')
S.frame_legend(ax.legend(loc='lower left', fontsize=7.0))
S.label(ax, 'c', x=-0.27, y=1.02)
fig.savefig(__import__('os').environ.get('PAPER1_ROOT', '..') + '/figs/fig8.png')
mur = [w for w in rows if not w['occ']]
errq = [abs(w['q'] * (1 + w['B']) - 1) for w in allw]
errp = []
for w in mur:
    P = model.baseline(); P['ks'] = w['Sa'] * P['kpla']; P['ke'] = w['Er'] * P['kg']
    errp.append(abs(PL.plateau(P, gam0, tau0) - w['phi']))
num = dict(erb_sa0=float(erb[0]), erb_sa40=float(np.interp(40, sab, erb)), rm_phimin=min(w['phi'] for w in mur), rm_phimax=max(w['phi'] for w in mur),
           rm_Qmin=100 * (1 - max(w['q'] for w in mur)), rm_Qmax=100 * (1 - min(w['q'] for w in mur)),
           er_occ=er_occ, er_mur=er_mur, n_reg=len(rows), n_coll=len(allw), coll_err=100 * max(errq), coll_err_med=100 * np.median(errq),
           plat_err=max(errp), plat_err_med=float(np.median(errp)), S0=tau0 / P0['taue'], gam0=gam0, theta=np.degrees(th),
           occ_q=[100 * w['q'] for w in rows if w['occ']])
json.dump(num, open(D + 'num_fig8.json', 'w'), default=float)
print(json.dumps(num, default=float))
