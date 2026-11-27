"""Figure 7: which parameters control thrombus burden and its hydraulic effect."""
import pickle, json, numpy as np, matplotlib.pyplot as plt
import style3 as S
S.setup()
D = __import__('os').environ.get('PAPER1_ROOT', '..') + '/data/'
ld = lambda n: pickle.load(open(D + n + '.pkl', 'rb'))
fig, axs = plt.subplots(2, 3, figsize=(S.TW, 5.0))
plt.subplots_adjust(left=0.085, right=0.985, top=0.95, bottom=0.10, wspace=0.46, hspace=0.50)
num = {}
sty = [(S.K, '-'), (S.B, '--'), (S.R, '-.'), (S.G, ':'), (S.M, (0, (5, 1.5, 1, 1.5, 1, 1.5)))]

# shear-induced activation
R = ld('sens_ks')
pick = [0, 2, 20]
for (c, ls), v in zip(sty, pick):
    r = R['ks=%g' % v]; t = r['tau'] / 60
    axs[0, 0].plot(t, r['V'] * 1e6, color=c, ls=ls, label=r'$k_s=%g$ s$^{-1}$' % v)
    axs[0, 1].plot(t, r['Qmean'] / r['Qmean'][0], color=c, ls=ls, label=r'$k_s=%g$ s$^{-1}$' % v)
keys = sorted(R, key=lambda k: R[k]['P']['ks'])
num['ks_V0'] = R[keys[0]]['V'][-1]; num['ks_V20'] = R[keys[-1]]['V'][-1]
num['ks_Q0'] = R[keys[0]]['Qmean'][-1] / R[keys[0]]['Qmean'][0]; num['ks_Q20'] = R[keys[-1]]['Qmean'][-1] / R[keys[-1]]['Qmean'][0]
ax = axs[0, 0]; ax.set_xlim(0, 30); ax.set_ylim(0, 0.9); ax.set_xlabel(r'time after injury $\tau$ (min)'); ax.set_ylabel(r'thrombus volume $V$ (mL)')
S.frame_legend(ax.legend(loc='lower right', fontsize=7.6)); S.label(ax, 'a', x=-0.25)
ax = axs[0, 1]; ax.set_xlim(0, 30); ax.set_ylim(0.8, 1.01); ax.set_xlabel(r'time after injury $\tau$ (min)'); ax.set_ylabel(r'$\bar Q/\bar Q_0$')
S.frame_legend(ax.legend(loc='lower left', fontsize=7.6)); S.label(ax, 'b', x=-0.25)

# clot permeability
R = ld('sens_kappa'); kap = sorted({R[k]['P']['kappa'] for k in R})
qb = [R['base k=%g' % k]['Qmean'][-1] / R['base k=%g' % k]['Qmean'][0] for k in kap]
qo = [R['occl k=%g' % k]['Qmean'][-1] / R['occl k=%g' % k]['Qmean'][0] for k in kap]
ax = axs[0, 2]
ax.loglog(kap, qb, color=S.B, marker='s', ls='--', label='mural (baseline)')
ax.loglog(kap, qo, color=S.R, marker='o', label=r'occluding ($k_e=0$)')
kk = np.array(kap[:3]); ax.loglog(kk, qo[0] * kk / kk[0] * 0.55, color=S.K, lw=1.0, label=r'slope 1 ($\propto\kappa_\parallel$)')
ax.set_xlim(5e-13, 2e-8); ax.set_ylim(5e-4, 80)
ax.set_xlabel(r'clot permeability $\kappa_\parallel$ (m$^2$)'); ax.set_ylabel(r'$\bar Q/\bar Q_0$ at 30 min')
S.frame_legend(ax.legend(loc='upper center', fontsize=7.0)); S.label(ax, 'c', x=-0.27)
num['kap_occ'] = qo; num['kap_base'] = qb

# pulse pressure: thrombus nearly unchanged, its hydraulic effect is not
R = ld('sens_dp'); keys = sorted(R, key=lambda k: R[k]['P']['dp'])
dp = np.array([R[k]['P']['dp'] / 1e3 for k in keys])
V = np.array([R[k]['V'][-1] for k in keys]); ph = np.array([R[k]['phimax'][-1] for k in keys])
dR = np.array([R[k]['Rs'][-1] - R[k]['Rs'][0] for k in keys]); dQ = np.array([1 - R[k]['Qmean'][-1] / R[k]['Qmean'][0] for k in keys])
ax = axs[1, 0]
ax.plot(dp, ph / ph[0], color=S.K, marker='o', label=r'peak occupancy')
ax.plot(dp, V / V[0], color=S.G, marker='^', ls=':', lw=1.6, label='thrombus volume')
ax.plot(dp, dR / dR[0], color=S.R, marker='s', ls='--', label=r'resistance added, $\Delta R_s$')
ax.plot(dp, dQ / dQ[0], color=S.B, marker='D', ls='-.', label='fall in mean flow')
ax.set_xlim(-0.3, 8.3); ax.set_ylim(0.7, 1.12); ax.set_xlabel(r'pulse pressure $\Delta p$ (kPa)'); ax.set_ylabel(r'ratio to value at $\Delta p=0$')
S.frame_legend(ax.legend(loc='lower left', fontsize=7.0)); S.label(ax, 'd', x=-0.25)
num['dp_V0'] = V[0]; num['dp_V8'] = V[-1]; num['dp_Q0'] = 100 * dQ[0]; num['dp_Q8'] = 100 * dQ[-1]; num['dp_Rs'] = 100 * (1 - dR[-1] / dR[0])

# tissue factor
R = ld('sens_tf'); keys = sorted(R, key=lambda k: R[k]['P']['TF'])
for (c, ls), k in zip(sty, keys):
    r = R[k]; t = r['tau'] / 60
    axs[1, 1].plot(t, r['V'] * 1e6, color=c, ls=ls, lw=1.6 if ls == ':' else S.LW, label='%g' % r['P']['TF'])
    axs[1, 2].plot(t, r['Qmean'] / r['Qmean'][0], color=c, ls=ls, lw=1.6 if ls == ':' else S.LW, label='%g' % r['P']['TF'])
ax = axs[1, 1]; ax.set_xlim(0, 30); ax.set_ylim(0, 1.05); ax.set_xlabel(r'time after injury $\tau$ (min)'); ax.set_ylabel(r'thrombus volume $V$ (mL)')
S.label(ax, 'e', x=-0.25)
ax = axs[1, 2]; S.frame_legend(ax.legend(loc='lower left', fontsize=7.0, title=r'TF (fmol cm$^{-2}$)', title_fontsize=7.2, ncol=2, columnspacing=0.6, handlelength=1.8)); ax.set_xlim(0, 30); ax.set_ylim(0.76, 1.01); ax.set_xlabel(r'time after injury $\tau$ (min)'); ax.set_ylabel(r'$\bar Q/\bar Q_0$')
S.label(ax, 'f', x=-0.25)
lags = []
for k in keys:
    r = R[k]; i = np.argmax(r['e2wmax'] > 1.0); lags.append(r['tau'][i] if r['e2wmax'].max() > 1 else np.nan)
num['tf_lag'] = lags; num['tf_V'] = [R[k]['V'][-1] for k in keys]; num['tf_Q'] = [R[k]['Qmean'][-1] / R[k]['Qmean'][0] for k in keys]
fig.savefig(__import__('os').environ.get('PAPER1_ROOT', '..') + '/figs/fig7.png')
json.dump(num, open(D + 'num_fig7.json', 'w'), default=float)
print(json.dumps(num, default=float))
