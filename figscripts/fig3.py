"""Figure 3: the healthy pulsatile cycle and the wall-layer chemistry after ignition."""
import pickle, json, numpy as np, matplotlib.pyplot as plt
import style3 as S
S.setup()
D = __import__('os').environ.get('PAPER1_ROOT', '..') + '/data/'
c = pickle.load(open(D + 'verify_steady_wave_cycle_energy.pkl', 'rb'))['cycle']
b = pickle.load(open(D + 'main.pkl', 'rb'))['baseline']
fig, axs = plt.subplots(2, 2, figsize=(S.TW, 5.0))
plt.subplots_adjust(left=0.10, right=0.98, top=0.95, bottom=0.10, wspace=0.30, hspace=0.42)
t = (c['t'] - c['t'][0]) / (c['t'][-1] - c['t'][0])
sel = [(0, S.K, '-', 'inlet, $x=0$'), (2, S.B, '--', 'mid-segment, $x=L/2$'), (4, S.R, '-.', 'outlet, $x=L$')]
ax = axs[0, 0]
for j, col, ls, lab in sel: ax.plot(t, c['p'][:, j] / 1e3, color=col, ls=ls, label=lab)
ax.set_xlabel(r'time in cardiac cycle $t/T_c$'); ax.set_ylabel(r'pressure $p$ (kPa)'); ax.set_xlim(0, 1); ax.set_ylim(11, 18.4)
S.frame_legend(ax.legend(loc='upper right'))
S.label(ax, 'a')
ax = axs[0, 1]
for j, col, ls, lab in sel: ax.plot(t, c['Q'][:, j] * 1e6, color=col, ls=ls, label=lab)
ax.axhline(0, color=S.K, lw=0.7)
ax.set_xlabel(r'time in cardiac cycle $t/T_c$'); ax.set_ylabel(r'flow rate $Q$ (mL s$^{-1}$)'); ax.set_xlim(0, 1); ax.set_ylim(-3, 16)
ax.text(0.40, -1.8, 'brief backflow', fontsize=8.6, ha='left', va='center')
S.label(ax, 'b')
ax = axs[1, 0]
ax.plot(t, c['P0'] * 1e3, color=S.B, label=r'power entering at inlet, $\mathcal{P}(0,t)$')
ax.plot(t, c['PL'] * 1e3, color=S.R, ls='--', label=r'power leaving at outlet, $\mathcal{P}(L,t)$')
ax.plot(t, c['dEdt'] * 1e3, color=S.K, ls='-.', label=r'rate of change of stored energy, $\mathrm{d}\mathcal{E}/\mathrm{d}t$')
ax.axhline(0, color=S.K, lw=0.7)
ax.set_xlabel(r'time in cardiac cycle $t/T_c$'); ax.set_ylabel('mechanical power (mW)'); ax.set_xlim(0, 1); ax.set_ylim(-35, 175)
S.frame_legend(ax.legend(loc='upper right', fontsize=7.4))
S.label(ax, 'c')
keys = np.array(sorted(b['snaps'])); k5 = keys[np.argmin(abs(keys - 300))]; s = b['snaps'][k5]
x = b['x'] * 1e3
ax = axs[1, 1]
ax.axvspan(45, 55, color='#F0D8B0', lw=0)
ax.semilogy(x, np.maximum(s['e5w'], 1e-6), color=S.M, ls='--', label='factor Va, wall layer')
ax.semilogy(x, np.maximum(s['e2w'], 1e-6), color=S.R, label='thrombin, wall layer')
ax.semilogy(x, np.maximum(s['e10w'], 1e-6), color=S.B, ls='-.', label='factor Xa, wall layer')
ax.semilogy(x, np.maximum(s['e2'], 1e-6), color=S.R, ls=':', lw=1.8, label='thrombin, lumen core')
ax.text(50, 2.5e3, 'injury', ha='center', fontsize=8.6)
ax.set_xlim(30, 90); ax.set_ylim(1e-5, 1e7); ax.set_yticks([1e-4, 1e-2, 1, 1e2])
ax.set_xlabel(r'axial position $x$ (mm)'); ax.set_ylabel('concentration (nM)')
S.frame_legend(ax.legend(loc='upper center', ncol=2, fontsize=7.4, columnspacing=0.8, handlelength=1.9))
S.label(ax, 'd')
fig.savefig(__import__('os').environ.get('PAPER1_ROOT', '..') + '/figs/fig3.png')
inj = (x >= 45) & (x <= 55)
num = dict(pin_min=c['pin'].min() / 1e3, pin_max=c['pin'].max() / 1e3, Qmean=c['Q'][:, 0].mean(), Qpeak=c['Q'][:, 0].max(),
           P0max=c['P0'].max() * 1e3, P0min=c['P0'].min() * 1e3, gam0=c['gam_mean'][inj.nonzero()[0]].mean(),
           snap_tau=k5, core_ratio=float(s['e2w'][inj].max() / max(s['e2'][inj].max(), 1e-12)))
json.dump(num, open(D + 'num_fig3.json', 'w'), default=float)
