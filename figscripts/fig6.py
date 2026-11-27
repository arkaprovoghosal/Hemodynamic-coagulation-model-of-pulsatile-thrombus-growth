"""Figure 6: what the thrombus does to the flow."""
import pickle, json, numpy as np, matplotlib.pyplot as plt
import style3 as S
S.setup()
R = pickle.load(open(__import__('os').environ.get('PAPER1_ROOT', '..') + '/data/main.pkl', 'rb'))
b, o = R['baseline'], R['occlusive']
P = b['P']; w1 = 2 * np.pi / P['Tc']
Zwk = lambda w: P['R1'] + P['R2'] / (1 + 1j * w * P['R2'] * P['C'])
tau = b['tau'] / 60
Rs0 = b['Rs'][0]
lm_mean = (Rs0 + P['R1'] + P['R2']) / (b['Rs'] + P['R1'] + P['R2'])
lm_Q1 = np.abs(Rs0 + Zwk(w1)) / np.abs(b['Rs'] + Zwk(w1))
fig, axs = plt.subplots(2, 3, figsize=(S.TW, 5.0))
plt.subplots_adjust(left=0.085, right=0.985, top=0.885, bottom=0.10, wspace=0.46, hspace=0.50)
sty = [(S.K, '-'), (S.B, '--'), (S.R, '-.'), (S.G, ':')]
ax = axs[0, 0]
for (k, wv), (c, ls) in zip(sorted(b['waves'].items()), sty):
    t = np.linspace(0, 1, len(wv['Q']), endpoint=False)
    ax.plot(t, wv['Q'] * 1e6, color=c, ls=ls, lw=1.6 if ls == ':' else S.LW, label=r'$\tau=%d$ min' % round(k / 60))
ax.axhline(0, color=S.K, lw=0.7)
ax.set_xlabel(r'time in cycle $t/T_c$'); ax.set_ylabel(r'outlet flow (mL s$^{-1}$)'); ax.set_xlim(0, 1)
S.label(ax, 'a', x=-0.25)
h, l = ax.get_legend_handles_labels()
S.frame_legend(fig.legend(h, l, loc='upper center', ncol=4, bbox_to_anchor=(0.55, 1.0), fontsize=8.4, columnspacing=1.6))
ax = axs[0, 1]
for (k, wv), (c, ls) in zip(sorted(b['waves'].items()), sty):
    t = np.linspace(0, 1, len(wv['p34']), endpoint=False)
    ax.plot(t, wv['p34'] / 1e3, color=c, ls=ls, lw=1.6 if ls == ':' else S.LW)
ax.set_xlabel(r'time in cycle $t/T_c$'); ax.set_ylabel(r'pressure at $x=3L/4$ (kPa)'); ax.set_xlim(0, 1)
S.label(ax, 'b', x=-0.25)
ax = axs[0, 2]
ax.plot(tau, b['Qmean'] / b['Qmean'][0], color=S.K, label='mean flow')
ax.plot(tau, b['Q1'] / b['Q1'][0], color=S.B, ls='--', label='first harmonic')
ax.plot(tau, b['Qpp'] / b['Qpp'][0], color=S.R, ls='-.', label='peak-to-trough')
ax.plot(tau, b['pp07'] / b['pp07'][0], color=S.G, ls=':', lw=1.7, label='pulse pressure')
ax.set_xlim(0, 30); ax.set_ylim(0.0, 1.05); ax.set_xlabel(r'time after injury $\tau$ (min)'); ax.set_ylabel('fraction of healthy value')
S.frame_legend(ax.legend(loc='lower left', fontsize=7.4))
S.label(ax, 'c', x=-0.25)
ax = axs[1, 0]
ax.plot(tau, b['Qmean'] / b['Qmean'][0], color=S.K, label='mean flow, full model')
ax.plot(tau, b['Q1'] / b['Q1'][0], color=S.B, label='1st harmonic, full model')
ax.plot(tau, lm_mean, color=S.K, ls='--', lw=1.1, label='mean flow, lumped (E1)')
ax.plot(tau, lm_Q1, color=S.B, ls='--', lw=1.1, label='1st harmonic, lumped (E1)')
ax.set_xlim(0, 30); ax.set_ylim(0.5, 1.03); ax.set_xlabel(r'time after injury $\tau$ (min)'); ax.set_ylabel('fraction of healthy value')
S.frame_legend(ax.legend(loc='lower left', fontsize=7.0))
S.label(ax, 'd', x=-0.25)
ax = axs[1, 1]
m = b['Dth'] > 1e-12
ax.semilogy(tau, b['Dv'] * 1e3, color=S.B, label='in the open lumen')
ax.semilogy(tau[m], b['Dth'][m] * 1e3, color=S.R, ls='--', label='inside the clot')
ax.set_xlim(0, 30); ax.set_ylim(1e-6, 100); ax.set_xlabel(r'time after injury $\tau$ (min)'); ax.set_ylabel('viscous dissipation (mW)')
S.frame_legend(ax.legend(loc='lower right', fontsize=7.6))
S.label(ax, 'e', x=-0.25)
ax = axs[1, 2]
to = o['tau'] / 60
ax.plot(to, o['phimax'], color=S.R, label=r'peak $\phi$, $k_e=0$')
ax.plot(to, o['Qmean'] / o['Qmean'][0], color=S.B, ls='--', label=r'mean flow, $k_e=0$')
ax.plot(tau, b['Qmean'] / b['Qmean'][0], color=S.K, ls=':', lw=1.7, label='mean flow, baseline')
ax.set_xlim(0, 30); ax.set_ylim(0, 1.15); ax.set_xlabel(r'time after injury $\tau$ (min)'); ax.set_ylabel('occupancy or flow fraction')
S.frame_legend(ax.legend(loc='lower right', bbox_to_anchor=(1.0, 0.2), fontsize=7.2))
S.label(ax, 'f', x=-0.25)
fig.savefig(__import__('os').environ.get('PAPER1_ROOT', '..') + '/figs/fig6.png')
io = np.argmax(o['phimax'] > 0.95)
num = dict(dQmean=100 * (1 - b['Qmean'][-1] / b['Qmean'][0]), dQpp=100 * (1 - b['Qpp'][-1] / b['Qpp'][0]),
           dQ1=100 * (1 - b['Q1'][-1] / b['Q1'][0]), dpp07=100 * (1 - b['pp07'][-1] / b['pp07'][0]),
           tf_pred=lm_Q1[-1], tf_model=b['Q1'][-1] / b['Q1'][0], mean_pred=lm_mean[-1],
           Dv0=b['Dv'][0] * 1e3, Dv1=b['Dv'][-1] * 1e3, Dth1=b['Dth'][-1] * 1e3,
           Dth_orders=np.log10(b['Dv'][-1] / b['Dth'][-1]), occ_time=to[io], occ_resid=100 * o['Qmean'][-1] / o['Qmean'][0],
           Zwk0=P['R1'] + P['R2'], Zwk1=abs(Zwk(w1)))
json.dump(num, open(__import__('os').environ.get('PAPER1_ROOT', '..') + '/data/num_fig6.json', 'w'))
