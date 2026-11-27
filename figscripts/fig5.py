"""Figure 5: how the baseline thrombus nucleates, saturates and spreads."""
import pickle, numpy as np, matplotlib.pyplot as plt
import style3 as S
S.setup()
b = pickle.load(open(__import__('os').environ.get('PAPER1_ROOT', '..') + '/data/main.pkl', 'rb'))['baseline']
x = b['x'] * 1e3
keys = np.array(sorted(b['snaps'])); tmin = keys / 60.0
PHI = np.array([b['snaps'][k]['phi'] for k in keys])
fig, axs = plt.subplots(2, 3, figsize=(S.TW, 5.0))
plt.subplots_adjust(left=0.085, right=0.985, top=0.885, bottom=0.10, wspace=0.48, hspace=0.50)
INJ = '#F0D8B0'

# (a) kymograph
ax = axs[0, 0]
im = ax.pcolormesh(x, tmin, np.clip(PHI, 0, 1), cmap=S.HEAT, vmin=0, vmax=1, shading='nearest', rasterized=True)
ax.contour(x, tmin, PHI, levels=[0.1, 0.5], colors=S.K, linewidths=[0.8, 1.2])
ax.set_xlim(30, 100); ax.set_xticks([40, 60, 80]); ax.set_xlabel(r'axial position $x$ (mm)'); ax.set_ylabel(r'time after injury $\tau$ (min)')
cax = ax.inset_axes([0.86, 0.20, 0.06, 0.60]); cb = fig.colorbar(im, cax=cax); cb.set_ticks([0, 0.5, 1])
cax.yaxis.set_ticks_position('left'); cax.tick_params(labelsize=8, direction='out'); cb.outline.set_linewidth(0.8)
for t_ in cax.get_yticklabels(): t_.set_fontweight('bold')
cax.set_title(r'$\phi$', fontsize=10)
ax.plot([45, 55], [0.4, 0.4], color=S.BR, lw=4, solid_capstyle='butt')
S.label(ax, 'a', x=-0.25)

times = [(1, S.K, '-'), (5, S.B, '--'), (15, S.R, '-.'), (30, S.G, ':')]
snap = lambda tm: b['snaps'][keys[np.argmin(abs(keys - 60 * tm))]]
# (b) occupancy profiles
ax = axs[0, 1]
ax.axvspan(45, 55, color=INJ, lw=0)
for tm, c, ls in times:
    ax.plot(x, snap(tm)['phi'], color=c, ls=ls, lw=1.6 if ls == ':' else S.LW, label=r'$\tau=%d$ min' % tm)
ax.set_xlim(30, 90); ax.set_ylim(-0.06, 1.0); ax.set_xlabel(r'axial position $x$ (mm)'); ax.set_ylabel(r'thrombus occupancy $\phi$')
S.label(ax, 'b', x=-0.25)
# (c) wall thrombin profiles
ax = axs[0, 2]
ax.axvspan(45, 55, color=INJ, lw=0)
for tm, c, ls in times:
    ax.semilogy(x, np.maximum(snap(tm)['e2w'], 1e-4), color=c, ls=ls, lw=1.6 if ls == ':' else S.LW, label=r'$\tau=%d$ min' % tm)
ax.axhline(1.0, color=S.K, lw=0.7)
ax.text(88, 1.3, '1 nM', ha='right', va='bottom', fontsize=8.2)
ax.set_xlim(30, 90); ax.set_ylim(1e-3, 3e2); ax.set_xlabel(r'axial position $x$ (mm)'); ax.set_ylabel(r'wall thrombin $e_2^{w}$ (nM)')
S.label(ax, 'c', x=-0.27)
h, l = ax.get_legend_handles_labels()
S.frame_legend(fig.legend(h, l, loc='upper center', ncol=4, bbox_to_anchor=(0.55, 1.0), fontsize=8.4, columnspacing=1.6))

# (d) peak occupancy and volume
tau = b['tau'] / 60.0
ax = axs[1, 0]
i1 = np.argmax(b['phimax'] > 0.95 * b['phimax'][-1])
ax.axvspan(0, tau[i1], color='#E8F0FF', lw=0)
ax.plot(tau, b['phimax'], color=S.R, label=r'peak $\phi$')
ax.plot(tau, b['V'] / b['V'][-1], color=S.B, ls='--', label=r'volume $V/V_{30}$')
ax.text(tau[i1] / 2, 1.06, 'I', ha='center', fontsize=9.5); ax.text(tau[i1] + 3.2, 1.06, 'II', ha='center', fontsize=9.5)
ax.text(21, 1.06, 'III', ha='center', fontsize=9.5)
ax.set_xlim(0, 30); ax.set_ylim(0, 1.16); ax.set_xlabel(r'time after injury $\tau$ (min)'); ax.set_ylabel('normalised value')
S.frame_legend(ax.legend(loc='lower right', fontsize=7.6))
S.label(ax, 'd', x=-0.25)
# (e) ignition time course
ax = axs[1, 1]
ts = np.maximum(b['tau'], 1)
ax.loglog(ts, b['e2wmax'], color=S.R, label='thrombin')
ax.loglog(ts, b['e5wmax'], color=S.M, ls='--', label='factor Va')
ax.axhline(1.0, color=S.K, lw=0.7)
ax.set_xlim(1, 1800); ax.set_xticks([1, 10, 100, 1000]); ax.set_ylim(1e-3, 2e3); ax.set_xlabel(r'time after injury $\tau$ (s)'); ax.set_ylabel('peak wall level (nM)')
S.frame_legend(ax.legend(loc='lower right', fontsize=7.6))
S.label(ax, 'e', x=-0.25)
# (f) extent of the deposit
ext = np.array([(x[b['snaps'][k]['phi'] > 0.1].min(), x[b['snaps'][k]['phi'] > 0.1].max()) if (b['snaps'][k]['phi'] > 0.1).any() else (np.nan, np.nan) for k in keys])
ax = axs[1, 2]
ax.axhspan(45, 55, color=INJ, lw=0)
ax.plot(tmin, ext[:, 1], color=S.R, marker='o', ms=2.8, label='downstream edge')
ax.plot(tmin, ext[:, 0], color=S.B, marker='s', ms=2.8, ls='--', label='upstream edge')
ax.text(28, 50, 'injured wall', ha='right', va='center', fontsize=8.2)
ax.set_xlim(0, 30); ax.set_ylim(34, 82); ax.set_xlabel(r'time after injury $\tau$ (min)'); ax.set_ylabel(r'deposit edge (mm)')
S.frame_legend(ax.legend(loc='upper left', fontsize=7.6))
S.label(ax, 'f', x=-0.27)
fig.savefig(__import__('os').environ.get('PAPER1_ROOT', '..') + '/figs/fig5.png')
late = tmin >= 10
print('stage1 %.1f min; front %.2f mm/min' % (tau[i1], np.polyfit(tmin[late], ext[late, 1], 1)[0]))
