"""Figure 4: ignition criterion (Proposition 3) and pulsatility (Proposition 4) against the full model."""
import sys, pickle, json, numpy as np, matplotlib.pyplot as plt
sys.path.insert(0, __import__('os').environ.get('PAPER1_ROOT', '..') + '/analysis'); sys.path.insert(0, __import__('os').environ.get('PAPER1_ROOT', '..') + '/solver')
import theory, model
import style3 as S
S.setup()
D = __import__('os').environ.get('PAPER1_ROOT', '..') + '/data/'
R = pickle.load(open(D + 'ignition.pkl', 'rb'))
GC = pickle.load(open(D + 'gamma_cycles.pkl', 'rb'))
TFs = [0.01, 0.02, 0.04, 0.08, 0.16, 0.32, 0.64]; FR = [0.25, 1.0, 4.0]; DP = [0.0, 5.33e3]
HOR = 600.0
rows = []
for fR in FR:
    for dp in DP:
        g = GC[(fR, dp)]
        for TF in TFs:
            r = R['fR=%g dp=%g TF=%g' % (fR, dp, TF)]
            P = model.baseline(); P.update(R2=2.4e9 * fR, dp=dp, TF=TF)
            th = theory.ignition(P, g); thm = theory.ignition(P, np.full(4, np.mean(np.abs(g))))
            ign = r['e2wmax'].max() > 1.0
            lag = np.interp(1.0, r['e2wmax'], r['tau']) if ign else np.nan
            if ign:
                i = np.argmax(r['e2wmax'] > 1.0); lag = np.interp(1.0, r['e2wmax'][i - 1:i + 1], r['tau'][i - 1:i + 1]) if i > 0 else r['tau'][0]
            rows.append(dict(fR=fR, dp=dp, TF=TF, gm=np.mean(np.abs(g)), ign=ign, lag=lag, lag_th=th['lag'], lag_thm=thm['lag'],
                             TFs=th['TFstar'], TFs_m=thm['TFstar'], RT=th['RT']))
rows_ = rows
ign_pred = lambda w: np.isfinite(w['lag_th']) and w['lag_th'] <= HOR
acc = np.mean([ign_pred(w) == w['ign'] for w in rows])

fig, axs = plt.subplots(1, 3, figsize=(S.TW, 3.45))
plt.subplots_adjust(left=0.09, right=0.985, top=0.75, bottom=0.16, wspace=0.42)
gg = np.logspace(np.log10(100), np.log10(2500), 60)
P0 = model.baseline()
curve = [theory.ignition(P0, np.full(4, v))['TFstar'] for v in gg]
from scipy.optimize import brentq
def tf_hor(gam_t, P=None):
    P = P0 if P is None else P
    def fz(lt):
        Q = dict(P); Q['TF'] = np.exp(lt); return theory.ignition(Q, gam_t)['lag'] - HOR
    return np.exp(brentq(fz, np.log(1e-3), np.log(10)))
curve10 = [tf_hor(np.full(4, v)) for v in gg]
# (a) ignition map
ax = axs[0]
ax.loglog(gg, curve, color=S.K, label=r'$\mathcal{R}_T=1$ (threshold $\mathrm{TF}^{*}$)')
ax.loglog(gg, curve10, color=S.K, ls='--', label=r'predicted lag $=10$ min')
for w in rows:
    c = S.B if w['dp'] == 0 else S.R; m = 's' if w['dp'] == 0 else 'o'
    xg = w['gm'] * (0.92 if w['dp'] == 0 else 1.08)
    ax.plot(xg, w['TF'], marker=m, ms=4.6, color=c, mfc=c if w['ign'] else 'white', mew=1.1, ls='none')
ax.set_xlim(100, 2500); ax.set_ylim(0.005, 1.5)
ax.set_xlabel(r'mean wall shear rate $\langle|\dot\gamma_w|\rangle$ (s$^{-1}$)'); ax.set_ylabel(r'tissue factor TF (fmol cm$^{-2}$)')
S.label(ax, 'a', x=-0.27)
# (b) lag, predicted against simulated
ax = axs[1]
for w in rows:
    if w['ign'] and np.isfinite(w['lag_th']):
        c = S.B if w['dp'] == 0 else S.R; m = 's' if w['dp'] == 0 else 'o'
        ax.loglog(w['lag'], w['lag_th'], marker=m, color=c, ms=4.6, ls='none', mfc=c)
ax.loglog([5, 1000], [5, 1000], color=S.K, lw=1.0, ls='--')
ax.text(300, 200, 'equality', rotation=45, ha='center', va='top', fontsize=8.2)
ax.set_xlim(8, 1000); ax.set_ylim(8, 1000)
ax.set_xlabel('simulated lag to 1 nM thrombin (s)'); ax.set_ylabel(r'predicted lag $\tau_{\mathrm{lag}}$ (s)')
S.label(ax, 'b', x=-0.27)
lerr = [abs(w['lag_th'] / w['lag'] - 1) for w in rows if w['ign'] and np.isfinite(w['lag_th'])]
# (c) lag against tissue factor at the baseline flow
ax = axs[2]
gb = GC[(1.0, 5.33e3)]
tfs = np.logspace(np.log10(0.04), 1.2, 200); lg = []
for v in tfs:
    Q = dict(P0); Q['TF'] = v; lg.append(theory.ignition(Q, gb)['lag'])
lg = np.array(lg); lg[~np.isfinite(lg)] = np.nan
ax.loglog(tfs, lg, color=S.K, lw=1.0, ls='-')
TFb = theory.ignition(P0, gb)['TFstar']
ax.axvline(TFb, color=S.K, ls=':', lw=1.0)
ax.text(TFb * 1.15, 2.4, r'$\mathrm{TF}^{*}$', fontsize=9.5)
ax.annotate('Proposition 3', xy=(2.2, 8.5), xytext=(0.9, 180), fontsize=8.4, arrowprops=dict(arrowstyle='-', lw=0.8, color=S.K))
ws = [w for w in rows if w['fR'] == 1.0 and w['dp'] == 5.33e3 and w['ign']]
ax.loglog([w['TF'] for w in ws], [w['lag'] for w in ws], 'o', color=S.R, ms=4.8, label=r'(c) simulation, no growth ($k_g=0$)')
ST = pickle.load(open(D + 'sens_tf.pkl', 'rb')); lt = []
for k, r in ST.items():
    i = np.argmax(r['e2wmax'] > 1.0)
    if r['e2wmax'].max() > 1: lt.append((r['P']['TF'], np.interp(1.0, r['e2wmax'][i - 1:i + 1], r['tau'][i - 1:i + 1])))
lt = sorted(lt)
ax.loglog([a for a, _ in lt], [b_ for _, b_ in lt], 's', color=S.B, ms=4.8, mfc='white', mew=1.2, label='(c) simulation, with growth')
ax.set_xlim(0.04, 15); ax.set_ylim(1.5, 3000)
ax.set_xlabel(r'tissue factor TF (fmol cm$^{-2}$)'); ax.set_ylabel(r'lag to 1 nM thrombin (s)')
S.label(ax, 'c', x=-0.27)
h, l = axs[0].get_legend_handles_labels(); h2, l2 = axs[2].get_legend_handles_labels()
hh = h + [plt.Line2D([], [], marker='s', color=S.B, ms=5, ls='none'), plt.Line2D([], [], marker='o', color=S.R, ms=5, ls='none'),
          plt.Line2D([], [], marker='o', color=S.K, mfc=S.K, ms=5, ls='none'), plt.Line2D([], [], marker='o', color=S.K, mfc='white', ms=5, ls='none')]
ll = l + ['steady inflow', 'pulsatile inflow', 'burst within 10 min', 'no burst within 10 min'] + l2; hh = hh + h2
S.frame_legend(fig.legend(hh, ll, loc='upper center', ncol=3, bbox_to_anchor=(0.53, 1.02), fontsize=7.9, columnspacing=1.2))
fig.savefig(__import__('os').environ.get('PAPER1_ROOT', '..') + '/figs/fig4.png')
sim_thr = {}
for dp in DP:
    for fR in FR:
        ws_ = [w for w in rows if w['fR'] == fR and w['dp'] == dp]
        yes = [w['TF'] for w in ws_ if w['ign']]; no = [w['TF'] for w in ws_ if not w['ign']]
        sim_thr[(fR, dp)] = (ws_[0]['gm'], max(no) if no else TFs[0] / 2, min(yes) if yes else np.nan)

# pulsatile vs steady threshold at equal mean shear (interpolated steady theory and simulation)
drops = []
for fR in FR:
    gm_p = sim_thr[(fR, 5.33e3)][0]
    w = [w for w in rows if w['fR'] == fR and w['dp'] == 5.33e3][0]
    steady_at = theory.ignition(P0, np.full(4, gm_p))['TFstar']
    drops.append(100 * (1 - w['TFs'] / steady_at))
base = theory.ignition(model.baseline(), GC[(1.0, 5.33e3)])
num = dict(ign_acc=100 * acc, n=len(rows), lag_err=100 * np.median(lerr), lag_err90=100 * np.percentile(lerr, 90),
           pulse_drop=drops, gam={str(k): float(np.mean(np.abs(v))) for k, v in GC.items()},
           RT_base=base['RT'], lag_base_th=base['lag'], sim_thr={str(k): v for k, v in sim_thr.items()},
           slope=float(np.polyfit(np.log(gg), np.log(curve), 1)[0]), TFstar_base=TFb, tf_lag_sim=lt)
num.update(curve_g=gg.tolist(), curve_TF=[float(v) for v in curve],
           puls_g=[sim_thr[(f, 5.33e3)][0] for f in FR], puls_TF=[tf_hor(GC[(f, 5.33e3)]) for f in FR], curve10=[float(v) for v in curve10])
pickle.dump(rows, open(D + 'fig4_rows.pkl', 'wb'))
json.dump(num, open(D + 'num_fig4.json', 'w'), default=float)
