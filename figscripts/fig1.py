import numpy as np, matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle, Polygon
import style3 as S
S.setup()
fig = plt.figure(figsize=(S.TW, 6.0))
axA = fig.add_axes([0.0, 0.50, 1.0, 0.50]); axB = fig.add_axes([0.0, 0.0, 1.0, 0.50])
for a in (axA, axB):
    a.set_xlim(0, 10); a.set_ylim(0, 5); a.axis('off')
axA.set_ylim(0.8, 5.0)
K = 'black'
# ---------------- (a) vessel segment
ax = axA
ax.text(0.05, 4.85, '(a)', fontsize=11.5, fontweight='bold', va='top')
x0, x1 = 1.2, 6.9
xx = np.linspace(x0, x1, 300)
top = 3.15 + 0.06 * np.sin(2 * np.pi * (xx - x0) / 2.8); bot = 1.85 - 0.06 * np.sin(2 * np.pi * (xx - x0) / 2.8)
ax.fill_between(xx, bot, top, color='#E6F0FF', lw=0)
ax.plot(xx, top, color=K, lw=1.6); ax.plot(xx, bot, color=K, lw=1.6)
# thrombus (mural, upper and lower)
th = 0.42 * np.clip(np.minimum((xx - 2.5) / 0.35, (4.4 - xx) / 1.0), 0, 1)
ax.fill_between(xx, top - th, top, where=th > 0, color='#E00000', alpha=0.9, lw=0)
ax.fill_between(xx, bot, bot + th, where=th > 0, color='#E00000', alpha=0.9, lw=0)
ax.add_patch(Rectangle((2.55, 1.55), 0.65, 0.22, color=S.BR))
ax.text(2.88, 1.40, r'injury $\chi(x)$', ha='center', va='top', fontsize=9.5, fontweight='bold')
ax.text(3.45, 2.50, r'thrombus $\phi(x,\tau)$', ha='center', va='center', fontsize=9.5, fontweight='bold', color=S.K)
ax.annotate('', xy=(2.15, 2.5), xytext=(1.35, 2.5), arrowprops=dict(arrowstyle='-|>', color=S.B, lw=1.8))
ax.text(1.75, 2.77, r'$A,\ Q$', ha='center', fontsize=10, fontweight='bold', color=S.K)
ax.annotate('', xy=(6.6, 2.5), xytext=(5.6, 2.5), arrowprops=dict(arrowstyle='-|>', color=S.B, lw=1.8))
ax.text(5.15, 2.95, r'core: $a,\ e_{10},\ e_2$', ha='center', fontsize=9.5, fontweight='bold', color=S.K)
ax.plot([x0, x0], [1.2, 3.75], ls=':', color=K, lw=1); ax.plot([x1, x1], [1.2, 3.75], ls=':', color=K, lw=1)
ax.text(x0, 1.05, r'$x=0$', ha='center', va='top', fontsize=9.5, fontweight='bold')
ax.text(x1, 1.05, r'$x=L$', ha='center', va='top', fontsize=9.5, fontweight='bold')
# inlet pressure waveform icon
tw = np.linspace(0, 1, 100); w = np.exp(-((tw - 0.17) / 0.075)**2) + 0.26 * np.exp(-((tw - 0.5) / 0.06)**2)
ax.plot(0.25 + 0.75 * tw, 3.55 + 0.6 * w, color=K, lw=1.3)
ax.text(0.62, 4.35, r'$p_{in}(t)$', ha='center', fontsize=10, fontweight='bold')
ax.annotate('', xy=(1.15, 3.3), xytext=(0.75, 3.6), arrowprops=dict(arrowstyle='-|>', color=K, lw=1.2))
# Windkessel
def resistor(x, y, L):
    xs = np.linspace(x, x + L, 13); ys = y + 0.12 * np.array([0, 1, -1, 1, -1, 1, -1, 1, -1, 1, -1, 1, 0])
    ax.plot(xs, ys, color=K, lw=1.4)
ax.plot([x1, 7.15], [2.5, 2.5], color=K, lw=1.4); resistor(7.15, 2.5, 0.75); ax.plot([7.9, 8.35], [2.5, 2.5], color=K, lw=1.4)
resistor(8.35, 2.5, 0.75); ax.plot([9.1, 9.35], [2.5, 2.5], color=K, lw=1.4)
ax.plot([8.12, 8.12], [2.5, 2.15], color=K, lw=1.4); ax.plot([7.95, 8.29], [2.15, 2.15], color=K, lw=1.8); ax.plot([7.95, 8.29], [2.03, 2.03], color=K, lw=1.8)
ax.plot([8.12, 8.12], [2.03, 1.75], color=K, lw=1.4)
ax.text(7.52, 2.75, r'$R_1$', ha='center', fontsize=10, fontweight='bold'); ax.text(8.72, 2.75, r'$R_2$', ha='center', fontsize=10, fontweight='bold')
ax.text(8.45, 2.02, r'$C$', ha='left', va='center', fontsize=10, fontweight='bold'); ax.text(9.45, 2.5, r'$p_v$', ha='left', va='center', fontsize=10, fontweight='bold')
ax.text(8.2, 3.3, 'Windkessel', ha='center', fontsize=9.5, fontweight='bold')
# wall-layer zoom box
ax.add_patch(FancyBboxPatch((6.85, 3.85), 3.05, 1.05, boxstyle='round,pad=0.02', fc='white', ec=K, lw=1.0))
ax.add_patch(Rectangle((7.0, 3.97), 2.75, 0.22, color='#FFE0C0'))
ax.plot([7.0, 9.75], [3.97, 3.97], color=K, lw=1.6)
ax.text(8.38, 4.08, r'wall layer $h$: $e^w_{10},\ e^w_5,\ e^w_2,\ a^w$', ha='center', va='center', fontsize=8.6, fontweight='bold')
ax.annotate('', xy=(8.38, 4.67), xytext=(8.38, 4.24), arrowprops=dict(arrowstyle='<|-|>', color=K, lw=1.1))
ax.text(8.5, 4.47, r'$k_m\propto\dot\gamma_w^{1/3}$', ha='left', va='center', fontsize=9, fontweight='bold')
ax.text(7.05, 4.47, 'lumen core', ha='left', va='center', fontsize=8.6, fontweight='bold')
ax.annotate('', xy=(6.85, 4.0), xytext=(4.3, 3.2), arrowprops=dict(arrowstyle='-', color=K, lw=0.8, ls='--'))
# ---------------- (b) coupling map
ax = axB
ax.text(0.05, 4.9, '(b)', fontsize=11.5, fontweight='bold', va='top')
W, H = 2.75, 1.05
boxes = {'hd': (0.25, 3.45, 'Pulsatile haemodynamics', r'$A,\ Q$ (fast, $t$)', 'white'),
         'sh': (3.62, 3.45, 'Lumen wall shear', r'$\dot\gamma_w,\ \tau_w$ from $q_l,\ A_l$', 'white'),
         'ex': (7.0, 3.45, 'Lévêque exchange', r'$w_E\propto|\dot\gamma_w|^{1/3}$', 'white'),
         'G': (0.25, 0.35, 'Hydraulic conductance', r'$G=G_l(\phi)+G_c(\kappa_\parallel,\phi)$', 'white'),
         'th': (3.62, 0.35, 'Thrombus (Cahn–Hilliard)', r'$\phi$ (slow, $\tau=\Lambda t$)', 'white'),
         'ch': (7.0, 0.35, 'Wall-layer chemistry', r'Xa, Va, IIa, $a^w$ (LF kinetics)', 'white')}
for k, (x, y, t1, t2, fc) in boxes.items():
    ax.add_patch(FancyBboxPatch((x, y), W, H, boxstyle='round,pad=0.02,rounding_size=0.08', fc=fc, ec=K, lw=1.1))
    ax.text(x + W / 2, y + H - 0.28, t1, ha='center', va='center', fontsize=9.6, fontweight='bold')
    ax.text(x + W / 2, y + 0.33, t2, ha='center', va='center', fontsize=9.4)
def arr(p, q, txt=None, tx=None, ha='center', rad=0.0):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle='-|>', mutation_scale=13, lw=1.4, color=K, connectionstyle=f'arc3,rad={rad}'))
    if txt: ax.text(tx[0], tx[1], txt, ha=ha, va='center', fontsize=9, fontweight='bold')
arr((3.0, 3.98), (3.62, 3.98))
arr((6.37, 3.98), (7.0, 3.98))
arr((8.38, 3.45), (8.38, 1.40), r'dilution of', (8.5, 2.62), ha='left')
ax.text(8.5, 2.30, r'Xa, IIa', ha='left', va='center', fontsize=9, fontweight='bold')
arr((6.37, 0.70), (7.0, 0.70))
ax.text(6.50, 1.62, r'growth $S$', ha='center', va='center', fontsize=9, fontweight='bold')
arr((3.62, 0.88), (3.0, 0.88))
ax.text(3.31, 1.28, r'$G(\phi)$', ha='center', va='center', fontsize=9, fontweight='bold')
arr((1.62, 1.40), (1.62, 3.45), r'friction $-AQ/(\rho G)$', (1.75, 2.42), ha='left')
arr((5.0, 3.45), (5.0, 1.40), r'erosion', (4.88, 2.62), ha='right')
ax.text(4.88, 2.28, r'$\langle\tau_w/\tau_e-1\rangle_+$', ha='right', va='center', fontsize=9, fontweight='bold')
arr((7.0, 1.05), (6.37, 1.05), rad=0.0)
ax.text(6.68, 0.12, r'membrane $\theta(\phi)$, surface $s$', ha='center', va='center', fontsize=9, fontweight='bold')
arr((6.2, 3.45), (7.35, 1.40))
ax.text(5.8, 2.62, r'shear', ha='center', va='center', fontsize=9, fontweight='bold')
ax.text(5.8, 2.30, r'activation', ha='center', va='center', fontsize=9, fontweight='bold')
fig.savefig(__import__('os').environ.get('PAPER1_ROOT', '..') + '/figs/fig1.png')
