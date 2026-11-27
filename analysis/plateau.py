"""Growth-erosion balance for the plateau occupancy and the blockage number (Section 4.2, Figure 8)."""
import sys, numpy as np
sys.path.insert(0, __import__('os').environ.get('PAPER1_ROOT', '..') + '/solver'); sys.path.insert(0, __import__('os').environ.get('PAPER1_ROOT', '..') + '/analysis')
from scipy.optimize import brentq
import model, theory

def a_wall(P, gam, s, e2=80.0, ac=0.01):
    """Steady activated-platelet fraction in the wall layer at shear gam on surface s."""
    wP = theory.kmass(gam, P['DPL'], P['lm']) / P['h']
    z = (gam / P['gc'])**P['nH']
    A = P['kpla'] * e2 / (P['e2s'] + e2) + P['ks'] * z / (1 + z)
    return (A + wP * ac) / (A + P['kd'] + P['kcap'] * s + wP)

def plateau(P, gam0, tau0, e2=80.0):
    """Occupancy phi* at which growth balances erosion at the injury centre (chi = 1), fixed flow."""
    h2 = e2 / (e2 + P['T50'])
    def f(phi):
        gam = gam0 * (1 - phi)**-1.5
        tw = tau0 * (1 - phi)**-1.5
        grow = P['kg'] * a_wall(P, gam, 1 + phi, e2) * h2 * (1 + phi) * (1 - phi)
        erode = P['ke'] * phi * max(tw / P['taue'] - 1, 0.0)
        return grow - erode
    if P['ke'] == 0: return 1.0
    return brentq(f, 1e-6, 1 - 1e-9)

def blockage(P, x, phi, A=None):
    """Thrombus resistance relative to the downstream circulation: B = dR/(Rs0+R1+R2), and its first-harmonic analogue."""
    A = np.full_like(x, P['A0']) if A is None else A
    ph = np.clip(phi, 0, 1)
    G = (1 - ph)**2 * A**2 / (P['KR'] * P['mu']) + P['kappa'] * ph * A / P['mu']
    G0 = A**2 / (P['KR'] * P['mu'])
    dR = np.trapezoid(1 / G - 1 / G0, x); Rs0 = np.trapezoid(1 / G0, x)
    w1 = 2 * np.pi / P['Tc']; Z1 = P['R1'] + P['R2'] / (1 + 1j * w1 * P['R2'] * P['C'])
    return dR / (Rs0 + P['R1'] + P['R2']), dR / abs(Rs0 + Z1), Rs0
