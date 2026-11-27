"""Closed-form ignition theory (Proposition 3) evaluated with the simulated wall-shear waveform."""
import sys, numpy as np, pickle
sys.path.insert(0, __import__('os').environ.get('PAPER1_ROOT', '..') + '/solver')
import model
OUT = __import__('os').environ.get('PAPER1_ROOT', '..') + '/data/'

def kmass(g, D, lm):
    return 0.807 * np.cbrt(np.abs(g) * D * D / lm) + D / lm

def gamma_cycle(fR, dp, N=200):
    P = model.baseline(); P.update(R2=2.4e9 * fR, dp=dp)
    s = model.Sim(P, N)
    nw = max(1, int(round(P['dtw'] / s.dt))); s.dt = P['dtw'] / nw
    for _ in range(int(round(4.0 / P['dtw']))):
        s.step_fast(nw, species=False)
    ic = int(np.argmin(abs(s.x - P['xc'])))
    g = []
    for _ in range(int(round(P['Tc'] / s.dt))):
        s.step_fast(1, species=False)
        Al = s.A[ic]; rl = np.sqrt(Al / np.pi)
        g.append((P['zeta'] + 2) * abs(s.Q[ic]) / (Al * rl))
    return np.array(g)

def ignition(P, gam_t, e2dag=1.0):
    """Return dict with R_T, lambda, lag (s), TF*, cycle-averaged rates."""
    h, lm = P['h'], P['lm']
    wE = kmass(gam_t, P['DE'], lm).mean() / h
    uw = 0.5 * np.mean(np.abs(gam_t)) * h
    L10 = P['k10in'] + P['kTFPI'] + wE
    L2 = P['k2in'] + wE
    e7 = P['TF'] * 1e-3 / (h * 100)
    e10 = P['kTF'] * P['m10'] * e7 / L10
    q10 = e10 / (P['Kc'] + e10)
    th0 = P['phi0'] / (P['phi0'] + P['Kth'])
    mP = P['kPRO'] * P['mPRO']
    G2 = mP * th0 * q10 / L2
    RT = np.sqrt(P['m52'] * G2 / P['k5d'])
    lam = P['k5d'] * (RT**2 - 1)
    b5 = th0 * P['m510'] * e10
    if lam > 0:
        lag = np.log(1 + lam * e2dag / (G2 * b5)) / lam
    else:
        lag = np.inf if G2 * b5 / (-lam) < e2dag else np.log(1 - (-lam) * e2dag / (G2 * b5)) / lam
    Gcal = P['m52'] * mP * th0 / (P['k5d'] * L2)
    TFs = (h * 100 / 1e-3) * P['Kc'] * L10 / (P['kTF'] * P['m10']) / (Gcal - 1) if Gcal > 1 else np.inf
    return dict(RT=RT, lam=lam, lag=lag, TFstar=TFs, wE=wE, L2=L2, L10=L10, G=Gcal, gmean=np.mean(np.abs(gam_t)), uw=uw)

if __name__ == '__main__':
    res = {}
    for fR in [0.25, 1.0, 4.0]:
        for dp in [0.0, 5.33e3]:
            g = gamma_cycle(fR, dp)
            res[(fR, dp)] = g
            P = model.baseline(); P.update(R2=2.4e9 * fR, dp=dp)
            print(fR, dp, 'mean gamma %.0f' % np.mean(g), {k: round(float(v), 4) for k, v in ignition(P, g).items()})
    pickle.dump(res, open(OUT + 'gamma_cycles.pkl', 'wb'))
