"""Verification tests and the one-cycle baseline record (Figures 2 and 3)."""
import numpy as np, pickle, sys
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import model
OUT = __import__('os').environ.get('PAPER1_ROOT', '..') + '/data/'

def steady_exact(P, Npts=2001):
    """Steady solution of (5),(6),(9) with constant inlet pressure and Windkessel outlet (phi = 0)."""
    A0, beta, rho, nu = P['A0'], P['beta'], P['rho'], P['mu'] / P['rho']
    Ain = (np.sqrt(A0) + (P['pbar'] - P['p0']) * A0 / beta)**2
    pfun = lambda A: P['p0'] + beta / A0 * (np.sqrt(A) - np.sqrt(A0))
    def shoot(Q, dense=False):
        def f(x, y):
            A = y[0]; c2 = beta * np.sqrt(A) / (2 * rho * A0)
            return [-P['KR'] * nu * Q / A / (c2 - Q**2 / A**2)]
        sol = solve_ivp(f, (0, P['L']), [Ain], rtol=1e-12, atol=1e-18, dense_output=dense, method='DOP853')
        return sol
    def g(Q):
        AL = shoot(Q).y[0, -1]
        return pfun(AL) - (P['pv'] + (P['R1'] + P['R2']) * Q)
    Q = brentq(g, 1e-7, 2e-5, xtol=1e-20, rtol=1e-14)
    sol = shoot(Q, True)
    x = np.linspace(0, P['L'], Npts)
    return Q, x, pfun(sol.sol(x)[0])

def steady_test():
    out = {}
    for N in [50, 100, 200, 400]:
        P = model.baseline(); P['wshape'] = 0.0
        s = model.Sim(P, N)
        for _ in range(int(12.0 / (2000 * s.dt))):
            s.step_fast(2000, species=False)
        Qe, xe, pe = steady_exact(P)
        pn = P['p0'] + P['beta'] / P['A0'] * (np.sqrt(s.A) - np.sqrt(P['A0']))
        pe_n = np.interp(s.x, xe, pe)
        drop = pe[0] - pe[-1]
        out[N] = dict(x=s.x, p=pn, Qnum=s.Q.mean(), Qex=Qe, errQ=abs(s.Q.mean() / Qe - 1),
                      errp=np.abs(pn - pe_n).max() / drop, xe=xe, pe=pe)
        print('steady N=%d errQ=%.2e errp=%.2e' % (N, out[N]['errQ'], out[N]['errp']), flush=True)
    return out

def wave_test():
    out = {}
    for fr in [1.0, 0.0]:
        P = model.baseline(); P.update(wshape=2.0, nonrefl=1.0, frictionless=fr, pulse_amp=50.0, pulse_t0=0.015, pulse_w=0.003)
        s = model.Sim(P, 400)
        i1, i2 = 100, 300
        T = []; p1 = []; p2 = []
        for k in range(int(0.06 / s.dt)):
            s.step_fast(1, species=False)
            pp = P['p0'] + P['beta'] / P['A0'] * (np.sqrt(s.A) - np.sqrt(P['A0']))
            T.append(s.t); p1.append(pp[i1] - P['p0']); p2.append(pp[i2] - P['p0'])
        T, p1, p2 = map(np.array, (T, p1, p2))
        def peak(y):
            k = np.argmax(y); a, b, c = y[k - 1], y[k], y[k + 1]; d = 0.5 * (a - c) / (a - 2 * b + c)
            return T[k] + d * (T[1] - T[0]), b - 0.25 * (a - c) * d
        t1, a1 = peak(p1); t2, a2 = peak(p2)
        c_num = (s.x[i2] - s.x[i1]) / (t2 - t1)
        A0 = P['A0']; c_th = P['c0']
        rate = P['KR'] * P['mu'] / P['rho'] / (2 * A0)
        out['frictionless' if fr else 'friction'] = dict(T=T, p1=p1, p2=p2, c_num=c_num, c_th=c_th, ratio=a2 / a1,
                                                          ratio_th=1.0 if fr else np.exp(-rate * (t2 - t1)))
        print('wave fr=%g c_num=%.4f c_th=%.4f ratio=%.5f th=%.5f' % (fr, c_num, c_th, a2 / a1, out['frictionless' if fr else 'friction']['ratio_th']), flush=True)
    return out

def energy_test(Ns=(100, 200, 400, 800), T_fast=34.0):
    out = {}
    for N in Ns:
        P = model.baseline(); s = model.Sim(P, N)
        nw = max(1, int(round(P['dtw'] / s.dt))); s.dt = P['dtw'] / nw
        for _ in range(int(round(4.0 / P['dtw']))):
            s.step_fast(nw)
        r = []; tt = []; Win = 0.0; cum = 0.0; E0 = None; last = None
        for w in range(int(round(T_fast / P['dtw']))):
            o = s.step_fast(nw)
            P0, PL, E, Dv, Dth = o[2], o[3], o[6], o[4], o[5]
            src = P0 - PL - Dv - Dth
            if E0 is None:
                E0 = E[0]; ss, pp = src, P0
            else:
                ss = np.concatenate([[last[0]], src]); pp = np.concatenate([[last[1]], P0])
            cum += np.trapezoid(ss, dx=s.dt); Win += np.trapezoid(pp, dx=s.dt)
            last = (src[-1], P0[-1])
            r.append((E[-1] - E0 - cum) / max(Win, 1e-30)); tt.append(s.t)
            Sbar = s.acc[0] / nw; J5 = s.acc[1] / nw
            s.slow_update(Sbar, J5, 20.0)
        out[N] = dict(t=np.array(tt) - tt[0], r=np.array(r))
        print('energy N=%d final residual %.2e max %.2e' % (N, r[-1], np.abs(r).max()), flush=True)
    return out

def baseline_cycle():
    """One cardiac cycle before thrombus formation: p and Q at five stations, energy terms."""
    P = model.baseline(); s = model.Sim(P, 200)
    nw = max(1, int(round(P['dtw'] / s.dt))); s.dt = P['dtw'] / nw
    for _ in range(int(round(4.0 / P['dtw']))):
        s.step_fast(nw)
    st = [0, 50, 100, 150, 200]; rec = dict(t=[], p=[], Q=[], P0=[], PL=[], Dv=[], E=[], pin=[])
    nstep = int(round(P['Tc'] / s.dt))
    for k in range(nstep):
        o = s.step_fast(1)
        pp = P['p0'] + P['beta'] / P['A0'] * (np.sqrt(s.A) - np.sqrt(P['A0']))
        rec['t'].append(s.t); rec['p'].append(pp[st]); rec['Q'].append(s.Q[st].copy())
        rec['P0'].append(o[2][0]); rec['PL'].append(o[3][0]); rec['Dv'].append(o[4][0]); rec['E'].append(o[6][0]); rec['pin'].append(o[1][0])
    for k in rec: rec[k] = np.array(rec[k])
    rec['dEdt'] = np.gradient(rec['E'], rec['t'])
    rec['gam'] = None
    # cycle-mean wall shear rate along x (healthy)
    acc = np.zeros(201)
    for k in range(100):
        s.step_fast(nw); acc += s.acc[6] / nw
    rec['gam_mean'] = acc / 100; rec['x'] = s.x; rec['stations'] = np.array(st) * s.dx
    return rec

if __name__ == '__main__':
    what = sys.argv[1:]
    res = {}
    if 'steady' in what: res['steady'] = steady_test()
    if 'wave' in what: res['wave'] = wave_test()
    if 'cycle' in what: res['cycle'] = baseline_cycle()
    if 'energy' in what: res['energy'] = energy_test()
    pickle.dump(res, open(OUT + 'verify_%s.pkl' % '_'.join(what), 'wb'))
