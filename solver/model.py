"""Python driver: parameters, slow (thrombus + Va) update, diagnostics."""
import numpy as np, ctypes, os, time
from numpy.ctypeslib import ndpointer
_lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'libfast2.so'))
NAMES = ['L', 'rho', 'mu', 'beta', 'A0', 'p0', 'KR', 'kappa', 'R1', 'R2', 'C', 'pv',
         'pbar', 'dp', 'Tc', 'D', 'ain', 'zeta',
         'h', 'lm', 'DE', 'DPL', 'kTF', 'm10', 'TF', 'xc', 'wx',
         'k10in', 'kTFPI', 'k2in', 'kPRO', 'mPRO', 'Kc', 'Kth', 'phi0',
         'm52', 'm510', 'S5', 'kpla', 'e2s', 'ks', 'gc', 'nH', 'kd', 'kcap',
         'kg', 'T50', 'ke', 'taue', 'wshape', 'frictionless', 'nonrefl', 'pulse_amp', 'pulse_t0', 'pulse_w']
D1 = ndpointer(np.float64, flags='C_CONTIGUOUS')
_lib.advance.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_double, D1] + [D1] * 8 + [D1] * 3 + [D1] * 7 + [D1] + [D1] * 10 + [ctypes.c_int]
_lib.advance.restype = ctypes.c_int

def baseline():
    r0 = 3.0e-3; A0 = np.pi * r0**2; E, hw = 0.8e6, 0.6e-3
    beta = 4 / 3 * np.sqrt(np.pi) * E * hw; rho = 1060.0
    c0 = np.sqrt(beta / (2 * rho * A0)) * A0**0.25
    zeta = 9.0
    P = dict(L=0.20, rho=rho, mu=3.5e-3, beta=beta, A0=A0, p0=10.67e3, KR=2 * np.pi * (zeta + 2), kappa=1e-11,
             R1=rho * c0 / A0, R2=2.4e9, C=2.0e-10, pv=666.0, pbar=12.67e3, dp=5.33e3, Tc=1.0, D=1e-5, ain=0.01, zeta=zeta,
             # near-wall layer and Leveque exchange
             h=3e-6, lm=1e-2, DE=5e-11, DPL=2.5e-11,
             # Leiderman-Fogelson kinetics (excess-substrate Michaelis-Menten factors folded in)
             kTF=1.15, m10=170 / (450 + 170), TF=1.0, xc=0.05, wx=5e-3,
             k10in=0.1, kTFPI=0.04, k2in=0.2, kPRO=30.0, mPRO=1400 / (300 + 1400), Kc=2.5, Kth=0.02, phi0=0.05,
             m52=0.23 * 10 / (71.7 + 10), m510=0.046 * 10 / (10.4 + 10), S5=332.0,
             kpla=0.5, e2s=1.0, ks=2.0, gc=2500.0, nH=4.0, kd=0.1, kcap=1.0,
             kg=0.05, T50=5.0, ke=0.01, taue=25.0, wshape=1.0, frictionless=0.0, nonrefl=0.0,
             pulse_amp=0.0, pulse_t0=0.0, pulse_w=1.0,
             # slow-time quantities (python side)
             k5d=0.005, Dphi=1e-8, ell=2e-3, Lam=20.0, dtw=0.01, lam_tol=0.05)
    P['c0'] = c0
    return P

def pvec(P):
    return np.array([float(P[k]) for k in NAMES])

def chi_profile(x, P):
    z = (x - P['xc']) / P['wx']
    return 0.5 * (1 - np.tanh(4 * (np.abs(z) - 1)))     # smoothed indicator, width 2 wx

class Sim:
    def __init__(self, P, N=200, cfl=0.8):
        self.P = P; self.N = N; self.x = np.linspace(0, P['L'], N + 1); self.dx = P['L'] / N
        self.pv_ = pvec(P)
        A0 = P['A0']; self.A = np.full(N + 1, A0 * 1.0)
        # start at the mean pressure, at rest
        pm = P['pbar'] if P['wshape'] < 1.5 else P['p0']
        self.A[:] = (np.sqrt(A0) + (pm - P['p0']) * A0 / P['beta'])**2
        self.Q = np.zeros(N + 1)
        z = lambda: np.zeros(N + 1)
        self.a = np.full(N + 1, P['ain']); self.e10 = z(); self.e2 = z()
        self.e10w = z(); self.e2w = z(); self.aw = np.full(N + 1, P['ain'])
        self.phi = z(); self.e5w = z(); self.chi = chi_profile(self.x, P)
        self.scal = np.array([0.0, pm])
        cmax = P['c0'] * 1.25 + 2.0
        self.dt = cfl * self.dx / cmax
        self.acc = [z() for _ in range(7)]
        self._build_ch()
    def _build_ch(self):
        N, dx, P = self.N, self.dx, self.P
        Lh = np.zeros((N + 1, N + 1))
        for i in range(N + 1):
            Lh[i, i] = -2
            Lh[i, i - 1 if i > 0 else 1] += 1
            Lh[i, i + 1 if i < N else N - 1] += 1
        Lh /= dx**2
        self.Lh = Lh
        self.s_stab = 2.0; self._lu = {}
        self.dtau = P['Lam'] * P['dtw']
    def lu(self, Lam):
        import scipy.linalg as sl
        if Lam not in self._lu:
            P, Lh, s = self.P, self.Lh, self.s_stab
            dtau = Lam * P['dtw']
            Mx = np.eye(self.N + 1) - dtau * P['Dphi'] * s * Lh + dtau * P['Dphi'] * P['ell']**2 * Lh @ Lh
            self._lu[Lam] = sl.lu_factor(Mx)
        return self._lu[Lam]
    def step_fast(self, n, species=True, series=True):
        N = self.N
        out = [np.zeros(n) for _ in range(10)]
        for a_ in self.acc: a_[:] = 0
        _lib.advance(N, n, self.dt, self.pv_, self.A, self.Q, self.a, self.e10, self.e2, self.e10w, self.e2w, self.aw,
                     self.phi, self.e5w, self.chi, *self.acc, self.scal, *out, int(species))
        return out
    @property
    def t(self): return self.scal[0]
    def slow_update(self, Sbar, J5bar, Lam=None):
        import scipy.linalg as sl
        P = self.P; ph = self.phi; s = self.s_stab
        Lam = P['Lam'] if Lam is None else Lam
        dtau = Lam * P['dtw']
        psi1 = 2 * ph * (1 - ph) * (1 - 2 * ph)
        rhs = ph + dtau * (P['Dphi'] * self.Lh @ (psi1 - s * ph) + Sbar)
        self.phi = sl.lu_solve(self.lu(Lam), rhs)
        m = P['phi0'] * self.chi + np.clip(self.phi, 0, 1)
        self.e5w = self.e5w + dtau * (J5bar - P['k5d'] * self.e5w)
        self.e5w = np.where(m > 0, np.minimum(self.e5w, P['S5'] * m), 0.0)

def run(P, N=200, tau_end=1800.0, spin=4.0, snap_every=30.0, wave_at=(0, 600, 1200, 1800), verbose=False, cfl=0.8):
    """Full coupled simulation. Returns dict of diagnostics."""
    s = Sim(P, N, cfl)
    nw = max(1, int(round(P['dtw'] / s.dt))); s.dt = P['dtw'] / nw      # integer steps per window
    nspin = int(round(spin / P['dtw']))
    for k in range(nspin):
        s.step_fast(nw)
    ncyc = int(round(P['Tc'] / P['dtw']))
    LEVELS = [1.0, 2.0, 5.0, 10.0, 20.0, 40.0]
    res = dict(x=s.x, tau=[], Rs=[], e2wmax=[], e5wmax=[], V=[], phimax=[], Qmean=[], Q1=[], Qpp=[], pp07=[], Dv=[], Dth=[], Lam=[],
               snaps={}, waves={}, phimin_all=0.0, phimax_all=0.0, amin=1.0, amax=0.0, e2min=0.0)
    cyc = dict(Q=[], p34=[], p07=[], Dv=[], Dth=[], P0=[], PL=[], E=[], pin=[], pL=[])
    accum = None; wcount = 0; cm = None
    tau = 0.0; next_snap = 0.0; waves_left = sorted(wave_at)
    Lam = 1.0
    t0 = time.time()
    while True:
        out = s.step_fast(nw)
        Sbar = s.acc[0] / nw; J5 = s.acc[1] / nw
        cur = dict(tau=s.acc[2] / nw, aw=s.acc[3] / nw, e2w=s.acc[4] / nw, e10w=s.acc[5] / nw, gam=s.acc[6] / nw)
        if accum is None: accum = {k: v.copy() for k, v in cur.items()}; tau_c0 = tau
        else:
            for k in accum: accum[k] += cur[k]
        wcount += 1
        for k, v in zip(['Q', 'p34', 'p07', 'Dv', 'Dth', 'P0', 'PL', 'E', 'pin', 'pL'], [out[0], out[7], out[8], out[4], out[5], out[2], out[3], out[6], out[1], out[9]]):
            cyc[k].append(v)
        res['phimin_all'] = min(res['phimin_all'], s.phi.min()); res['phimax_all'] = max(res['phimax_all'], s.phi.max())
        res['amin'] = min(res['amin'], s.aw.min(), s.a.min()); res['amax'] = max(res['amax'], s.aw.max(), s.a.max())
        res['e2min'] = min(res['e2min'], s.e2w.min(), s.e2.min(), s.e10w.min(), s.e10.min())
        if wcount == ncyc:          # one cardiac cycle completed: cycle diagnostics
            cm = {k: v / wcount for k, v in accum.items()}
            Qc = np.concatenate(cyc['Q']); p07 = np.concatenate(cyc['p07']); p34 = np.concatenate(cyc['p34'])
            res['tau'].append(tau); res['Qmean'].append(Qc.mean()); res['e2wmax'].append(cm['e2w'].max()); res['e5wmax'].append(s.e5w.max())
            res['Q1'].append(2 * np.abs(np.fft.rfft(Qc)[1]) / len(Qc)); res['Qpp'].append(Qc.max() - Qc.min())
            res['pp07'].append(p07.max() - p07.min()); res['Lam'].append(Lam)
            res['Rs'].append((np.concatenate(cyc['pin']).mean() - np.concatenate(cyc['pL']).mean()) / Qc.mean())
            res['Dv'].append(np.concatenate(cyc['Dv']).mean()); res['Dth'].append(np.concatenate(cyc['Dth']).mean())
            res['V'].append(P['A0'] * np.trapezoid(np.clip(s.phi, 0, None), s.x)); res['phimax'].append(s.phi.max())
            if waves_left and tau >= waves_left[0] - 1e-9:
                res['waves'][int(round(waves_left.pop(0)))] = dict(tau=tau, Q=Qc[::max(1, len(Qc) // 400)], p34=p34[::max(1, len(Qc) // 400)])
            if tau >= next_snap - 1e-9:
                res['snaps'][round(tau, 2)] = dict(phi=s.phi.copy(), e5w=s.e5w.copy(), aw=cm['aw'], e2w=cm['e2w'], tau=cm['tau'],
                                                   e10w=cm['e10w'], gam=cm['gam'], a=s.a.copy(), e2=s.e2.copy(), e10=s.e10.copy())
                next_snap += snap_every
            accum = None; wcount = 0
            for k in cyc: cyc[k] = []
            if verbose and len(res['tau']) % 10 == 0:
                print('tau=%.0f s V=%.3g phimax=%.3f Qmean=%.3g e2w_max=%.3g e5w_max=%.3g Lam=%g (%.0f s)' % (
                    tau, res['V'][-1], res['phimax'][-1], Qc.mean(), cm['e2w'].max(), s.e5w.max(), Lam, time.time() - t0), flush=True)
            if tau >= tau_end - 1e-9:
                break
        # adaptive acceleration: Va must change slowly compared with thrombin relaxation
        Lmax = P['Lam']
        if Lmax > 1:
            m = P['phi0'] * s.chi + np.clip(s.phi, 0, 1)
            L2 = P['k2in'] + (0.807 * np.cbrt(cur['gam'] * P['DE']**2 / P['lm']) + P['DE'] / P['lm']) / P['h']
            ok = m > 0
            if ok.any():
                rate = np.max(np.abs(J5 - P['k5d'] * s.e5w)[ok]) / (s.e5w.max() + 0.05)
                lim = P['lam_tol'] * L2[ok].min() / max(rate, 1e-12)
            else:
                lim = Lmax
            cand = [L for L in LEVELS if L <= min(lim, Lmax)]
            Lam = cand[-1] if cand else 1.0
        else:
            Lam = Lmax
        s.slow_update(Sbar, J5, Lam)
        tau += Lam * P['dtw']
    for k in ['tau', 'Rs', 'e2wmax', 'e5wmax', 'V', 'phimax', 'Qmean', 'Q1', 'Qpp', 'pp07', 'Dv', 'Dth', 'Lam']:
        res[k] = np.array(res[k])
    res['final'] = dict(phi=s.phi.copy(), e5w=s.e5w.copy())
    res['dt'] = s.dt; res['N'] = N
    return res
