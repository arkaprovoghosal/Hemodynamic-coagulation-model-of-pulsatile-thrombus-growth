"""All simulations for the revised Paper I. Usage: python experiments.py <group>"""
import sys, pickle, time, numpy as np
from multiprocessing import Pool
import model
OUT = __import__('os').environ.get('PAPER1_ROOT', '..') + '/data/'

def _run(args):
    tag, over, kw = args
    P = model.baseline(); P.update(over)
    t0 = time.time(); r = model.run(P, **kw)
    r['P'] = P; r['tag'] = tag; r['cpu'] = time.time() - t0
    # drop bulky snapshots unless requested
    if not kw.get('keep_snaps', True): r['snaps'] = {}
    return tag, r

def batch(jobs, name, procs=2):
    with Pool(procs) as pool:
        res = dict(pool.map(_run, jobs))
    pickle.dump(res, open(OUT + name + '.pkl', 'wb'))
    print(name, 'done', flush=True)

def strip(kw):
    kw = dict(kw); kw.pop('keep_snaps', None); return kw

if __name__ == '__main__':
    g = sys.argv[1]
    if g == 'main':
        jobs = [('baseline', {}, {}), ('occlusive', dict(ke=0.0), {})]
        batch([(t, o, strip(k)) for t, o, k in jobs], 'main')
    elif g == 'ks':
        batch([('ks=%g' % v, dict(ks=v), dict(snap_every=1e9)) for v in [0, 0.5, 2, 5, 10, 20]], 'sens_ks')
    elif g == 'kappa':
        jobs = []
        for kap in [1e-12, 1e-11, 1e-10, 1e-9, 1e-8]:
            jobs.append(('base k=%g' % kap, dict(kappa=kap), dict(snap_every=1e9)))
            jobs.append(('occl k=%g' % kap, dict(kappa=kap, ke=0.0), dict(snap_every=1e9)))
        batch(jobs, 'sens_kappa')
    elif g == 'dp':
        batch([('dp=%g' % v, dict(dp=v * 1e3), dict(snap_every=1e9)) for v in [0, 2, 4, 5.33, 6.67, 8]], 'sens_dp')
    elif g == 'tf':
        batch([('TF=%g' % v, dict(TF=v), dict(snap_every=1e9)) for v in [0.1, 0.3, 1, 3, 10]], 'sens_tf')
    elif g == 'regime':
        jobs = []
        for ke in [0.0, 0.0005, 0.001, 0.002, 0.005, 0.01, 0.02]:
            for ks in [0, 0.5, 2, 5, 10, 20]:
                jobs.append(('ks=%g ke=%g' % (ks, ke), dict(ks=ks, ke=ke), dict(snap_every=1e9)))
        batch(jobs, 'regime')
    elif g == 'ignition':
        jobs = []
        for fR in [0.25, 1.0, 4.0]:
            for dp in [0.0, 5.33e3]:
                for TF in [0.01, 0.02, 0.04, 0.08, 0.16, 0.32, 0.64]:
                    jobs.append(('fR=%g dp=%g TF=%g' % (fR, dp, TF), dict(R2=2.4e9 * fR, dp=dp, TF=TF, kg=0.0),
                                 dict(tau_end=600.0, snap_every=1e9)))
        batch(jobs, 'ignition')
    elif g == 'lambda':
        jobs = [('Lam=%g' % L, dict(Lam=L), dict(tau_end=1200.0, snap_every=1e9)) for L in [10, 20, 40]]
        jobs += [('Lam=20 dtw=0.005', dict(dtw=0.005), dict(tau_end=1200.0, snap_every=1e9)),
                 ('Lam=1', dict(Lam=1.0), dict(tau_end=1200.0, snap_every=1e9))]
        batch(jobs, 'lambda')
    elif g == 'grid':
        batch([('N=%d' % N, dict(lam_tol=1e9), dict(N=N, tau_end=600.0, snap_every=600.0)) for N in [50, 100, 200, 400, 800]], 'grid')
