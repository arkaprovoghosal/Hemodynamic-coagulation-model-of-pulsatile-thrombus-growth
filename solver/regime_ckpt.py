"""Regime map (k_s x k_e) with per-run checkpoints, so an interrupted sweep resumes where it stopped."""
import os, pickle, time
from multiprocessing import Pool
import experiments as E
OUT = E.OUT + 'regime/'
os.makedirs(OUT, exist_ok=True)
KE = [0.0, 0.0005, 0.001, 0.002, 0.005, 0.01, 0.02]; KS = [0, 0.5, 2, 5, 10, 20]

def job(args):
    tag, over, kw = args
    fn = OUT + tag.replace(' ', '_') + '.pkl'
    if os.path.exists(fn): return tag
    t, r = E._run(args)
    pickle.dump(r, open(fn + '.tmp', 'wb')); os.replace(fn + '.tmp', fn)
    print('done', tag, flush=True)
    return tag

if __name__ == '__main__':
    jobs = [('ks=%g ke=%g' % (ks, ke), dict(ks=ks, ke=ke), dict(snap_every=1e9)) for ke in KE for ks in KS]
    with Pool(2) as p:
        for _ in p.imap_unordered(job, jobs): pass
    res = {t: pickle.load(open(OUT + t.replace(' ', '_') + '.pkl', 'rb')) for t, _, _ in jobs}
    pickle.dump(res, open(E.OUT + 'regime.pkl', 'wb'))
    print('regime done', flush=True)
