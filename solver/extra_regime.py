"""Extra runs near the occlusion boundary (weak erosion), with checkpoints."""
import os, pickle
from multiprocessing import Pool
import experiments as E
OUT = E.OUT + 'regime/'
os.makedirs(OUT, exist_ok=True)
def job(args):
    tag = args[0]; fn = OUT + tag.replace(' ', '_') + '.pkl'
    if os.path.exists(fn): return tag
    t, r = E._run(args); pickle.dump(r, open(fn + '.tmp', 'wb')); os.replace(fn + '.tmp', fn)
    print('done', tag, flush=True); return tag
if __name__ == '__main__':
    jobs = [('ks=%g ke=%g' % (ks, ke), dict(ks=ks, ke=ke), dict(snap_every=1e9)) for ke in [0.0001, 0.0002] for ks in [0, 2, 20]]
    with Pool(2) as p:
        for _ in p.imap_unordered(job, jobs): pass
    print('extra done', flush=True)
