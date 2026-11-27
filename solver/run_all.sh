#!/bin/bash
# Regenerates every simulation result of Paper I (about 4 h on two cores).
cd "$(dirname "$0")"
for g in main ignition ks kappa dp tf lambda grid; do python3 -u experiments.py $g; done
python3 -u regime_ckpt.py
python3 -u extra_regime.py
python3 -u verify.py steady wave cycle energy
