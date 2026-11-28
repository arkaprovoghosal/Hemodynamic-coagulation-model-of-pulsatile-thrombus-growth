# "A Reduced-Order Coupled Haemodynamic–Coagulation Model of Pulsatile Thrombus Growth"

Dr. Arkaprovo Ghosal

Blood flow can initiate coagulation, regulate thrombus growth, and change the downstream pulse as the lumen narrows. Computationally resolving these coupled processes over many cardiac cycles is demanding. We develop a reduced-order model of a compliant arterial segment that combines pulse-wave hemodynamics, coagulation in a thin near-wall reaction layer, and diffuse-interface thrombus growth with shear-driven erosion. The flowing lumen and porous thrombus form parallel hydraulic paths, while shear-dependent exchange couples the reactive wall to the flowing core. Three linked predictions follow. First, a thrombotic reproduction number R_T identifies the tissue-factor threshold and estimates the lag to thrombin generation. A finite-horizon ignition criterion classifies 42 numerical runs correctly, with a median lag-time error of 12%. Second, the growth–erosion balance predicts the plateau occupancy within 0.02 and separates mural from occluding outcomes across the simulated conditions. Third, a blockage number organises changes in mean outflow across 67 runs, with a maximum reported deviation of 3.7%. After 30 min of simulated growth in the baseline case, mean outflow decreases by 10.7%, first-harmonic amplitude by 15.4%, and peak-to-trough amplitude by 39.8%. The numerical model is checked against a high-accuracy steady-flow reference, linear wave theory, mesh refinement, and a mechanical energy balance. These results connect biochemical ignition, mechanical stability, and pulsatile-flow response, while remaining mechanistic predictions rather than clinically validated estimates.

# This code regenerates every critical number and figure of the manuscript.

## Requirements
Python 3.10+ with numpy, scipy, matplotlib and a C compiler.

## Layout
| Folder | Contents |
|---|---|
| `solver/` | `fast.c` (Hemodynamics, Windkessel, core and wall-layer chemistry); `model.py` (parameters, adaptive slow-time acceleration, Cahn–Hilliard and Va updates); `experiments.py`, `regime_ckpt.py`, `extra_regime.py` (all simulation groups); `verify.py`; `run_all.sh` |
| `analysis/` | `theory.py` (ignition criterion, Proposition 3); `plateau.py` (growth–erosion balance and blockage numbers, Section 4.2) |
| `figscripts/` | `fig1.py` … `fig8.py` and the house style `style3.py` |
| `build/` | manuscript source and assembly (Word and PDF) |

## Running

cd solver
gcc -O3 -march=native -shared -fPIC -o libfast2.so fast.c -lm
python3 ../analysis/theory.py
bash run_all.sh                     # about 4.5 h on two cores
cd ../figscripts && for i in 1 2 3 4 5 6 7 8; do python3 fig$i.py; done

Run each script from its own folder; outputs go to `../data` and `../figs`. Set `PAPER1_ROOT` to use another location.
