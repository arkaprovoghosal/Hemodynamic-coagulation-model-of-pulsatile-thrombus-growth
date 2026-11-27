# Code for "A Reduced-Order Coupled Haemodynamic–Coagulation Model of Pulsatile Thrombus Growth"

Arindam Phani, Subhayan Guha Thakurta, Arkaprovo Ghosal

This folder regenerates every number, figure and table of the manuscript.

## Requirements
Python 3.10+ with numpy, scipy, matplotlib (python-pptx, python-docx and lxml for the deck and Word file; pandoc and pdflatex for the documents) and a C compiler.

## Layout
| Folder | Contents |
|---|---|
| `solver/` | `fast.c` (haemodynamics, Windkessel, core and wall-layer chemistry); `model.py` (parameters, adaptive slow-time acceleration, Cahn–Hilliard and Va updates); `experiments.py`, `regime_ckpt.py`, `extra_regime.py` (all simulation groups); `verify.py`; `run_all.sh` |
| `analysis/` | `theory.py` (ignition criterion, Proposition 3); `plateau.py` (growth–erosion balance and blockage numbers, Section 4.2) |
| `figscripts/` | `fig1.py` … `fig8.py` and the house style `style3.py` |
| `pptx/` | editable PowerPoint version of every figure panel |
| `build/` | manuscript source and assembly (Word and PDF) |

## Running
```
cd solver
gcc -O3 -march=native -shared -fPIC -o libfast2.so fast.c -lm
python3 ../analysis/theory.py
bash run_all.sh                     # about 4.5 h on two cores
cd ../figscripts && for i in 1 2 3 4 5 6 7 8; do python3 fig$i.py; done
cd ../pptx && python3 build_deck.py
```
Run each script from its own folder; outputs go to `../data` and `../figs`. Set `PAPER1_ROOT` to use another location.
