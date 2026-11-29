#!/bin/bash
# Fit Lucarelli_CellSystems2018 by the AMICI routes, then compare them (WSL / Linux with AMICI).
#   PYANTIGEN_DIR  the PyAntiGen checkout (default: a sibling of this repository)
#   PY             Python with AMICI and PyAntiGen's requirements   (default /opt/venv/bin/python)
#   PY_PETAB       the same plus the `petab` package, for the direct route (default /root/venv_petab/bin/python)
# Two perturbed starts (seeds 1 and 2); the two routes of one start run at the same time. 72 parameters over 16 conditions: a fit is hours (budget: 1200
# evaluations). No Nelder-Mead on RoadRunner (72 parameters, seconds per evaluation) and no Levenberg-Marquardt (the 12 genes' noise parameters are
# estimated, so the loss is not a sum of squares).
set -e
HERE="$(cd "$(dirname "$0")/../.." && pwd)"
export PYANTIGEN_DIR="${PYANTIGEN_DIR:-$(dirname "$HERE")/PyAntiGen}"
export PYTHONPATH="$PYANTIGEN_DIR"
export PATH="$(dirname "${PY:-/opt/venv/bin/python}"):$PATH"       # AMICI's own SWIG must come first
PY="${PY:-/opt/venv/bin/python}"
PY_PETAB="${PY_PETAB:-/root/venv_petab/bin/python}"
cd "$HERE"
P=Lucarelli_CellSystems2018

for SEED in 1 2; do
  SUF=""; [ "$SEED" != "1" ] && SUF="_seed$SEED"
  "$PY" -u benchmarks/fit_problem.py --problem $P --label pyantigen_amici_lbfgsb$SUF --spec OPTIMIZATION_Lucarelli_amici --seed $SEED --max-evals 1200 &
  "$PY_PETAB" -u benchmarks/amici_direct.py --problem $P --spec OPTIMIZATION_Lucarelli --seed $SEED --rtol 1e-8 --atol 1e-10 --retry 1e-6:1e-8,1e-5:1e-7,1e-4:1e-6 --max-evals 1200 &
  wait
done
echo "all fits done; compare them (on any platform with the tool's venv):  python benchmarks/compare_fits.py --problem $P"
