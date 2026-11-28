#!/bin/bash
# Fit Oliveira_NatCommun2021 by every route, then compare them (WSL / Linux with AMICI).
#   PYANTIGEN_DIR  the PyAntiGen checkout (default: a sibling of this repository)
#   PY             Python with AMICI and PyAntiGen's requirements   (default /opt/venv/bin/python)
#   PY_PETAB       the same plus the `petab` package, for the direct route (default /root/venv_petab/bin/python)
# Five perturbed starts for the AMICI routes, and for Nelder-Mead: seeds 2, 3, 5, 6 and 7. Seeds 1 and 4 start where the objective is above 1e10 (sigma is
# declared 1 on counts in the thousands: 5.9e10 and 1.4e10), which the engine scores as a failed evaluation. The sigma is declared, so
# Levenberg-Marquardt is a route here.
set -e
HERE="$(cd "$(dirname "$0")/../.." && pwd)"
export PYANTIGEN_DIR="${PYANTIGEN_DIR:-$(dirname "$HERE")/PyAntiGen}"
export PYTHONPATH="$PYANTIGEN_DIR"
export PATH="$(dirname "${PY:-/opt/venv/bin/python}"):$PATH"       # AMICI's own SWIG must come first
PY="${PY:-/opt/venv/bin/python}"
PY_PETAB="${PY_PETAB:-/root/venv_petab/bin/python}"
cd "$HERE"
P=Oliveira_NatCommun2021

for SEED in 2 3 5 6 7; do
  SUF="_seed$SEED"
  "$PY" -u benchmarks/fit_problem.py --problem $P --label pyantigen_amici_lbfgsb$SUF --spec OPTIMIZATION_Oliveira_amici --seed $SEED
  "$PY" -u benchmarks/fit_problem.py --problem $P --label pyantigen_amici_lm$SUF     --spec OPTIMIZATION_Oliveira_lm    --seed $SEED
  "$PY_PETAB" -u benchmarks/amici_direct.py --problem $P --spec OPTIMIZATION_Oliveira --seed $SEED --rtol 1e-8 --atol 1e-10 --retry 1e-6:1e-8,1e-5:1e-7,1e-4:1e-6
done
for SEED in 2 3 5 6 7; do
  SUF="_seed$SEED"
  "$PY" -u benchmarks/fit_problem.py --problem $P --label pyantigen_roadrunner_neldermead$SUF --spec OPTIMIZATION_Oliveira --seed $SEED
done
echo "all fits done; compare them (on any platform with the tool's venv):  python benchmarks/compare_fits.py --problem $P"
