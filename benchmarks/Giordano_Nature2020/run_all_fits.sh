#!/bin/bash
# Fit Giordano_Nature2020 by every route, then compare them (WSL / Linux with AMICI).
#   PYANTIGEN_DIR  the PyAntiGen checkout (default: a sibling of this repository)
#   PY             Python with AMICI and PyAntiGen's requirements   (default /opt/venv/bin/python)
#   PY_PETAB       the same plus the `petab` package, for the direct route (default /root/venv_petab/bin/python)
# Five perturbed starts (seeds 1-5) for the AMICI routes and for Nelder-Mead (budget NM_EVALS, default 5000). No Levenberg-Marquardt route: PEtab estimates the noise
# parameters, and least squares needs every sigma declared. AMICI runs at rtol 1e-10 / atol 1e-14: the states are fractions of the population (1e-6 and below), and at atol 1e-10 the
# gradient had the wrong sign at a fitted point (fits_loose_tolerance/ keeps the first benchmark, at 1e-8 / 1e-10).
NM_EVALS="${NM_EVALS:-5000}"
set -e
HERE="$(cd "$(dirname "$0")/../.." && pwd)"
export PYANTIGEN_DIR="${PYANTIGEN_DIR:-$(dirname "$HERE")/PyAntiGen}"
export PYTHONPATH="$PYANTIGEN_DIR"
export PATH="$(dirname "${PY:-/opt/venv/bin/python}"):$PATH"       # AMICI's own SWIG must come first
PY="${PY:-/opt/venv/bin/python}"
PY_PETAB="${PY_PETAB:-/root/venv_petab/bin/python}"
cd "$HERE"
P=Giordano_Nature2020

for SEED in 1 2 3 4 5; do
  SUF=""; [ "$SEED" != "1" ] && SUF="_seed$SEED"
  "$PY" -u benchmarks/fit_problem.py --problem $P --label pyantigen_amici_lbfgsb$SUF --spec OPTIMIZATION_Giordano_amici --seed $SEED
  "$PY_PETAB" -u benchmarks/amici_direct.py --problem $P --spec OPTIMIZATION_Giordano --seed $SEED --rtol 1e-10 --atol 1e-14 --retry 1e-9:1e-12,1e-8:1e-11
done
for SEED in 1 2 3 4 5; do
  SUF=""; [ "$SEED" != "1" ] && SUF="_seed$SEED"
  "$PY" -u benchmarks/fit_problem.py --problem $P --label pyantigen_roadrunner_neldermead$SUF --spec OPTIMIZATION_Giordano --seed $SEED --max-evals $NM_EVALS
done
echo "all fits done; compare them (on any platform with the tool's venv):  python benchmarks/compare_fits.py --problem $P"
