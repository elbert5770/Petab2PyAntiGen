#!/bin/bash
# Fit Raia_CancerResearch2011 by every route, then compare them (WSL / Linux with AMICI).
#   PYANTIGEN_DIR  the PyAntiGen checkout (default: a sibling of this repository)
#   PY             Python with AMICI and PyAntiGen's requirements   (default /opt/venv/bin/python)
#   PY_PETAB       the same plus the `petab` package, for the direct route (default /root/venv_petab/bin/python)
# Three perturbed starts (seeds 1-3) for the AMICI routes, two (seeds 1 and 2) for Nelder-Mead on RoadRunner. All fits of one run at the same time.
# No Levenberg-Marquardt route: the sigma of every point is sd_abs + sd_rel * y with both estimated, so the loss is not a sum of squares (the engine
# refuses it). PEtab has no priors here.
set -e
HERE="$(cd "$(dirname "$0")/../.." && pwd)"
export PYANTIGEN_DIR="${PYANTIGEN_DIR:-$(dirname "$HERE")/PyAntiGen}"
export PYTHONPATH="$PYANTIGEN_DIR"
export PATH="$(dirname "${PY:-/opt/venv/bin/python}"):$PATH"       # AMICI's own SWIG must come first
PY="${PY:-/opt/venv/bin/python}"
PY_PETAB="${PY_PETAB:-/root/venv_petab/bin/python}"
cd "$HERE"
P=Raia_CancerResearch2011

for SEED in 1 2 3; do
  SUF=""; [ "$SEED" != "1" ] && SUF="_seed$SEED"
  "$PY" -u benchmarks/fit_problem.py --problem $P --label pyantigen_amici_lbfgsb$SUF --spec OPTIMIZATION_Raia_amici --seed $SEED &
  [ "$SEED" != "1" ] && sleep 300                   # the direct route compiles into one directory: the first start finishes the import before the others read it
  "$PY_PETAB" -u benchmarks/amici_direct.py --problem $P --spec OPTIMIZATION_Raia --seed $SEED --rtol 1e-8 --atol 1e-10 --retry 1e-6:1e-8,1e-5:1e-7,1e-4:1e-6 &
done
for SEED in 1 2; do
  SUF=""; [ "$SEED" != "1" ] && SUF="_seed$SEED"
  "$PY" -u benchmarks/fit_problem.py --problem $P --label pyantigen_roadrunner_neldermead$SUF --spec OPTIMIZATION_Raia --seed $SEED --max-evals 20000 &
done
wait
echo "all fits done; compare them (on any platform with the tool's venv):  python benchmarks/compare_fits.py --problem $P"
