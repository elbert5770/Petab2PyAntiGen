#!/bin/bash
# Fit Fiedler_BMCSystBiol2016 by every route, then compare them (WSL / Linux with AMICI).
#   PYANTIGEN_DIR  the PyAntiGen checkout (default: a sibling of this repository)
#   PY             Python with AMICI and PyAntiGen's requirements   (default /opt/venv/bin/python)
#   PY_PETAB       the same plus the `petab` package, for the direct route (default /root/venv_petab/bin/python)
#   MAX_EVALS      evaluation budget of the AMICI routes (default 500)
#   NM_EVALS       evaluation budget of Nelder-Mead on RoadRunner (default 3000)
# Start 0 is PEtab's nominal point (clipped into its bounds), starts 1 to 5 perturbed ones (10^U(-0.3, 0.3) on every parameter); Nelder-Mead from starts 1 to 3. No Levenberg-Marquardt route: the
# sigma of each point is a product of two fitted parameters, so the loss is not a sum of squares (the engine refuses it). AMICI at rtol 1e-10 / atol 1e-14: the states are small.
set -e
HERE="$(cd "$(dirname "$0")/../.." && pwd)"
export PYANTIGEN_DIR="${PYANTIGEN_DIR:-$(dirname "$HERE")/PyAntiGen}"
export PYTHONPATH="$PYANTIGEN_DIR"
export PATH="$(dirname "${PY:-/opt/venv/bin/python}"):$PATH"       # AMICI's own SWIG must come first
PY="${PY:-/opt/venv/bin/python}"
PY_PETAB="${PY_PETAB:-/root/venv_petab/bin/python}"
MAX_EVALS="${MAX_EVALS:-500}"
NM_EVALS="${NM_EVALS:-3000}"
cd "$HERE"
P=Fiedler_BMCSystBiol2016

for SEED in 0 1 2 3 4 5; do
  SUF=""; [ "$SEED" != "1" ] && SUF="_seed$SEED"
  "$PY" -u benchmarks/fit_problem.py --problem $P --label pyantigen_amici_lbfgsb$SUF --spec OPTIMIZATION_Fiedler_amici --seed $SEED --max-evals $MAX_EVALS
  "$PY_PETAB" -u benchmarks/amici_direct.py --problem $P --spec OPTIMIZATION_Fiedler --seed $SEED --rtol 1e-10 --atol 1e-14 --retry 1e-9:1e-12,1e-8:1e-11 --max-evals $MAX_EVALS || true
done
for SEED in 1 2 3; do
  SUF=""; [ "$SEED" != "1" ] && SUF="_seed$SEED"
  "$PY" -u benchmarks/fit_problem.py --problem $P --label pyantigen_roadrunner_neldermead$SUF --spec OPTIMIZATION_Fiedler --seed $SEED --max-evals $NM_EVALS
done
echo "all fits done; compare them (on any platform with the tool's venv):  python benchmarks/compare_fits.py --problem $P"
