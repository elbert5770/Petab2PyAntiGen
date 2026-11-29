#!/bin/bash
# Fit Lang_PLOSComputBiol2024 by every route, then compare them (WSL / Linux with AMICI).
#   PYANTIGEN_DIR  the PyAntiGen checkout (default: a sibling of this repository)
#   PY             Python with AMICI and PyAntiGen's requirements   (default /opt/venv/bin/python)
#   PY_PETAB       the same plus the `petab` package, for the direct route (default /root/venv_petab/bin/python)
#   MAX_EVALS      evaluation budget of the AMICI routes (default 100: a forward-sensitivity gradient of 294 parameters through the cell cycle's sharp switches takes ~30 s)
#   NM_EVALS       evaluation budget of Nelder-Mead on RoadRunner (default 3000: 0.3 s per evaluation)
# Start 0 is PEtab's nominal point (clipped into its bounds), start 1 a perturbed one (10^U(-0.3, 0.3) on every parameter). No Levenberg-Marquardt route: the 17
# noise parameters are estimated, so the loss is not a sum of squares (the engine refuses it).
set -e
HERE="$(cd "$(dirname "$0")/../.." && pwd)"
export PYANTIGEN_DIR="${PYANTIGEN_DIR:-$(dirname "$HERE")/PyAntiGen}"
export PYTHONPATH="$PYANTIGEN_DIR"
export PATH="$(dirname "${PY:-/opt/venv/bin/python}"):$PATH"       # AMICI's own SWIG must come first
PY="${PY:-/opt/venv/bin/python}"
PY_PETAB="${PY_PETAB:-/root/venv_petab/bin/python}"
MAX_EVALS="${MAX_EVALS:-100}"
NM_EVALS="${NM_EVALS:-3000}"
cd "$HERE"
P=Lang_PLOSComputBiol2024

for SEED in 0 1; do
  SUF="_seed$SEED"
  "$PY" -u benchmarks/fit_problem.py --problem $P --label pyantigen_amici_lbfgsb$SUF --spec OPTIMIZATION_Lang_amici --seed $SEED --max-evals $MAX_EVALS
  "$PY_PETAB" -u benchmarks/amici_direct.py --problem $P --spec OPTIMIZATION_Lang --seed $SEED --rtol 1e-8 --atol 1e-10 --fsa-rtol 1e-4 --fsa-atol 1e-6 --retry 1e-6:1e-8,1e-5:1e-7,1e-4:1e-6 --max-evals $MAX_EVALS || true
done
"$PY" -u benchmarks/fit_problem.py --problem $P --label pyantigen_roadrunner_neldermead_seed0 --spec OPTIMIZATION_Lang --seed 0 --max-evals $NM_EVALS
echo "all fits done; compare them (on any platform with the tool's venv):  python benchmarks/compare_fits.py --problem $P"
