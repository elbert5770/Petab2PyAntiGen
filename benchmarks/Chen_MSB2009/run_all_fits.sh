#!/bin/bash
# Fit Chen_MSB2009 by every route, in parallel, then compare them (WSL / Linux with AMICI).
#   PYANTIGEN_DIR  the PyAntiGen checkout (default: a sibling of this repository)
#   PY             Python with AMICI and PyAntiGen's requirements   (default /opt/venv/bin/python)
#   PY_PETAB       the same plus the `petab` package, for the direct route (default /root/venv_petab/bin/python)
#   WALL           wall-time budget of each PyAntiGen fit (PROFILE_WALL_TIME, default 4h)
#   WALL_S         wall-time budget of the direct route in seconds (default 14400; the best point so far is its result)
#   MAX_EVALS      evaluation budget of the direct route (default 110: about 4 h at 2.2 minutes an evaluation)
#   SEEDS          starts (default "0 1 2": PEtab's nominal point and two perturbed ones, each parameter x 10**U(-0.3, 0.3))
# One gradient of the 500-state, 155-parameter model costs ~130 s on one core, so a fit is a budget, not a convergence: the routes are run side by side (one process each, ~1 GB) and every
# PyAntiGen fit is stopped by the engine's wall-time deadline ("deadline reached": the best point so far is the result). RoadRunner cannot cross the ligand step (see README), so there is no
# Nelder-Mead route.
set -e
HERE="$(cd "$(dirname "$0")/../.." && pwd)"
export PYANTIGEN_DIR="${PYANTIGEN_DIR:-$(dirname "$HERE")/PyAntiGen}"
export PYTHONPATH="$PYANTIGEN_DIR"
export PATH="$(dirname "${PY:-/opt/venv/bin/python}"):$PATH"       # AMICI's own SWIG must come first
PY="${PY:-/opt/venv/bin/python}"
PY_PETAB="${PY_PETAB:-/root/venv_petab/bin/python}"
WALL="${WALL:-4h}"
MAX_EVALS="${MAX_EVALS:-110}"
SEEDS="${SEEDS:-0 1 2}"
cd "$HERE"
P=Chen_MSB2009
mkdir -p benchmarks/$P/logs

for SEED in $SEEDS; do
  SUF=""; [ "$SEED" != "1" ] && SUF="_seed$SEED"
  PROFILE_WALL_TIME="$WALL" "$PY" -u benchmarks/fit_problem.py --problem $P --label pyantigen_amici_lm$SUF --spec OPTIMIZATION_Chen_lm --seed $SEED > benchmarks/$P/logs/pyantigen_amici_lm$SUF.log 2>&1 || true &
  sleep 20
  PROFILE_WALL_TIME="$WALL" "$PY" -u benchmarks/fit_problem.py --problem $P --label pyantigen_amici_lbfgsb$SUF --spec OPTIMIZATION_Chen_amici --seed $SEED --max-evals $MAX_EVALS > benchmarks/$P/logs/pyantigen_amici_lbfgsb$SUF.log 2>&1 || true &
  sleep 20
  AMICI_OUT="$HOME/amici_direct/${P}_seed$SEED" "$PY_PETAB" -u benchmarks/amici_direct.py --problem $P --spec OPTIMIZATION_Chen --seed $SEED --max-evals $MAX_EVALS --wall "${WALL_S:-14400}" --klu --rtol 1e-8 --atol 1e-12 --retry 1e-6:1e-9,1e-5:1e-8,1e-4:1e-7 > benchmarks/$P/logs/direct_amici_lbfgsb$SUF.log 2>&1 || true &
  sleep 20
done
wait
echo "all fits done; compare them (on any platform with the tool's venv):  python benchmarks/compare_fits.py --problem $P"
