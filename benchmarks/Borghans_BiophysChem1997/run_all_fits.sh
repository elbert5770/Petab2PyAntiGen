#!/bin/bash
# Fit Borghans_BiophysChem1997 by every route, then compare them (WSL / Linux with AMICI).
#   PYANTIGEN_DIR  the PyAntiGen checkout (default: a sibling of this repository)
#   PY             Python with AMICI and PyAntiGen's requirements   (default /opt/venv/bin/python)
#   PY_PETAB       the same plus the `petab` package, for the direct route (default /root/venv_petab/bin/python)
# Seed 0 (PEtab's nominal point, clipped into the bounds) and five perturbed starts (seeds 1-5) for every route, Nelder-Mead included (budget NM_EVALS, default 3000). The one noise
# parameter is estimated (profiled by the engine), so there is no Levenberg-Marquardt route.
# FIT_TIMEOUT: seconds a single fit may run (default 1800). One L-BFGS-B first step landed on a corner of the parameter box and AMICI spent 28 minutes in one call
# ("Inf value for sxdot"), which no evaluation budget stops; it was killed by hand in the run reported in the README, and `timeout` does that now.
FIT_TIMEOUT="${FIT_TIMEOUT:-1800}"
NM_EVALS="${NM_EVALS:-3000}"
MAX_EVALS="${MAX_EVALS:-500}"
set -e
HERE="$(cd "$(dirname "$0")/../.." && pwd)"
export PYANTIGEN_DIR="${PYANTIGEN_DIR:-$(dirname "$HERE")/PyAntiGen}"
export PYTHONPATH="$PYANTIGEN_DIR"
export PATH="$(dirname "${PY:-/opt/venv/bin/python}"):$PATH"       # AMICI's own SWIG must come first
PY="${PY:-/opt/venv/bin/python}"
PY_PETAB="${PY_PETAB:-/root/venv_petab/bin/python}"
cd "$HERE"
P=Borghans_BiophysChem1997

for SEED in 0 1 2 3 4 5; do
  SUF=""; [ "$SEED" != "1" ] && SUF="_seed$SEED"
  timeout "$FIT_TIMEOUT" "$PY" -u benchmarks/fit_problem.py --problem $P --label pyantigen_amici_lbfgsb$SUF --spec OPTIMIZATION_Borghans_amici --seed $SEED --max-evals $MAX_EVALS || true
  timeout "$FIT_TIMEOUT" "$PY_PETAB" -u benchmarks/amici_direct.py --problem $P --spec OPTIMIZATION_Borghans --seed $SEED --max-evals $MAX_EVALS --rtol 1e-8 --atol 1e-10 --retry 1e-6:1e-8,1e-5:1e-7,1e-4:1e-6 || true
done
for SEED in 1 2 3 4 5; do
  SUF=""; [ "$SEED" != "1" ] && SUF="_seed$SEED"
  timeout "$FIT_TIMEOUT" "$PY" -u benchmarks/fit_problem.py --problem $P --label pyantigen_roadrunner_neldermead$SUF --spec OPTIMIZATION_Borghans --seed $SEED --max-evals $NM_EVALS || true
done
echo "all fits done; compare them (on any platform with the tool's venv):  python benchmarks/compare_fits.py --problem $P"
