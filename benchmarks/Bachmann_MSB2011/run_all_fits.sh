#!/bin/bash
# Fit Bachmann_MSB2011 by every route, then compare them (WSL / Linux with AMICI).
#   PYANTIGEN_DIR  the PyAntiGen checkout (default: a sibling of this repository)
#   PY             Python with AMICI and PyAntiGen's requirements   (default /opt/venv/bin/python)
#   PY_PETAB       the same plus the `petab` package, for the direct route (default /root/venv_petab/bin/python)
# Seed 0 (PEtab's nominal point, clipped into the bounds) and two perturbed starts (seeds 1 and 2; SEEDS="0 1 2 3 4 5" for more) for the AMICI routes, Nelder-Mead from the perturbed ones (NM_SEEDS, budget NM_EVALS,
# default 1500). Ten of PEtab's twelve noise parameters are estimated and profiled by the engine, so there is no Levenberg-Marquardt route. 103 fitted parameters, 36 conditions, 541 points: one gradient
# of PyAntiGen's L-BFGS-B costs about 3.5 to 5 s and one call of the direct route 1.6 s (MAX_EVALS, default 600), so every fit is a budget, not a convergence.
# FIT_TIMEOUT: seconds a single fit may run (default 7200). A fit can hang in one AMICI call (on Borghans_BiophysChem1997 a line-search step on a corner of the parameter box
# took 28 minutes, "Inf value for sxdot"), which no evaluation budget stops.
FIT_TIMEOUT="${FIT_TIMEOUT:-7200}"
NM_EVALS="${NM_EVALS:-1500}"
MAX_EVALS="${MAX_EVALS:-600}"
set -e
HERE="$(cd "$(dirname "$0")/../.." && pwd)"
export PYANTIGEN_DIR="${PYANTIGEN_DIR:-$(dirname "$HERE")/PyAntiGen}"
export PYTHONPATH="$PYANTIGEN_DIR"
export PATH="$(dirname "${PY:-/opt/venv/bin/python}"):$PATH"       # AMICI's own SWIG must come first
PY="${PY:-/opt/venv/bin/python}"
PY_PETAB="${PY_PETAB:-/root/venv_petab/bin/python}"
cd "$HERE"
P=Bachmann_MSB2011

for SEED in ${SEEDS:-0 1 2}; do
  SUF=""; [ "$SEED" != "1" ] && SUF="_seed$SEED"
  timeout "$FIT_TIMEOUT" "$PY" -u benchmarks/fit_problem.py --problem $P --label pyantigen_amici_lbfgsb$SUF --spec OPTIMIZATION_Bachmann_amici --seed $SEED --max-evals $MAX_EVALS || true
  timeout "$FIT_TIMEOUT" "$PY_PETAB" -u benchmarks/amici_direct.py --problem $P --spec OPTIMIZATION_Bachmann --seed $SEED --max-evals $MAX_EVALS --rtol 1e-8 --atol 1e-10 --retry 1e-6:1e-8,1e-5:1e-7,1e-4:1e-6 || true
done
for SEED in ${NM_SEEDS:-1 2}; do
  SUF=""; [ "$SEED" != "1" ] && SUF="_seed$SEED"
  timeout "$FIT_TIMEOUT" "$PY" -u benchmarks/fit_problem.py --problem $P --label pyantigen_roadrunner_neldermead$SUF --spec OPTIMIZATION_Bachmann --seed $SEED --max-evals $NM_EVALS || true
done
echo "all fits done; compare them (on any platform with the tool's venv):  python benchmarks/compare_fits.py --problem $P"
