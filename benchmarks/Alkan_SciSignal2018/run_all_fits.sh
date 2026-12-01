#!/bin/bash
# Fit Alkan_SciSignal2018 by every route, then compare them (WSL / Linux with AMICI).
#   PYANTIGEN_DIR  the PyAntiGen checkout (default: a sibling of this repository)
#   PY             Python with AMICI and PyAntiGen's requirements   (default /opt/venv/bin/python)
#   PY_PETAB       the same plus the `petab` package, for the direct route (default /root/venv_petab/bin/python)
# Seed 0 (PEtab's nominal point, clipped into the bounds) and perturbed starts (seeds 1-3) for the AMICI routes (budget MAX_EVALS), Nelder-Mead on seeds 1-3 (budget NM_EVALS: 0.6 s per evaluation on RoadRunner). One evaluation takes 8 s (direct) to 25 s (PyAntiGen's AMICI), so
# the PyAntiGen lanes are meant to run in parallel (SEED_LIST, NM_LIST), but NOT the direct route: it uses every core (3 of them at once took 170 s per call instead of 8 and timed out),
# so run it alone (DIRECT_ONLY=1 SEED_LIST="1 2 3"). Every sigma is declared (a number per
# observable), so Levenberg-Marquardt is a route here. The first AMICI run compiles one model per condition (the drug levels are in the SBML: 73 builds of about 25 s, cached afterwards).
# FIT_TIMEOUT: seconds a single fit may run (default 5400). A fit can hang in one AMICI call (on Borghans_BiophysChem1997 a line-search step on a corner of the parameter box
# took 28 minutes, "Inf value for sxdot"), which no evaluation budget stops.
FIT_TIMEOUT="${FIT_TIMEOUT:-5400}"
SEED_LIST="${SEED_LIST-0 1 2 3}"          # starts of the AMICI routes (0: PEtab's nominal point); run several lanes in parallel with SEED_LIST=0, SEED_LIST=1 ...
NM_LIST="${NM_LIST-1 2 3}"                 # starts of Nelder-Mead (empty: none)
NM_EVALS="${NM_EVALS:-6000}"
MAX_EVALS="${MAX_EVALS:-150}"
LM_EVALS="${LM_EVALS:-400}"                # Levenberg-Marquardt: seed 1 needed more than 150
set -e
HERE="$(cd "$(dirname "$0")/../.." && pwd)"
export PYANTIGEN_DIR="${PYANTIGEN_DIR:-$(dirname "$HERE")/PyAntiGen}"
export PYTHONPATH="$PYANTIGEN_DIR"
export PATH="$(dirname "${PY:-/opt/venv/bin/python}"):$PATH"       # AMICI's own SWIG must come first
PY="${PY:-/opt/venv/bin/python}"
PY_PETAB="${PY_PETAB:-/root/venv_petab/bin/python}"
cd "$HERE"
P=Alkan_SciSignal2018

for SEED in $SEED_LIST; do
  SUF=""; [ "$SEED" != "1" ] && SUF="_seed$SEED"
  [ -z "$DIRECT_ONLY" ] && timeout "$FIT_TIMEOUT" "$PY" -u benchmarks/fit_problem.py --problem $P --label pyantigen_amici_lbfgsb$SUF --spec OPTIMIZATION_Alkan_amici --seed $SEED --max-evals $MAX_EVALS || true
  [ -z "$DIRECT_ONLY" ] && timeout "$FIT_TIMEOUT" "$PY" -u benchmarks/fit_problem.py --problem $P --label pyantigen_amici_lm$SUF     --spec OPTIMIZATION_Alkan_lm    --seed $SEED --max-evals $LM_EVALS || true
  timeout "$FIT_TIMEOUT" "$PY_PETAB" -u benchmarks/amici_direct.py --problem $P --spec OPTIMIZATION_Alkan --seed $SEED --max-evals $MAX_EVALS --rtol 1e-8 --atol 1e-10 --retry 1e-6:1e-8,1e-5:1e-7,1e-4:1e-6 || true
done
for SEED in $NM_LIST; do
  SUF=""; [ "$SEED" != "1" ] && SUF="_seed$SEED"
  timeout "$FIT_TIMEOUT" "$PY" -u benchmarks/fit_problem.py --problem $P --label pyantigen_roadrunner_neldermead$SUF --spec OPTIMIZATION_Alkan --seed $SEED --max-evals $NM_EVALS || true
done
echo "all fits done; compare them (on any platform with the tool's venv):  python benchmarks/compare_fits.py --problem $P"
