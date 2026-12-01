# Alkan_SciSignal2018: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = -1523.8698 (-log L = 68.6507; every sigma declared: 12 of them, median 0.199526). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PyAntiGen / amici / LM (chain rule, exact) | seed 0 | declared | yes | 2 | 78 | 39.150 | -1523.8698 | -0.0000 | 0.000 / 0.00 | 0 of 44 |
| PyAntiGen / amici / L-BFGS-B | seed 0 | declared | yes | 3 | 88 | 29.300 | -1523.8698 | -0.0000 | 0.000 / 0.00 | 0 of 44 |
| PEtab -> AMICI directly / L-BFGS-B | seed 0 | estimated jointly (PEtab parameters) | no (line search failed) | 35 | 340 | 9.717 | -1523.8698 | -0.0000 | 0.000 / 0.00 | 0 of 44 |
| PyAntiGen / amici / L-BFGS-B | seed 1 | declared | no (budget) | 174 | 881 | 5.061 | -1523.7969 | +0.0729 | 0.002 / 0.34 | 5 of 44 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 1 | declared | yes | 247 | 1481 | 5.998 | -1523.8688 | +0.0010 | 0.000 / 0.04 | 0 of 44 |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | no (budget) | 151 | 1540 | 10.197 | -1523.7949 | +0.0750 | 0.002 / 0.34 | 5 of 44 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 1 | declared | no (budget) | 6000 | 3090 | 0.515 | -1425.3467 | +98.5231 | 0.087 / 1.14 | 21 of 44 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 2 | declared | yes | 133 | 566 | 4.256 | -1523.8679 | +0.0019 | 0.000 / 0.07 | 0 of 44 |
| PyAntiGen / amici / L-BFGS-B | seed 2 | declared | no (budget) | 173 | 882 | 5.098 | -1523.8250 | +0.0448 | 0.002 / 0.15 | 2 of 44 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | no (budget) | 151 | 1281 | 8.481 | -1523.7752 | +0.0946 | 0.002 / 0.15 | 2 of 44 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 2 | declared | no (budget) | 6000 | 3100 | 0.517 | -1489.2621 | +34.6077 | 0.038 / 1.25 | 14 of 44 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 3 | declared | yes | 146 | 650 | 4.455 | -1523.8683 | +0.0016 | 0.000 / 0.06 | 0 of 44 |
| PyAntiGen / amici / L-BFGS-B | seed 3 | declared | no (budget) | 170 | 862 | 5.074 | -1523.6933 | +0.1765 | 0.006 / 0.24 | 4 of 44 |
| PEtab -> AMICI directly / L-BFGS-B | seed 3 | estimated jointly (PEtab parameters) | no (budget) | 151 | 1258 | 8.333 | -1523.6489 | +0.2209 | 0.005 / 0.24 | 4 of 44 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 3 | declared | no (budget) | 6000 | 3098 | 0.516 | -1485.8330 | +38.0368 | 0.048 / 0.62 | 17 of 44 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb_seed0**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed3**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)]
