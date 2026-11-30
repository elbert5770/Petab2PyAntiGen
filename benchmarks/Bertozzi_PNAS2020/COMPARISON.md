# Bertozzi_PNAS2020: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = 127.6476 (-log L = 158.8643; 2 noise parameters at ML, median sigma = 405.142). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PEtab -> AMICI directly / L-BFGS-B | seed 0 | estimated jointly (PEtab parameters) | yes | 3 | 0 | 0.033 | 138.6476 | -0.0000 | 0.000 / 0.00 | 0 of 6 |
| PyAntiGen / amici / L-BFGS-B | seed 0 | profiled | yes | 3 | 26 | 8.667 | 127.6476 | -0.0000 | 0.000 / 0.00 | 0 of 6 |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | yes | 50 | 2 | 0.038 | 138.6483 | +0.0006 | 0.001 / 0.04 | 0 of 6 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 1 | profiled | yes | 317 | 3 | 0.009 | 127.6476 | +0.0000 | 0.000 / 0.01 | 0 of 6 |
| PyAntiGen / amici / L-BFGS-B | seed 1 | profiled | yes | 48 | 4 | 0.081 | 127.6476 | +0.0000 | 0.000 / 0.02 | 0 of 6 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | yes | 33 | 1 | 0.036 | 138.6502 | +0.0026 | 0.113 / 0.22 | 3 of 6 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 2 | profiled | yes | 261 | 3 | 0.010 | 127.6482 | +0.0005 | 0.022 / 0.24 | 2 of 6 |
| PyAntiGen / amici / L-BFGS-B | seed 2 | profiled | yes | 21 | 4 | 0.171 | 127.6500 | +0.0024 | 0.108 / 0.20 | 3 of 6 |
| PEtab -> AMICI directly / L-BFGS-B | seed 3 | estimated jointly (PEtab parameters) | yes | 33 | 1 | 0.036 | 138.6508 | +0.0032 | 0.007 / 0.32 | 2 of 6 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 3 | profiled | yes | 294 | 3 | 0.009 | 127.6485 | +0.0009 | 0.038 / 0.19 | 2 of 6 |
| PyAntiGen / amici / L-BFGS-B | seed 3 | profiled | yes | 22 | 4 | 0.168 | 127.6508 | +0.0032 | 0.007 / 0.31 | 2 of 6 |
| PEtab -> AMICI directly / L-BFGS-B | seed 4 | estimated jointly (PEtab parameters) | yes | 29 | 1 | 0.038 | 138.6510 | +0.0034 | 0.163 / 0.36 | 4 of 6 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 4 | profiled | yes | 308 | 3 | 0.008 | 127.6501 | +0.0025 | 0.077 / 0.21 | 1 of 6 |
| PyAntiGen / amici / L-BFGS-B | seed 4 | profiled | yes | 23 | 4 | 0.157 | 127.6510 | +0.0033 | 0.164 / 0.35 | 4 of 6 |
| PEtab -> AMICI directly / L-BFGS-B | seed 5 | estimated jointly (PEtab parameters) | yes | 33 | 1 | 0.036 | 138.6504 | +0.0028 | 0.019 / 0.25 | 2 of 6 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 5 | profiled | yes | 323 | 3 | 0.008 | 127.6508 | +0.0032 | 0.221 / 0.70 | 4 of 6 |
| PyAntiGen / amici / L-BFGS-B | seed 5 | profiled | yes | 25 | 4 | 0.148 | 127.6502 | +0.0026 | 0.011 / 0.23 | 1 of 6 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb_seed0**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-08, retry [(1e-06, 1e-06), (1e-05, 1e-05), (0.0001, 0.0001)] **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-08, retry [(1e-06, 1e-06), (1e-05, 1e-05), (0.0001, 0.0001)] **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-08, retry [(1e-06, 1e-06), (1e-05, 1e-05), (0.0001, 0.0001)] **direct_amici_lbfgsb_seed3**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-08, retry [(1e-06, 1e-06), (1e-05, 1e-05), (0.0001, 0.0001)] **direct_amici_lbfgsb_seed4**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-08, retry [(1e-06, 1e-06), (1e-05, 1e-05), (0.0001, 0.0001)] **direct_amici_lbfgsb_seed5**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-08, retry [(1e-06, 1e-06), (1e-05, 1e-05), (0.0001, 0.0001)]
