# Brannmark_JBC2010: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = 80.8748 (-log L = 141.8892; 4 noise parameters at ML, median sigma = 7.76356). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PEtab -> AMICI directly / L-BFGS-B | seed 0 | estimated jointly (PEtab parameters) | yes | 3 | 1 | 0.233 | 102.3748 | -0.0000 | 0.000 / 0.00 | 0 of 18 |
| PyAntiGen / amici / L-BFGS-B | seed 0 | profiled | yes | 13 | 69 | 5.277 | 80.8748 | -0.0000 | 0.000 / 0.00 | 0 of 18 |
| PyAntiGen / amici / L-BFGS-B | seed 1 | profiled | yes | 306 | 61 | 0.200 | 80.8757 | +0.0009 | 0.002 / 0.19 | 2 of 18 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 1 | profiled | yes | 5428 | 80 | 0.015 | 81.0407 | +0.1659 | 0.067 / 2.34 | 7 of 18 |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | yes | 332 | 80 | 0.241 | 102.3762 | +0.0013 | 0.003 / 0.19 | 2 of 18 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | yes | 188 | 45 | 0.238 | 102.3799 | +0.0050 | 0.015 / 0.27 | 3 of 18 |
| PyAntiGen / amici / L-BFGS-B | seed 2 | profiled | yes | 327 | 61 | 0.188 | 80.8754 | +0.0006 | 0.001 / 0.27 | 2 of 18 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 2 | profiled | yes | 5448 | 78 | 0.014 | 81.0231 | +0.1482 | 0.099 / 1.75 | 9 of 18 |
| PEtab -> AMICI directly / L-BFGS-B | seed 3 | estimated jointly (PEtab parameters) | yes | 210 | 48 | 0.229 | 102.3811 | +0.0063 | 0.008 / 0.23 | 2 of 18 |
| PyAntiGen / amici / L-BFGS-B | seed 3 | profiled | yes | 313 | 59 | 0.189 | 80.8784 | +0.0035 | 0.003 / 0.20 | 2 of 18 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 3 | profiled | yes | 7764 | 114 | 0.015 | 81.0344 | +0.1596 | 0.064 / 1.18 | 6 of 18 |
| PyAntiGen / amici / L-BFGS-B | seed 4 | profiled | yes | 248 | 47 | 0.191 | 80.8750 | +0.0002 | 0.001 / 0.20 | 1 of 18 |
| PEtab -> AMICI directly / L-BFGS-B | seed 4 | estimated jointly (PEtab parameters) | yes | 264 | 62 | 0.237 | 102.3755 | +0.0007 | 0.002 / 0.20 | 1 of 18 |
| PyAntiGen / amici / L-BFGS-B | seed 5 | profiled | yes | 156 | 32 | 0.208 | 80.8989 | +0.0241 | 0.029 / 0.27 | 4 of 18 |
| PEtab -> AMICI directly / L-BFGS-B | seed 5 | estimated jointly (PEtab parameters) | yes | 186 | 44 | 0.235 | 102.3950 | +0.0201 | 0.026 / 0.27 | 4 of 18 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb_seed0**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed3**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed4**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed5**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)]
