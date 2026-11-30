# Boehm_JProteomeRes2014: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = 70.1129 (-log L = 138.2220; 3 noise parameters at ML, median sigma = 3.85205). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PEtab -> AMICI directly / L-BFGS-B | seed 0 | estimated jointly (PEtab parameters) | yes | 37 | 2 | 0.041 | 94.1129 | -0.0000 | 0.000 / 0.00 | 0 of 6 |
| PyAntiGen / amici / L-BFGS-B | seed 0 | profiled | yes | 9 | 26 | 2.856 | 70.1129 | -0.0000 | 0.000 / 0.00 | 0 of 6 |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | no (line search failed) | 71 | 3 | 0.044 | 94.1129 | -0.0000 | 0.000 / 0.11 | 1 of 6 |
| PyAntiGen / amici / L-BFGS-B | seed 1 | profiled | yes | 28 | 4 | 0.132 | 70.1129 | -0.0000 | 0.000 / 0.11 | 1 of 6 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 1 | profiled | yes | 549 | 5 | 0.009 | 70.1129 | -0.0000 | 0.000 / 0.12 | 1 of 6 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | yes | 62 | 3 | 0.045 | 94.1129 | -0.0000 | 0.000 / 0.01 | 0 of 6 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 2 | profiled | yes | 309 | 4 | 0.012 | 70.1129 | -0.0000 | 0.000 / 0.20 | 1 of 6 |
| PyAntiGen / amici / L-BFGS-B | seed 2 | profiled | yes | 29 | 4 | 0.131 | 70.1129 | -0.0000 | 0.000 / 0.01 | 0 of 6 |
| PEtab -> AMICI directly / L-BFGS-B | seed 3 | estimated jointly (PEtab parameters) | no (line search failed) | 66 | 3 | 0.042 | 94.1129 | -0.0000 | 0.000 / 0.24 | 1 of 6 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 3 | profiled | yes | 238 | 3 | 0.013 | 70.1129 | -0.0000 | 0.000 / 0.11 | 1 of 6 |
| PyAntiGen / amici / L-BFGS-B | seed 3 | profiled | yes | 20 | 4 | 0.185 | 70.1129 | -0.0000 | 0.000 / 0.24 | 1 of 6 |
| PEtab -> AMICI directly / L-BFGS-B | seed 4 | estimated jointly (PEtab parameters) | yes | 43 | 2 | 0.044 | 94.1129 | -0.0000 | 0.000 / 0.01 | 0 of 6 |
| PyAntiGen / amici / L-BFGS-B | seed 4 | profiled | yes | 22 | 4 | 0.168 | 70.1129 | -0.0000 | 0.000 / 0.01 | 0 of 6 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 4 | profiled | yes | 1042 | 7 | 0.007 | 70.1129 | -0.0000 | 0.000 / 0.00 | 0 of 6 |
| PEtab -> AMICI directly / L-BFGS-B | seed 5 | estimated jointly (PEtab parameters) | yes | 49 | 2 | 0.047 | 94.1129 | -0.0000 | 0.000 / 0.27 | 1 of 6 |
| PyAntiGen / amici / L-BFGS-B | seed 5 | profiled | yes | 44 | 4 | 0.089 | 70.1129 | -0.0000 | 0.000 / 0.27 | 1 of 6 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 5 | profiled | yes | 1107 | 7 | 0.007 | 70.1129 | -0.0000 | 0.000 / 0.01 | 0 of 6 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb_seed0**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed3**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed4**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed5**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)]
