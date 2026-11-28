# Perelson_Science1996: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = -32.3167 (-log L = 223.5151; 1 noise parameter at ML, sigma = 0.132683). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | yes | 18 | 1 | 0.033 | -33.5510 | -1.2343 | 0.029 / 0.04 | 0 of 2 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 1 | profiled | yes | 102 | 2 | 0.016 | -33.5510 | -1.2343 | 0.029 / 0.04 | 0 of 2 |
| PyAntiGen / amici / L-BFGS-B | seed 1 | profiled | yes | 12 | 23 | 1.900 | -33.5510 | -1.2343 | 0.029 / 0.04 | 0 of 2 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | no (line search failed) | 2 | 0 | 0.050 | -24.9130 | +7.4037 | 0.132 / 0.14 | 2 of 2 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 2 | profiled | yes | 61 | 1 | 0.018 | -33.5510 | -1.2343 | 0.029 / 0.04 | 0 of 2 |
| PyAntiGen / amici / L-BFGS-B | seed 2 | profiled | yes | 12 | 2 | 0.158 | -33.5510 | -1.2343 | 0.029 / 0.04 | 0 of 2 |
| PEtab -> AMICI directly / L-BFGS-B | seed 3 | estimated jointly (PEtab parameters) | no (line search failed) | 2 | 0 | 0.050 | -18.4608 | +13.8559 | 0.203 / 0.25 | 2 of 2 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 3 | profiled | yes | 71 | 1 | 0.018 | -33.5510 | -1.2343 | 0.029 / 0.04 | 0 of 2 |
| PyAntiGen / amici / L-BFGS-B | seed 3 | profiled | yes | 11 | 2 | 0.173 | -33.5510 | -1.2343 | 0.029 / 0.04 | 0 of 2 |
| PEtab -> AMICI directly / L-BFGS-B | seed 4 | estimated jointly (PEtab parameters) | yes | 25 | 1 | 0.036 | -33.5510 | -1.2343 | 0.029 / 0.04 | 0 of 2 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 4 | profiled | yes | 67 | 1 | 0.018 | -33.5510 | -1.2343 | 0.029 / 0.04 | 0 of 2 |
| PyAntiGen / amici / L-BFGS-B | seed 4 | profiled | yes | 19 | 2 | 0.095 | -33.5510 | -1.2343 | 0.029 / 0.04 | 0 of 2 |
| PEtab -> AMICI directly / L-BFGS-B | seed 5 | estimated jointly (PEtab parameters) | yes | 19 | 1 | 0.037 | -33.5510 | -1.2343 | 0.029 / 0.04 | 0 of 2 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 5 | profiled | yes | 77 | 1 | 0.018 | -33.5510 | -1.2343 | 0.029 / 0.04 | 0 of 2 |
| PyAntiGen / amici / L-BFGS-B | seed 5 | profiled | yes | 18 | 2 | 0.111 | -33.5510 | -1.2343 | 0.029 / 0.04 | 0 of 2 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed3**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed4**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed5**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)]
