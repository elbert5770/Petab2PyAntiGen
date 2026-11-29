# Okuonghae_ChaosSolitonsFractals2020: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = 401.0625 (-log L = 531.6048; 2 noise parameters at ML, median sigma = 90.3956). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PyAntiGen / amici / L-BFGS-B | seed 1 | profiled | yes | 303 | 38 | 0.127 | 321.7440 | -79.3184 | 0.316 / 0.91 | 13 of 14 |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | yes | 445 | 39 | 0.087 | 299.8419 | -101.2205 | 0.562 / 2.19 | 14 of 14 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 1 | profiled | yes | 9946 | 45 | 0.004 | 318.3649 | -82.6975 | 0.608 / 6.33 | 14 of 14 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | yes | 13 | 1 | 0.069 | 544.9054 | +143.8430 | 1.276 / 1.74 | 13 of 14 |
| PyAntiGen / amici / L-BFGS-B | seed 2 | profiled | yes | 2 | 2 | 1.050 | 544.9050 | +143.8426 | 3.855 / 4.82 | 13 of 14 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 2 | profiled | yes | 6234 | 26 | 0.004 | 315.5908 | -85.4717 | 0.463 / 9.20 | 12 of 14 |
| PEtab -> AMICI directly / L-BFGS-B | seed 3 | estimated jointly (PEtab parameters) | no (line search failed) | 161 | 12 | 0.078 | 321.9877 | -79.0747 | 0.087 / 0.61 | 7 of 14 |
| PyAntiGen / amici / L-BFGS-B | seed 3 | profiled | yes | 362 | 20 | 0.054 | 300.1010 | -100.9615 | 0.468 / 1.88 | 12 of 14 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 3 | profiled | yes | 8082 | 32 | 0.004 | 321.6461 | -79.4164 | 0.651 / 3.55 | 13 of 14 |
| PEtab -> AMICI directly / L-BFGS-B | seed 4 | estimated jointly (PEtab parameters) | yes | 12 | 1 | 0.075 | 544.9050 | +143.8426 | 3.854 / 4.82 | 14 of 14 |
| PyAntiGen / amici / L-BFGS-B | seed 4 | profiled | yes | 2 | 2 | 1.050 | 544.9050 | +143.8426 | 3.855 / 4.82 | 14 of 14 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 4 | profiled | yes | 12273 | 51 | 0.004 | 318.1560 | -82.9065 | 0.544 / 7.61 | 13 of 14 |
| PEtab -> AMICI directly / L-BFGS-B | seed 5 | estimated jointly (PEtab parameters) | yes | 13 | 1 | 0.077 | 544.9050 | +143.8426 | 3.851 / 4.82 | 13 of 14 |
| PyAntiGen / amici / L-BFGS-B | seed 5 | profiled | yes | 2 | 2 | 0.950 | 544.9050 | +143.8426 | 3.855 / 4.82 | 13 of 14 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 5 | profiled | yes | 6640 | 26 | 0.004 | 313.8875 | -87.1749 | 1.265 / 8.08 | 14 of 14 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed3**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed4**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed5**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)]
