# Laske_PLOSComputBiol2019: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = -34.8548 (-log L = 285.8302; 5 noise parameters at ML, median sigma = 0.347902). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PyAntiGen / amici / L-BFGS-B | seed 0 | fitted with the model | yes | 109 | 36 | 0.331 | -23.6310 | -9.7762 | 0.032 / 0.20 | 1 of 8 |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | no (line search failed) | 2 | 0 | 0.200 | 49.7718 | +63.6266 | 0.155 / 0.27 | 5 of 8 |
| PyAntiGen / amici / L-BFGS-B | seed 1 | fitted with the model | yes | 118 | 36 | 0.308 | -23.6310 | -9.7762 | 0.032 / 0.20 | 1 of 8 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 1 | fitted with the model | yes | 3671 | 85 | 0.023 | -14.1774 | -0.3226 | 0.043 / 0.28 | 2 of 8 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | yes | 107 | 31 | 0.292 | -23.6310 | -9.7762 | 0.032 / 0.20 | 1 of 8 |
| PyAntiGen / amici / L-BFGS-B | seed 2 | fitted with the model | yes | 98 | 32 | 0.328 | -23.6310 | -9.7762 | 0.032 / 0.20 | 1 of 8 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 2 | fitted with the model | yes | 4933 | 112 | 0.023 | -11.7857 | +2.0692 | 0.034 / 0.28 | 2 of 8 |
| PyAntiGen / amici / L-BFGS-B | seed 3 | fitted with the model | yes | 112 | 50 | 0.446 | -23.6310 | -9.7762 | 0.032 / 0.20 | 1 of 8 |
| PEtab -> AMICI directly / L-BFGS-B | seed 3 | estimated jointly (PEtab parameters) | yes | 98 | 74 | 0.753 | -23.6310 | -9.7762 | 0.032 / 0.20 | 1 of 8 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 3 | fitted with the model | yes | 5917 | 136 | 0.023 | -16.8904 | -3.0356 | 0.040 / 0.30 | 2 of 8 |
| PyAntiGen / amici / L-BFGS-B | seed 4 | fitted with the model | yes | 99 | 31 | 0.311 | -23.6310 | -9.7762 | 0.032 / 0.20 | 1 of 8 |
| PEtab -> AMICI directly / L-BFGS-B | seed 4 | estimated jointly (PEtab parameters) | yes | 116 | 32 | 0.272 | -23.6310 | -9.7762 | 0.032 / 0.20 | 1 of 8 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 4 | fitted with the model | yes | 4703 | 110 | 0.023 | -11.2896 | +2.5653 | 0.179 / 0.71 | 4 of 8 |
| PEtab -> AMICI directly / L-BFGS-B | seed 5 | estimated jointly (PEtab parameters) | no (line search failed) | 2 | 0 | 0.200 | 403.1934 | +417.0482 | 0.156 / 0.27 | 5 of 8 |
| PyAntiGen / amici / L-BFGS-B | seed 5 | fitted with the model | yes | 117 | 36 | 0.312 | -23.6310 | -9.7762 | 0.032 / 0.20 | 1 of 8 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 5 | fitted with the model | yes | 3049 | 72 | 0.024 | 10.0142 | +23.8690 | 0.199 / 0.71 | 4 of 8 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed3**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed4**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed5**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)]
