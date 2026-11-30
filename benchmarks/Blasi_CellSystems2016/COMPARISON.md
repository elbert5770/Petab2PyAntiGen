# Blasi_CellSystems2016: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = -346.1308 (-log L = -1090.5611; 1 noise parameter at ML, sigma = 0.25321). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PEtab -> AMICI directly / L-BFGS-B | seed 0 | estimated jointly (PEtab parameters) | yes | 9 | 0 | 0.044 | -346.1315 | -0.0007 | 0.000 / 0.00 | 0 of 8 |
| PyAntiGen / amici / L-BFGS-B | seed 0 | profiled | yes | 11 | 26 | 2.382 | -346.1315 | -0.0007 | 0.000 / 0.00 | 0 of 8 |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | yes | 21 | 1 | 0.052 | -346.1315 | -0.0007 | 0.000 / 0.00 | 0 of 8 |
| PyAntiGen / amici / L-BFGS-B | seed 1 | profiled | yes | 29 | 5 | 0.162 | -346.1315 | -0.0007 | 0.000 / 0.00 | 0 of 8 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 1 | profiled | yes | 928 | 6 | 0.007 | -346.1315 | -0.0007 | 0.000 / 0.00 | 0 of 8 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | yes | 26 | 1 | 0.046 | -346.1315 | -0.0007 | 0.000 / 0.00 | 0 of 8 |
| PyAntiGen / amici / L-BFGS-B | seed 2 | profiled | yes | 20 | 4 | 0.225 | -346.1315 | -0.0007 | 0.000 / 0.00 | 0 of 8 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 2 | profiled | yes | 1680 | 9 | 0.005 | -346.1315 | -0.0007 | 0.000 / 0.00 | 0 of 8 |
| PEtab -> AMICI directly / L-BFGS-B | seed 3 | estimated jointly (PEtab parameters) | yes | 27 | 1 | 0.048 | -346.1315 | -0.0007 | 0.000 / 0.00 | 0 of 8 |
| PyAntiGen / amici / L-BFGS-B | seed 3 | profiled | yes | 24 | 5 | 0.192 | -346.1315 | -0.0007 | 0.000 / 0.00 | 0 of 8 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 3 | profiled | yes | 1460 | 8 | 0.006 | -346.1315 | -0.0007 | 0.000 / 0.00 | 0 of 8 |
| PEtab -> AMICI directly / L-BFGS-B | seed 4 | estimated jointly (PEtab parameters) | yes | 27 | 1 | 0.048 | -346.1315 | -0.0007 | 0.000 / 0.00 | 0 of 8 |
| PyAntiGen / amici / L-BFGS-B | seed 4 | profiled | yes | 22 | 5 | 0.214 | -346.1315 | -0.0007 | 0.000 / 0.00 | 0 of 8 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 4 | profiled | yes | 1329 | 8 | 0.006 | -346.1315 | -0.0007 | 0.000 / 0.00 | 0 of 8 |
| PEtab -> AMICI directly / L-BFGS-B | seed 5 | estimated jointly (PEtab parameters) | yes | 29 | 1 | 0.048 | -346.1315 | -0.0007 | 0.000 / 0.00 | 0 of 8 |
| PyAntiGen / amici / L-BFGS-B | seed 5 | profiled | yes | 22 | 5 | 0.218 | -346.1315 | -0.0007 | 0.000 / 0.00 | 0 of 8 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 5 | profiled | yes | 738 | 6 | 0.007 | -346.1315 | -0.0007 | 0.000 / 0.00 | 0 of 8 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb_seed0**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed3**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed4**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed5**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)]
