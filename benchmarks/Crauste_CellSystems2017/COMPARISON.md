# Crauste_CellSystems2017: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = 171.6663 (-log L = 190.9640; every sigma declared: 21 of them, median 3048). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PEtab -> AMICI directly / L-BFGS-B | seed 0 | estimated jointly (PEtab parameters) | yes | 8 | 0 | 0.050 | 171.6663 | -0.0000 | 0.000 / 0.00 | 0 of 12 |
| PyAntiGen / amici / L-BFGS-B | seed 0 | declared | yes | 6 | 4 | 0.650 | 171.6663 | -0.0000 | 0.000 / 0.00 | 0 of 12 |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | yes | 1 | 0 | 0.500 | reference solver fails (engine: 9999999980.7) | | 0.099 / 0.28 | 6 of 12 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | yes | 62 | 8 | 0.137 | 181.1969 | +9.5306 | 0.059 / 0.31 | 5 of 12 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 2 | declared | yes | 2588 | 70 | 0.027 | 171.6970 | +0.0307 | 0.023 / 0.15 | 2 of 12 |
| PyAntiGen / amici / L-BFGS-B | seed 2 | declared | yes | 44 | 206 | 4.680 | 181.9747 | +10.3084 | 0.058 / 0.32 | 5 of 12 |
| PEtab -> AMICI directly / L-BFGS-B | seed 3 | estimated jointly (PEtab parameters) | yes | 1 | 0 | 0.500 | reference solver fails (engine: 9999999980.7) | | 0.057 / 0.25 | 5 of 12 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 4 | declared | no (budget) | 3000 | 14 | 0.005 | 172.0566 | +0.3903 | 0.071 / 4.13 | 5 of 12 |
| PEtab -> AMICI directly / L-BFGS-B | seed 4 | estimated jointly (PEtab parameters) | yes | 329 | 17 | 0.052 | 171.9266 | +0.2603 | 0.068 / 0.59 | 3 of 12 |
| PyAntiGen / amici / L-BFGS-B | seed 4 | declared | yes | 319 | 204 | 0.641 | 171.9196 | +0.2533 | 0.063 / 0.51 | 3 of 12 |
| PEtab -> AMICI directly / L-BFGS-B | seed 5 | estimated jointly (PEtab parameters) | yes | 213 | 14 | 0.068 | 171.7402 | +0.0740 | 0.021 / 0.17 | 3 of 12 |
| PyAntiGen / amici / L-BFGS-B | seed 5 | declared | yes | 151 | 121 | 0.803 | 171.8778 | +0.2116 | 0.051 / 0.35 | 3 of 12 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 5 | declared | no (budget) | 3000 | 184 | 0.061 | 171.9242 | +0.2579 | 0.066 / 0.57 | 3 of 12 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb_seed0**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-10, atol 1e-14, retry [(1e-09, 1e-12), (1e-08, 1e-11)] **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-10, atol 1e-14, retry [(1e-09, 1e-12), (1e-08, 1e-11)] **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-10, atol 1e-14, retry [(1e-09, 1e-12), (1e-08, 1e-11)] **direct_amici_lbfgsb_seed3**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-10, atol 1e-14, retry [(1e-09, 1e-12), (1e-08, 1e-11)] **direct_amici_lbfgsb_seed4**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-10, atol 1e-14, retry [(1e-09, 1e-12), (1e-08, 1e-11)] **direct_amici_lbfgsb_seed5**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-10, atol 1e-14, retry [(1e-09, 1e-12), (1e-08, 1e-11)]
