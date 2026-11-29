# Elowitz_Nature2000: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = -152.7310 (-log L = -63.2028; 1 noise parameter at ML, sigma = 0.0718415). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PEtab -> AMICI directly / L-BFGS-B | seed 0 | estimated jointly (PEtab parameters) | yes | 21 | 3 | 0.157 | -152.7312 | -0.0003 | 0.000 / 0.00 | 0 of 20 |
| PyAntiGen / amici / L-BFGS-B | seed 0 | profiled | yes | 22 | 5 | 0.241 | -152.7312 | -0.0003 | 0.000 / 0.00 | 0 of 20 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 1 | profiled | no (budget) | 3000 | 9 | 0.003 | -151.8858 | +0.8451 | 0.075 / 3.59 | 7 of 20 |
| PyAntiGen / amici / L-BFGS-B | seed 1 | profiled | yes | 155 | 20 | 0.126 | -152.7323 | -0.0014 | 0.031 / 0.28 | 7 of 20 |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | yes | 191 | 30 | 0.156 | -152.7326 | -0.0016 | 0.029 / 0.28 | 8 of 20 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 2 | profiled | no (budget) | 3000 | 10 | 0.003 | -152.6513 | +0.0797 | 0.045 / 3.93 | 8 of 20 |
| PyAntiGen / amici / L-BFGS-B | seed 2 | profiled | yes | 233 | 205 | 0.880 | -152.7241 | +0.0069 | 0.035 / 0.25 | 3 of 20 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | yes | 447 | 215 | 0.480 | -152.7327 | -0.0017 | 0.012 / 0.17 | 2 of 20 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 3 | profiled | no (budget) | 3000 | 9 | 0.003 | -152.7143 | +0.0167 | 0.021 / 1.07 | 5 of 20 |
| PEtab -> AMICI directly / L-BFGS-B | seed 3 | estimated jointly (PEtab parameters) | yes | 139 | 22 | 0.155 | -152.7238 | +0.0071 | 0.038 / 0.27 | 4 of 20 |
| PyAntiGen / amici / L-BFGS-B | seed 3 | profiled | yes | 214 | 25 | 0.117 | -152.7315 | -0.0005 | 0.011 / 0.27 | 3 of 20 |
| PyAntiGen / amici / L-BFGS-B | seed 4 | profiled | yes | 185 | 21 | 0.114 | -152.7266 | +0.0043 | 0.016 / 0.29 | 2 of 20 |
| PEtab -> AMICI directly / L-BFGS-B | seed 4 | estimated jointly (PEtab parameters) | yes | 411 | 63 | 0.153 | -152.7299 | +0.0011 | 0.019 / 0.17 | 3 of 20 |
| PyAntiGen / amici / L-BFGS-B | seed 5 | profiled | yes | 228 | 26 | 0.113 | -152.7297 | +0.0013 | 0.016 / 0.30 | 4 of 20 |
| PEtab -> AMICI directly / L-BFGS-B | seed 5 | estimated jointly (PEtab parameters) | yes | 374 | 57 | 0.153 | -152.7323 | -0.0013 | 0.013 / 0.30 | 4 of 20 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb_seed0**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-10, atol 1e-14, retry [(1e-09, 1e-12), (1e-08, 1e-11)] **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-10, atol 1e-14, retry [(1e-09, 1e-12), (1e-08, 1e-11)] **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-10, atol 1e-14, retry [(1e-09, 1e-12), (1e-08, 1e-11)] **direct_amici_lbfgsb_seed3**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-10, atol 1e-14, retry [(1e-09, 1e-12), (1e-08, 1e-11)] **direct_amici_lbfgsb_seed4**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-10, atol 1e-14, retry [(1e-09, 1e-12), (1e-08, 1e-11)] **direct_amici_lbfgsb_seed5**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-10, atol 1e-14, retry [(1e-09, 1e-12), (1e-08, 1e-11)]
