# Bachmann_MSB2011: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = -949.7945 (-log L = -419.1295; 10 noise parameters at ML, median sigma = 0.123519). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PyAntiGen / amici / L-BFGS-B | seed 0 | profiled | yes | 3 | 32 | 10.500 | -949.7945 | -0.0000 | 0.000 / 0.00 | 0 of 103 |
| PEtab -> AMICI directly / L-BFGS-B | seed 0 | estimated jointly (PEtab parameters) | yes | 215 | 316 | 1.468 | -737.2945 | +0.0000 | 0.000 / 0.00 | 0 of 103 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 1 | profiled | no (budget) | 1500 | 197 | 0.132 | -748.8032 | +200.9913 | 0.142 / 0.34 | 67 of 103 |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | yes | 297 | 430 | 1.446 | -737.2922 | +0.0023 | 0.000 / 0.17 | 3 of 103 |
| PyAntiGen / amici / L-BFGS-B | seed 1 | profiled | yes | 238 | 775 | 3.257 | -949.7923 | +0.0022 | 0.000 / 0.16 | 3 of 103 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 2 | profiled | no (budget) | 1500 | 188 | 0.125 | -737.2970 | +212.4975 | 0.134 / 0.62 | 65 of 103 |
| PyAntiGen / amici / L-BFGS-B | seed 2 | profiled | yes | 101 | 341 | 3.372 | -949.7825 | +0.0120 | 0.002 / 0.28 | 3 of 103 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | yes | 396 | 575 | 1.453 | -737.2938 | +0.0007 | 0.000 / 0.25 | 2 of 103 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb_seed0**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); PEtab's objective priors added (AMICI's llh has none); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); PEtab's objective priors added (AMICI's llh has none); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); PEtab's objective priors added (AMICI's llh has none); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)]
