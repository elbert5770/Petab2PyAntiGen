# Fujita_SciSignal2010: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = -185.4109 (-log L = -53.0838; every sigma declared: 144 of them, median 0.015). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PyAntiGen / amici / LM (chain rule, exact) | seed 0 | declared | yes | 79 | 15 | 0.187 | -185.5038 | -0.0929 | 0.004 / 0.21 | 2 of 19 |
| PEtab -> AMICI directly / L-BFGS-B | seed 0 | estimated jointly (PEtab parameters) | no (line search failed) | 347 | 69 | 0.198 | -185.5562 | -0.1453 | 0.005 / 0.42 | 4 of 19 |
| PyAntiGen / amici / L-BFGS-B | seed 0 | declared | no (line search failed) | 59 | 136 | 2.305 | -185.4152 | -0.0042 | 0.000 / 0.00 | 0 of 19 |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | yes | 14 | 2 | 0.121 | 9856.9238 | +10042.3347 | 9.574 / 15.51 | 19 of 19 |
| PyAntiGen / amici / L-BFGS-B | seed 1 | declared | yes | 14 | 6 | 0.414 | 9856.9238 | +10042.3347 | 9.574 / 15.51 | 19 of 19 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 1 | declared | yes | 92 | 13 | 0.138 | -185.3870 | +0.0239 | 0.399 / 5.11 | 12 of 19 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 1 | declared | yes | 3144 | 29 | 0.009 | -184.6327 | +0.7782 | 0.060 / 0.43 | 7 of 19 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 2 | declared | yes | 80 | 12 | 0.144 | -185.3725 | +0.0384 | 0.331 / 5.43 | 12 of 19 |
| PyAntiGen / amici / L-BFGS-B | seed 2 | declared | no (line search failed) | 249 | 38 | 0.155 | -185.4430 | -0.0321 | 0.074 / 0.25 | 8 of 19 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 2 | declared | yes | 4345 | 40 | 0.009 | -185.5244 | -0.1135 | 0.143 / 1.38 | 10 of 19 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | no (line search failed) | 416 | 80 | 0.192 | -185.5502 | -0.1393 | 0.080 / 0.48 | 9 of 19 |
| PyAntiGen / amici / L-BFGS-B | seed 3 | declared | no (line search failed) | 115 | 20 | 0.176 | -185.4040 | +0.0070 | 0.019 / 0.11 | 2 of 19 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 3 | declared | yes | 200 | 21 | 0.103 | -185.3525 | +0.0585 | 0.250 / 4.59 | 12 of 19 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 3 | declared | yes | 6012 | 53 | 0.009 | -185.3334 | +0.0775 | 0.045 / 0.87 | 8 of 19 |
| PEtab -> AMICI directly / L-BFGS-B | seed 3 | estimated jointly (PEtab parameters) | no (line search failed) | 370 | 74 | 0.200 | -185.5562 | -0.1453 | 0.023 / 0.42 | 3 of 19 |
| PEtab -> AMICI directly / L-BFGS-B | seed 4 | estimated jointly (PEtab parameters) | yes | 2 | 0 | 0.200 | 9879.1696 | +10064.5805 | 7.637 / 15.57 | 19 of 19 |
| PyAntiGen / amici / L-BFGS-B | seed 4 | declared | yes | 2 | 5 | 2.650 | 9879.1696 | +10064.5805 | 7.637 / 15.57 | 19 of 19 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 4 | declared | yes | 74 | 12 | 0.164 | -185.3917 | +0.0192 | 0.425 / 4.62 | 12 of 19 |
| PyAntiGen / amici / L-BFGS-B | seed 5 | declared | yes | 3 | 5 | 1.800 | 2686.9049 | +2872.3158 | 0.159 / 0.30 | 12 of 19 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 5 | declared | yes | 146 | 18 | 0.122 | -198.9081 | -13.4972 | 0.693 / 12.79 | 14 of 19 |
| PEtab -> AMICI directly / L-BFGS-B | seed 5 | estimated jointly (PEtab parameters) | no (line search failed) | 429 | 87 | 0.204 | -185.5533 | -0.1424 | 0.056 / 0.43 | 6 of 19 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb_seed0**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed3**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed4**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed5**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)]
