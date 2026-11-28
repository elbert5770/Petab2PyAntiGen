# Oliveira_NatCommun2021: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = 9623286.0987 (-log L = 9623396.3713; every sigma declared: 2 of them, median 1). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PyAntiGen / amici / LM (chain rule, exact) | seed 2 | declared | yes | 103 | 6 | 0.060 | 7794.6730 | -9615491.4257 | 0.113 / 4.80 | 5 of 10 |
| PyAntiGen / amici / L-BFGS-B | seed 2 | declared | yes | 496 | 26 | 0.053 | 7794.9438 | -9615491.1549 | 0.063 / 0.94 | 4 of 10 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 2 | declared | yes | 8563 | 37 | 0.004 | 16077.1742 | -9607208.9245 | 0.118 / 2.48 | 5 of 10 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | yes | 452 | 44 | 0.098 | 7794.7574 | -9615491.3412 | 0.058 / 0.89 | 5 of 12 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 3 | declared | yes | 190 | 10 | 0.051 | 7794.6730 | -9615491.4257 | 0.113 / 4.80 | 5 of 10 |
| PyAntiGen / amici / L-BFGS-B | seed 3 | declared | yes | 203 | 12 | 0.060 | 7798.9019 | -9615487.1968 | 0.043 / 0.52 | 4 of 10 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 3 | declared | yes | 8585 | 36 | 0.004 | 7869.5793 | -9615416.5193 | 0.335 / 1.66 | 7 of 10 |
| PEtab -> AMICI directly / L-BFGS-B | seed 3 | estimated jointly (PEtab parameters) | yes | 556 | 54 | 0.096 | 7795.2894 | -9615490.8092 | 0.177 / 0.88 | 8 of 12 |
| PyAntiGen / amici / L-BFGS-B | seed 5 | declared | yes | 93 | 6 | 0.065 | 4584068.5349 | -5039217.5638 | 2.896 / 7.68 | 7 of 10 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 5 | declared | yes | 139 | 7 | 0.053 | 7794.6730 | -9615491.4257 | 0.113 / 4.80 | 5 of 10 |
| PEtab -> AMICI directly / L-BFGS-B | seed 5 | estimated jointly (PEtab parameters) | yes | 90 | 8 | 0.088 | 4584068.5348 | -5039217.5638 | 1.209 / 7.68 | 7 of 12 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 5 | declared | yes | 3618 | 16 | 0.004 | 14115.5413 | -9609170.5574 | 0.149 / 0.84 | 6 of 10 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 6 | declared | yes | 57 | 4 | 0.074 | 7794.6730 | -9615491.4257 | 0.113 / 4.80 | 5 of 10 |
| PyAntiGen / amici / L-BFGS-B | seed 6 | declared | yes | 189 | 11 | 0.058 | 7800.0828 | -9615486.0159 | 0.087 / 0.52 | 4 of 10 |
| PEtab -> AMICI directly / L-BFGS-B | seed 6 | estimated jointly (PEtab parameters) | yes | 129 | 13 | 0.098 | 7802.0739 | -9615484.0248 | 0.021 / 0.52 | 4 of 12 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 6 | declared | yes | 14125 | 59 | 0.004 | 7810.7101 | -9615475.3885 | 0.098 / 1.15 | 5 of 10 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 7 | declared | yes | 45 | 4 | 0.082 | 7794.6730 | -9615491.4257 | 0.113 / 4.80 | 5 of 10 |
| PyAntiGen / amici / L-BFGS-B | seed 7 | declared | yes | 60 | 4 | 0.075 | 4584068.4660 | -5039217.6326 | 2.611 / 7.99 | 7 of 10 |
| PEtab -> AMICI directly / L-BFGS-B | seed 7 | estimated jointly (PEtab parameters) | yes | 61 | 6 | 0.090 | 4584068.4563 | -5039217.6423 | 1.209 / 7.98 | 7 of 12 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 7 | declared | yes | 7407 | 31 | 0.004 | 8282.0096 | -9615004.0891 | 0.229 / 3.98 | 7 of 10 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed3**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed5**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed6**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed7**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)]
