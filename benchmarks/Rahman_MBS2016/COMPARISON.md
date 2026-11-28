# Rahman_MBS2016: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = 0.0179 (-log L = 21.1535; every sigma declared: 23 of them, median 1). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PyAntiGen / amici / LM (chain rule, exact) | seed 1 | declared | yes | 35 | 2 | 0.071 | 0.0179 | -0.0000 | 0.003 / 0.87 | 2 of 9 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 1 | declared | yes | 931 | 4 | 0.005 | 0.0257 | +0.0078 | 0.213 / 0.35 | 7 of 9 |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | yes | 297 | 15 | 0.051 | 0.0198 | +0.0019 | 1.370 / 3.13 | 7 of 9 |
| PyAntiGen / amici / L-BFGS-B | seed 1 | declared | yes | 311 | 33 | 0.105 | 0.0200 | +0.0021 | 1.385 / 2.84 | 7 of 9 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | yes | 50 | 3 | 0.054 | 0.0179 | +0.0000 | 0.004 / 0.27 | 2 of 9 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 2 | declared | yes | 50 | 3 | 0.054 | 0.0179 | -0.0000 | 0.003 / 0.87 | 2 of 9 |
| PyAntiGen / amici / L-BFGS-B | seed 2 | declared | yes | 53 | 3 | 0.060 | 0.0179 | +0.0000 | 0.004 / 0.27 | 2 of 9 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 2 | declared | yes | 748 | 4 | 0.005 | 0.0184 | +0.0005 | 0.031 / 0.25 | 2 of 9 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 3 | declared | yes | 37 | 2 | 0.065 | 0.0179 | -0.0000 | 0.003 / 0.87 | 1 of 9 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 3 | declared | yes | 744 | 4 | 0.005 | 0.0298 | +0.0119 | 0.135 / 0.25 | 5 of 9 |
| PyAntiGen / amici / L-BFGS-B | seed 3 | declared | yes | 157 | 6 | 0.041 | 0.0179 | -0.0000 | 0.012 / 0.20 | 1 of 9 |
| PEtab -> AMICI directly / L-BFGS-B | seed 3 | estimated jointly (PEtab parameters) | yes | 145 | 8 | 0.052 | 0.0179 | -0.0000 | 0.013 / 0.20 | 1 of 9 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 4 | declared | yes | 64 | 3 | 0.045 | 0.0179 | -0.0000 | 0.003 / 0.87 | 2 of 9 |
| PEtab -> AMICI directly / L-BFGS-B | seed 4 | estimated jointly (PEtab parameters) | yes | 62 | 3 | 0.048 | 0.0179 | -0.0000 | 0.002 / 0.20 | 2 of 9 |
| PyAntiGen / amici / L-BFGS-B | seed 4 | declared | yes | 47 | 3 | 0.064 | 0.0179 | -0.0000 | 0.002 / 0.20 | 2 of 9 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 5 | declared | yes | 44 | 3 | 0.059 | 0.0180 | +0.0001 | 0.190 / 0.88 | 5 of 9 |
| PEtab -> AMICI directly / L-BFGS-B | seed 5 | estimated jointly (PEtab parameters) | yes | 54 | 3 | 0.050 | 1.1066 | +1.0887 | 2.401 / 4.00 | 9 of 9 |
| PyAntiGen / amici / L-BFGS-B | seed 5 | declared | yes | 54 | 3 | 0.057 | 1.1066 | +1.0887 | 2.401 / 4.00 | 9 of 9 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed3**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed4**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed5**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)]
