# Fiedler_BMCSystBiol2016: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = -124.7474 (-log L = -58.5839; the noise is a formula of parameters among the fitted ones (and, in some problems, of the signal), so the NLL is the full per-point Gaussian one: 72 sigmas, median 0.1786). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PEtab -> AMICI directly / L-BFGS-B | seed 0 | estimated jointly (PEtab parameters) | yes | 30 | 4 | 0.117 | -124.7475 | -0.0000 | 0.000 / 0.00 | 0 of 22 |
| PyAntiGen / amici / L-BFGS-B | seed 0 | fitted with the model | yes | 20 | 8 | 0.390 | -124.7475 | -0.0000 | 0.000 / 0.00 | 0 of 22 |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | yes | 158 | 19 | 0.120 | -124.7442 | +0.0032 | 0.006 / 0.13 | 8 of 22 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 1 | fitted with the model | no (budget) | 3000 | 20 | 0.007 | -123.9947 | +0.7527 | 0.182 / 0.73 | 18 of 22 |
| PyAntiGen / amici / L-BFGS-B | seed 1 | fitted with the model | yes | 187 | 64 | 0.340 | -124.7453 | +0.0022 | 0.013 / 0.12 | 2 of 22 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | yes | 162 | 20 | 0.121 | -124.7472 | +0.0003 | 0.000 / 0.15 | 2 of 22 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 2 | fitted with the model | no (budget) | 3000 | 21 | 0.007 | -124.3197 | +0.4277 | 0.063 / 0.43 | 10 of 22 |
| PyAntiGen / amici / L-BFGS-B | seed 2 | fitted with the model | yes | 160 | 30 | 0.189 | -124.7472 | +0.0003 | 0.001 / 0.15 | 2 of 22 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 3 | fitted with the model | no (budget) | 3000 | 20 | 0.007 | -124.2854 | +0.4620 | 0.088 / 0.73 | 10 of 22 |
| PEtab -> AMICI directly / L-BFGS-B | seed 3 | estimated jointly (PEtab parameters) | yes | 201 | 24 | 0.119 | -124.7473 | +0.0002 | 0.001 / 0.36 | 2 of 22 |
| PyAntiGen / amici / L-BFGS-B | seed 3 | fitted with the model | yes | 228 | 41 | 0.179 | -124.7473 | +0.0002 | 0.000 / 0.36 | 2 of 22 |
| PEtab -> AMICI directly / L-BFGS-B | seed 4 | estimated jointly (PEtab parameters) | yes | 205 | 20 | 0.097 | -94.3803 | +30.3672 | 0.478 / 2.82 | 17 of 22 |
| PyAntiGen / amici / L-BFGS-B | seed 4 | fitted with the model | yes | 214 | 34 | 0.160 | -94.3990 | +30.3484 | 0.387 / 2.82 | 17 of 22 |
| PEtab -> AMICI directly / L-BFGS-B | seed 5 | estimated jointly (PEtab parameters) | yes | 331 | 38 | 0.114 | -124.7461 | +0.0014 | 0.001 / 0.48 | 4 of 22 |
| PyAntiGen / amici / L-BFGS-B | seed 5 | fitted with the model | yes | 297 | 89 | 0.300 | -124.7437 | +0.0037 | 0.007 / 0.47 | 4 of 22 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb_seed0**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-10, atol 1e-14, retry [(1e-09, 1e-12), (1e-08, 1e-11)] **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-10, atol 1e-14, retry [(1e-09, 1e-12), (1e-08, 1e-11)] **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-10, atol 1e-14, retry [(1e-09, 1e-12), (1e-08, 1e-11)] **direct_amici_lbfgsb_seed3**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-10, atol 1e-14, retry [(1e-09, 1e-12), (1e-08, 1e-11)] **direct_amici_lbfgsb_seed4**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-10, atol 1e-14, retry [(1e-09, 1e-12), (1e-08, 1e-11)] **direct_amici_lbfgsb_seed5**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-10, atol 1e-14, retry [(1e-09, 1e-12), (1e-08, 1e-11)]
