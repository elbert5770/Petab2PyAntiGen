# Isensee_JCB2018: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = 3320.2090 (-log L = 3953.8290; the noise is a formula of parameters among the fitted ones (and, in some problems, of the signal), so the NLL is the full per-point Gaussian one: 687 sigmas, median 95.79). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PEtab -> AMICI directly / L-BFGS-B | seed 0 | estimated jointly (PEtab parameters) | yes | 3 | 20 | 6.567 | 3320.2090 | -0.0000 | 0.000 / 0.00 | 0 of 46 |
| PyAntiGen / amici / L-BFGS-B | seed 0 | fitted with the model | yes | 3 | 59 | 19.700 | 3320.2090 | -0.0000 | 0.000 / 0.00 | 0 of 46 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 0 | fitted with the model | no (budget) | 200 | 74 | 0.372 | 3320.2114 | +0.0024 | 0.000 / 0.07 | 0 of 46 |
| PyAntiGen / amici / L-BFGS-B | seed 1 | fitted with the model | no (budget) | 456 | 2634 | 5.775 | 3339.1821 | +18.9731 | 0.073 / 1.58 | 22 of 46 |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | no (budget) | 401 | 2787 | 6.951 | 3351.7380 | +31.5290 | 0.182 / 1.87 | 32 of 46 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb_seed0**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); PEtab's objective priors added (AMICI's llh has none); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); PEtab's objective priors added (AMICI's llh has none); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)]
