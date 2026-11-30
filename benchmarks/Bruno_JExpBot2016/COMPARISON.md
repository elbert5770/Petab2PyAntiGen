# Bruno_JExpBot2016: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = -117.4464 (-log L = -46.6882; every sigma declared: 77 of them, median 0.161073). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PEtab -> AMICI directly / L-BFGS-B | seed 0 | estimated jointly (PEtab parameters) | no (line search failed) | 31 | 3 | 0.110 | -117.4464 | -0.0000 | 0.000 / 0.00 | 0 of 13 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 0 | declared | yes | 1 | 5 | 5.100 | -117.4464 | -0.0000 | 0.000 / 0.00 | 0 of 13 |
| PyAntiGen / amici / L-BFGS-B | seed 0 | declared | yes | 3 | 115 | 38.300 | -117.4464 | +0.0000 | 0.000 / 0.00 | 0 of 13 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 1 | declared | yes | 7 | 5 | 0.757 | -117.4464 | +0.0000 | 0.000 / 0.00 | 0 of 13 |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | yes | 54 | 6 | 0.111 | -117.4464 | +0.0000 | 0.000 / 0.00 | 0 of 13 |
| PyAntiGen / amici / L-BFGS-B | seed 1 | declared | yes | 41 | 8 | 0.193 | -117.4464 | +0.0000 | 0.000 / 0.00 | 0 of 13 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 1 | declared | yes | 3000 | 19 | 0.006 | -117.4464 | +0.0000 | 0.000 / 0.00 | 0 of 13 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 2 | declared | yes | 7 | 5 | 0.771 | -117.4464 | +0.0000 | 0.000 / 0.00 | 0 of 13 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | no (line search failed) | 68 | 8 | 0.112 | -117.4464 | +0.0000 | 0.000 / 0.00 | 0 of 13 |
| PyAntiGen / amici / L-BFGS-B | seed 2 | declared | yes | 40 | 8 | 0.198 | -117.4464 | +0.0000 | 0.000 / 0.00 | 0 of 13 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 2 | declared | yes | 3851 | 24 | 0.006 | -117.4464 | +0.0000 | 0.000 / 0.00 | 0 of 13 |
| PEtab -> AMICI directly / L-BFGS-B | seed 3 | estimated jointly (PEtab parameters) | yes | 48 | 5 | 0.113 | -117.4464 | +0.0000 | 0.000 / 0.00 | 0 of 13 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 3 | declared | yes | 7 | 5 | 0.771 | -117.4464 | +0.0000 | 0.000 / 0.00 | 0 of 13 |
| PyAntiGen / amici / L-BFGS-B | seed 3 | declared | yes | 38 | 7 | 0.192 | -117.4464 | +0.0000 | 0.000 / 0.00 | 0 of 13 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 3 | declared | yes | 2659 | 17 | 0.006 | -104.4990 | +12.9475 | 0.005 / 0.44 | 2 of 13 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 4 | declared | yes | 8 | 5 | 0.662 | -117.4464 | +0.0000 | 0.000 / 0.00 | 0 of 13 |
| PEtab -> AMICI directly / L-BFGS-B | seed 4 | estimated jointly (PEtab parameters) | no (line search failed) | 67 | 7 | 0.109 | -117.4464 | +0.0000 | 0.000 / 0.00 | 0 of 13 |
| PyAntiGen / amici / L-BFGS-B | seed 4 | declared | yes | 40 | 8 | 0.195 | -117.4464 | +0.0000 | 0.000 / 0.00 | 0 of 13 |
| PEtab -> AMICI directly / L-BFGS-B | seed 5 | estimated jointly (PEtab parameters) | yes | 36 | 4 | 0.117 | -117.4464 | +0.0000 | 0.000 / 0.00 | 0 of 13 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 5 | declared | yes | 7 | 5 | 0.757 | -117.4464 | +0.0000 | 0.000 / 0.00 | 0 of 13 |
| PyAntiGen / amici / L-BFGS-B | seed 5 | declared | yes | 33 | 7 | 0.218 | -117.4464 | +0.0000 | 0.000 / 0.00 | 0 of 13 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb_seed0**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed3**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed4**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed5**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)]
