# SalazarCavazos_MBoC2020: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = 350.6467 (-log L = 367.1876; every sigma declared: 18 of them, median 0.68). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | yes | 78 | 18 | 0.227 | 350.3207 | -0.3260 | 0.125 / 0.34 | 4 of 6 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 1 | declared | yes | 32 | 18 | 0.572 | 350.3207 | -0.3260 | 0.127 / 0.34 | 4 of 6 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 1 | declared | yes | 221 | 19 | 0.087 | 350.4056 | -0.2411 | 0.163 / 0.34 | 4 of 6 |
| PyAntiGen / amici / L-BFGS-B | seed 1 | declared | yes | 58 | 29 | 0.500 | 350.3207 | -0.3260 | 0.125 / 0.34 | 4 of 6 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 2 | declared | yes | 32 | 18 | 0.553 | 350.3207 | -0.3260 | 0.127 / 0.34 | 4 of 6 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | no (line search failed) | 113 | 24 | 0.216 | 350.3207 | -0.3260 | 0.126 / 0.34 | 4 of 6 |
| PyAntiGen / amici / L-BFGS-B | seed 2 | declared | yes | 65 | 29 | 0.448 | 350.3207 | -0.3260 | 0.125 / 0.34 | 4 of 6 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 2 | declared | yes | 841 | 51 | 0.061 | 350.3616 | -0.2851 | 0.131 / 0.34 | 4 of 6 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 3 | declared | yes | 27 | 17 | 0.619 | 350.3207 | -0.3260 | 0.123 / 0.34 | 4 of 6 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 3 | declared | yes | 253 | 21 | 0.081 | 350.3279 | -0.3189 | 0.144 / 0.33 | 4 of 6 |
| PEtab -> AMICI directly / L-BFGS-B | seed 3 | estimated jointly (PEtab parameters) | no (line search failed) | 119 | 26 | 0.220 | 350.3207 | -0.3260 | 0.125 / 0.34 | 4 of 6 |
| PyAntiGen / amici / L-BFGS-B | seed 3 | declared | yes | 83 | 35 | 0.420 | 350.3207 | -0.3260 | 0.125 / 0.34 | 4 of 6 |
| PEtab -> AMICI directly / L-BFGS-B | seed 4 | estimated jointly (PEtab parameters) | yes | 37 | 8 | 0.211 | 350.3231 | -0.3236 | 0.159 / 0.34 | 4 of 6 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 4 | declared | yes | 30 | 17 | 0.577 | 350.3207 | -0.3260 | 0.124 / 0.34 | 4 of 6 |
| PyAntiGen / amici / L-BFGS-B | seed 4 | declared | yes | 52 | 26 | 0.498 | 350.3207 | -0.3260 | 0.125 / 0.34 | 4 of 6 |
| PEtab -> AMICI directly / L-BFGS-B | seed 5 | estimated jointly (PEtab parameters) | yes | 52 | 12 | 0.221 | 350.3207 | -0.3260 | 0.125 / 0.34 | 4 of 6 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 5 | declared | yes | 31 | 17 | 0.558 | 350.3207 | -0.3260 | 0.123 / 0.34 | 4 of 6 |
| PyAntiGen / amici / L-BFGS-B | seed 5 | declared | yes | 51 | 26 | 0.506 | 350.3207 | -0.3260 | 0.125 / 0.34 | 4 of 6 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed3**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed4**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed5**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)]
