# Raimundez_PCB2020: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = -3.5145 (-log L = 623.0025; every sigma declared: 627 of them, median 0.116473). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | no (line search failed) | 752 | 13278 | 17.657 | -9.3702 | -5.8557 | 0.027 / 0.68 | 15 of 121 |
| PyAntiGen / amici / L-BFGS-B | seed 1 | declared | no (budget) | 1334 | 22232 | 16.666 | -9.5841 | -6.0695 | 0.016 / 0.67 | 14 of 119 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | no (line search failed) | 548 | 9197 | 16.783 | -9.1627 | -5.6481 | 0.018 / 0.66 | 25 of 121 |
| PyAntiGen / amici / L-BFGS-B | seed 2 | declared | no (budget) | 1329 | 21473 | 16.157 | -9.6217 | -6.1071 | 0.006 / 0.67 | 13 of 119 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); PEtab's objective priors added (AMICI's llh has none); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); PEtab's objective priors added (AMICI's llh has none); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)]
