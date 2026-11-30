# Chen_MSB2009: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, AMICI through the PEtab importer: RoadRunner cannot integrate these vectors, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = 130481.4811 (-log L = 130591.7537; every sigma declared: 120 of them, median 1.9). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PyAntiGen / amici / LM (chain rule, exact) | seed 0 | declared | no (budget) | 44 | 14400 | 327.273 | 17953.6437 | -112527.8374 | 0.872 / 6.10 | 138 of 155 |
| PyAntiGen / amici / L-BFGS-B | seed 0 | declared | no (budget) | 18 | 24900 | 1383.333 | 6178.5329 | -124302.9482 | 0.051 / 0.21 | 27 of 155 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 1 | declared | no (budget) | 40 | 14400 | 360.000 | 7425.1840 | -123056.2971 | 0.847 / 3.65 | 143 of 155 |
| PyAntiGen / amici / L-BFGS-B | seed 1 | declared | no (budget) | 17 | 24900 | 1464.706 | 11802.5331 | -118678.9480 | 0.178 / 0.64 | 113 of 155 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | no (budget) | 29 | 5512 | 190.059 | 1351.5154 | -129129.9657 | 0.144 / 0.58 | 102 of 155 |
| PyAntiGen / amici / L-BFGS-B | seed 2 | declared | no (line search failed) | 14 | 13251 | 946.521 | 280864.1196 | +150382.6385 | 0.150 / 0.30 | 103 of 155 |
| PyAntiGen / amici / LM (chain rule, exact) | seed 2 | declared | no (budget) | 42 | 14400 | 342.857 | 6277.7909 | -124203.6902 | 0.862 / 3.84 | 141 of 155 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **pyantigen_amici_lm_seed0**: recovered from the engine's progress snapshot (its best point): the process did not return after the 4 h deadline, stuck in RoadRunner (see README) **pyantigen_amici_lbfgsb_seed0**: recovered from the engine's progress snapshot (its best point): the process did not return after the 4 h deadline, stuck in RoadRunner (see README) **pyantigen_amici_lm**: recovered from the engine's progress snapshot (its best point): the process did not return after the 4 h deadline, stuck in RoadRunner (see README) **pyantigen_amici_lbfgsb**: recovered from the engine's progress snapshot (its best point): the process did not return after the 4 h deadline, stuck in RoadRunner (see README) **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-12, retry [(1e-06, 1e-09), (1e-05, 1e-08), (0.0001, 1e-07)] **pyantigen_amici_lm_seed2**: recovered from the engine's progress snapshot (its best point): the process did not return after the 4 h deadline, stuck in RoadRunner (see README)
