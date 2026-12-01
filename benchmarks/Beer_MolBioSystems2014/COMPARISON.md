# Beer_MolBioSystems2014: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = -97121.5547 (-log L = -58622.9145; 2 noise parameters at ML, median sigma = 0.0291811). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PyAntiGen / amici / L-BFGS-B | seed 0 | profiled | no (budget) | 223 | 1571 | 7.045 | -97303.1618 | -181.6071 | 0.006 / 1.37 | 7 of 70 |
| PEtab -> AMICI directly / L-BFGS-B | seed 0 | estimated jointly (PEtab parameters) | no (budget) | 201 | 3150 | 15.672 | -83735.1470 | -179.5922 | 0.005 / 1.24 | 8 of 70 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 1 | profiled | no (budget) | 300 | 18 | 0.061 | -44295.2294 | +52826.3254 | 0.149 / 0.34 | 46 of 70 |
| PyAntiGen / amici / L-BFGS-B | seed 1 | profiled | no (budget) | 297 | 1567 | 5.276 | -97284.2617 | -162.7069 | 0.013 / 1.47 | 21 of 70 |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | no (budget) | 201 | 3115 | 15.500 | -83650.4239 | -94.8691 | 0.010 / 0.48 | 17 of 70 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 2 | profiled | no (budget) | 300 | 17 | 0.057 | -46826.4815 | +50295.0732 | 0.120 / 0.29 | 40 of 70 |
| PyAntiGen / amici / L-BFGS-B | seed 2 | profiled | no (budget) | 236 | 1644 | 6.964 | -97215.1286 | -93.5738 | 0.009 / 0.62 | 13 of 70 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | no (budget) | 201 | 3058 | 15.213 | -83632.9504 | -77.3956 | 0.002 / 0.52 | 15 of 70 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb_seed0**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)]
