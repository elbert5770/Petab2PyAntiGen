# Raia_CancerResearch2011: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = 157.7074 (-log L = 346.0898; the noise depends on the signal (an absolute and a relative part, say) with its parameters among the fitted ones, so the NLL is the full per-point Gaussian one: 205 sigmas, median 0.62). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | yes | 256 | 76 | 0.295 | 156.9275 | -0.7799 | 0.004 / 0.09 | 0 of 39 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 1 | fitted with the model | no (budget) | 20000 | 193 | 0.010 | 167.3876 | +9.6802 | 0.079 / 0.79 | 17 of 39 |
| PyAntiGen / amici / L-BFGS-B | seed 1 | fitted with the model | yes | 259 | 259 | 1.001 | 156.9274 | -0.7799 | 0.005 / 0.09 | 0 of 39 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | yes | 238 | 70 | 0.292 | 156.9327 | -0.7747 | 0.020 / 0.30 | 5 of 39 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 2 | fitted with the model | no (budget) | 20000 | 198 | 0.010 | 169.3687 | +11.6613 | 0.105 / 2.28 | 21 of 39 |
| PyAntiGen / amici / L-BFGS-B | seed 2 | fitted with the model | yes | 459 | 261 | 0.569 | 156.9275 | -0.7799 | 0.017 / 0.22 | 4 of 39 |
| PEtab -> AMICI directly / L-BFGS-B | seed 3 | estimated jointly (PEtab parameters) | yes | 266 | 76 | 0.285 | 156.9279 | -0.7795 | 0.020 / 0.18 | 6 of 39 |
| PyAntiGen / amici / L-BFGS-B | seed 3 | fitted with the model | yes | 337 | 197 | 0.584 | 156.9276 | -0.7798 | 0.017 / 0.18 | 6 of 39 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed3**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)]
