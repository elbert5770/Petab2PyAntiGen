# Lang_PLOSComputBiol2024: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = -11559.3660 (-log L = -2826.1701; the noise depends on the signal (an absolute and a relative part, say) with its parameters among the fitted ones, so the NLL is the full per-point Gaussian one: 9600 sigmas, median 0.09928). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PyAntiGen / roadrunner / Nelder-Mead | seed 0 | fitted with the model | no (budget) | 3000 | 1176 | 0.392 | -12066.1432 | -506.7771 | 0.000 / 0.00 | 0 of 161 |
| PyAntiGen / amici / L-BFGS-B | seed 0 | fitted with the model | yes | 3796 | 4059 | 1.069 | -17781.1376 | -6221.7716 | 0.000 / 0.00 | 0 of 161 |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | yes | 72 | 1567 | 21.769 | 14988.8283 | +26548.1943 | 0.832 / 6.96 | 136 of 161 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); PEtab's objective priors added (AMICI's llh has none); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)]
