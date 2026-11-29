# Giordano_Nature2020: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = -3188.7496 (-log L = -2744.6219; 7 noise parameters at ML, median sigma = 3.11371e-05). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PyAntiGen / roadrunner / Nelder-Mead | seed 1 | profiled | no (budget) | 5000 | 29 | 0.006 | -3286.7392 | -97.9895 | 0.158 / 0.92 | 29 of 43 |
| PyAntiGen / amici / L-BFGS-B | seed 1 | profiled | no (budget) | 2454 | 161 | 0.066 | -3855.3422 | -666.5926 | 0.215 / 2.10 | 33 of 43 |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | no (budget) | 2425 | 304 | 0.125 | -3706.3596 | -674.1100 | 0.216 / 1.31 | 31 of 43 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 2 | profiled | no (budget) | 5000 | 29 | 0.006 | -3333.5449 | -144.7952 | 0.186 / 1.52 | 29 of 43 |
| PyAntiGen / amici / L-BFGS-B | seed 2 | profiled | no (budget) | 2609 | 198 | 0.076 | -3591.2869 | -402.5373 | 0.386 / 2.10 | 35 of 43 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | no (budget) | 2469 | 313 | 0.127 | -3692.2222 | -659.9726 | 0.758 / 2.67 | 41 of 43 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 3 | profiled | no (budget) | 5000 | 28 | 0.006 | -3416.6750 | -227.9253 | 0.201 / 0.92 | 33 of 43 |
| PyAntiGen / amici / L-BFGS-B | seed 3 | profiled | no (budget) | 2431 | 156 | 0.064 | -3872.5813 | -683.8317 | 0.277 / 1.40 | 30 of 43 |
| PEtab -> AMICI directly / L-BFGS-B | seed 3 | estimated jointly (PEtab parameters) | no (budget) | 2471 | 301 | 0.122 | -3709.3679 | -677.1183 | 0.186 / 1.32 | 29 of 43 |
| PEtab -> AMICI directly / L-BFGS-B | seed 4 | estimated jointly (PEtab parameters) | yes | 43 | 4 | 0.105 | -2443.4415 | +588.8082 | 1.431 / 2.75 | 42 of 43 |
| PyAntiGen / amici / L-BFGS-B | seed 4 | profiled | yes | 45 | 8 | 0.171 | -2704.3356 | +484.4140 | 0.469 / 2.63 | 36 of 43 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 4 | profiled | no (budget) | 5000 | 31 | 0.006 | -3088.4649 | +100.2847 | 0.306 / 2.73 | 36 of 43 |
| PEtab -> AMICI directly / L-BFGS-B | seed 5 | estimated jointly (PEtab parameters) | yes | 52 | 6 | 0.113 | -2443.6591 | +588.5905 | 0.885 / 2.77 | 43 of 43 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 5 | profiled | no (budget) | 5000 | 30 | 0.006 | -3379.0293 | -190.2797 | 0.187 / 0.87 | 30 of 43 |
| PyAntiGen / amici / L-BFGS-B | seed 5 | profiled | no (budget) | 2542 | 205 | 0.081 | -3671.1359 | -482.3862 | 0.996 / 2.47 | 42 of 43 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-10, atol 1e-14, retry [(1e-09, 1e-12), (1e-08, 1e-11)] **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-10, atol 1e-14, retry [(1e-09, 1e-12), (1e-08, 1e-11)] **direct_amici_lbfgsb_seed3**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-10, atol 1e-14, retry [(1e-09, 1e-12), (1e-08, 1e-11)] **direct_amici_lbfgsb_seed4**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-10, atol 1e-14, retry [(1e-09, 1e-12), (1e-08, 1e-11)] **direct_amici_lbfgsb_seed5**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-10, atol 1e-14, retry [(1e-09, 1e-12), (1e-08, 1e-11)]
