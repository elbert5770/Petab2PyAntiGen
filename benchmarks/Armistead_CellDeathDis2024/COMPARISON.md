# Armistead_CellDeathDis2024: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = -355.2146 (-log L = -301.9162; the noise is a formula of parameters among the fitted ones (and, in some problems, of the signal), so the NLL is the full per-point Gaussian one: 58 sigmas, median 7.006e-05). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PEtab -> AMICI directly / L-BFGS-B | seed 0 | estimated jointly (PEtab parameters) | yes | 13 | 0 | 0.031 | -355.2146 | -0.0000 | 0.000 / 0.00 | 0 of 12 |
| PyAntiGen / amici / L-BFGS-B | seed 0 | fitted with the model | yes | 3 | 4 | 1.433 | -355.2146 | -0.0000 | 0.000 / 0.00 | 0 of 12 |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | yes | 70 | 3 | 0.037 | -355.2146 | +0.0000 | 0.000 / 0.00 | 0 of 12 |
| PyAntiGen / amici / L-BFGS-B | seed 1 | fitted with the model | yes | 34 | 5 | 0.135 | -355.0797 | +0.1350 | 0.004 / 0.25 | 1 of 12 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 1 | fitted with the model | no (budget) | 3000 | 14 | 0.005 | -354.9999 | +0.2147 | 0.009 / 0.06 | 0 of 12 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | yes | 112 | 4 | 0.034 | -353.3171 | +1.8975 | 0.023 / 2.48 | 3 of 12 |
| PyAntiGen / amici / L-BFGS-B | seed 2 | fitted with the model | yes | 117 | 6 | 0.051 | -353.3171 | +1.8976 | 0.023 / 2.48 | 3 of 12 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 2 | fitted with the model | no (budget) | 3000 | 13 | 0.004 | -355.1962 | +0.0184 | 0.004 / 0.23 | 1 of 12 |
| PEtab -> AMICI directly / L-BFGS-B | seed 3 | estimated jointly (PEtab parameters) | yes | 118 | 4 | 0.035 | -353.3172 | +1.8974 | 0.013 / 2.48 | 2 of 12 |
| PyAntiGen / amici / L-BFGS-B | seed 3 | fitted with the model | yes | 115 | 6 | 0.050 | -353.3172 | +1.8974 | 0.013 / 2.48 | 2 of 12 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 3 | fitted with the model | no (budget) | 3000 | 13 | 0.004 | -355.1869 | +0.0278 | 0.001 / 0.10 | 1 of 12 |
| PEtab -> AMICI directly / L-BFGS-B | seed 4 | estimated jointly (PEtab parameters) | yes | 138 | 5 | 0.033 | -350.1238 | +5.0908 | 0.156 / 2.48 | 6 of 12 |
| PyAntiGen / amici / L-BFGS-B | seed 4 | fitted with the model | yes | 258 | 8 | 0.032 | -354.7555 | +0.4591 | 0.010 / 2.47 | 2 of 12 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 4 | fitted with the model | no (budget) | 3000 | 14 | 0.005 | -355.0925 | +0.1221 | 0.012 / 2.21 | 3 of 12 |
| PEtab -> AMICI directly / L-BFGS-B | seed 5 | estimated jointly (PEtab parameters) | yes | 103 | 4 | 0.034 | -355.2146 | +0.0000 | 0.000 / 0.00 | 0 of 12 |
| PyAntiGen / amici / L-BFGS-B | seed 5 | fitted with the model | yes | 14 | 4 | 0.286 | -273.3412 | +81.8735 | 0.073 / 0.28 | 5 of 12 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 5 | fitted with the model | no (budget) | 3000 | 13 | 0.004 | -355.2146 | +0.0000 | 0.000 / 0.00 | 0 of 12 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb_seed0**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed3**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed4**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed5**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)]
