# Liu_IFACPapersOnLine2025: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = 631.4636 (-log L = 723.3575; the noise depends on the signal (an absolute and a relative part, say) with its parameters among the fitted ones, so the NLL is the full per-point Gaussian one: 100 sigmas, median 353.1). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | yes | 39 | 2 | 0.038 | 631.4637 | +0.0000 | 0.001 / 0.02 | 0 of 9 |
| PyAntiGen / amici / L-BFGS-B | seed 1 | fitted with the model | yes | 39 | 3 | 0.085 | 631.4637 | +0.0000 | 0.001 / 0.02 | 0 of 9 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 1 | fitted with the model | yes | 1012 | 8 | 0.008 | 631.4656 | +0.0019 | 0.010 / 0.15 | 1 of 9 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | yes | 25 | 1 | 0.036 | 631.5031 | +0.0395 | 0.060 / 0.19 | 2 of 9 |
| PyAntiGen / amici / L-BFGS-B | seed 2 | fitted with the model | yes | 61 | 4 | 0.057 | 631.4645 | +0.0009 | 0.008 / 0.12 | 1 of 9 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 2 | fitted with the model | yes | 2363 | 18 | 0.008 | 631.7743 | +0.3107 | 0.024 / 1.57 | 2 of 9 |
| PEtab -> AMICI directly / L-BFGS-B | seed 3 | estimated jointly (PEtab parameters) | yes | 84 | 3 | 0.037 | 631.4637 | +0.0000 | 0.001 / 0.02 | 0 of 9 |
| PyAntiGen / amici / L-BFGS-B | seed 3 | fitted with the model | yes | 87 | 4 | 0.047 | 631.4636 | +0.0000 | 0.000 / 0.02 | 0 of 9 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 3 | fitted with the model | yes | 2826 | 22 | 0.008 | 631.4636 | -0.0000 | 0.000 / 0.02 | 0 of 9 |
| PEtab -> AMICI directly / L-BFGS-B | seed 4 | estimated jointly (PEtab parameters) | yes | 84 | 3 | 0.038 | 631.4636 | +0.0000 | 0.000 / 0.06 | 0 of 9 |
| PyAntiGen / amici / L-BFGS-B | seed 4 | fitted with the model | yes | 87 | 4 | 0.047 | 631.4636 | +0.0000 | 0.000 / 0.06 | 0 of 9 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 4 | fitted with the model | yes | 1560 | 12 | 0.008 | 631.6364 | +0.1728 | 0.075 / 5.64 | 1 of 9 |
| PEtab -> AMICI directly / L-BFGS-B | seed 5 | estimated jointly (PEtab parameters) | yes | 38 | 2 | 0.045 | 682.2846 | +50.8210 | 0.525 / 2.94 | 6 of 9 |
| PyAntiGen / amici / L-BFGS-B | seed 5 | fitted with the model | yes | 38 | 3 | 0.084 | 682.2846 | +50.8210 | 0.525 / 2.95 | 6 of 9 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 5 | fitted with the model | yes | 1239 | 10 | 0.008 | 631.4650 | +0.0014 | 0.009 / 0.16 | 1 of 9 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed3**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed4**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed5**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)]
