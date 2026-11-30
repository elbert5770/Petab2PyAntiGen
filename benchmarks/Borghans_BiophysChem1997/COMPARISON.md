# Borghans_BiophysChem1997: the fitting routes compared

Every route starts from the same perturbed point (seed 1: each parameter x 10**U(-0.3, 0.3), inside its bounds; a route listed with another seed starts from that seed's point, the same for every route with that seed) and fits the problem's parameters on a log10 scale. Each fitted parameter vector is then **re-scored with one objective, PEtab's own** (SBML + tables, RoadRunner, each noise parameter at its ML value), so the routes are compared on the same footing.

PEtab's published parameters score NLL = -253.7070 (-log L = -83.4290; 1 noise parameter at ML, sigma = 0.101708). NLL is in the engine's convention, `(n/2) ln(SSE/n)` for each estimated noise group and `n ln(sigma) + SSE/(2 sigma^2)` for a declared sigma; -log L adds N/2 ln 2 pi, and N_est/2 for the points of the estimated groups.

| route | start | sigma | converged | evals | wall s | s/eval | NLL (PEtab reference) | vs PEtab's | median / max shift in decades | > 0.1 decade |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| PEtab -> AMICI directly / L-BFGS-B | seed 0 | estimated jointly (PEtab parameters) | no (line search failed) | 241 | 49 | 0.205 | -281.4064 | -27.6993 | 0.045 / 0.12 | 1 of 19 |
| PyAntiGen / amici / L-BFGS-B | seed 0 | profiled | yes | 704 | 101 | 0.143 | -279.9360 | -26.2290 | 0.035 / 0.11 | 1 of 19 |
| PyAntiGen / amici / L-BFGS-B | seed 1 | profiled | yes | 52 | 5 | 0.094 | -222.7435 | +30.9635 | 0.200 / 1.54 | 14 of 19 |
| PEtab -> AMICI directly / L-BFGS-B | seed 1 | estimated jointly (PEtab parameters) | yes | 382 | 66 | 0.174 | -229.4012 | +24.3058 | 0.313 / 3.43 | 13 of 19 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 1 | profiled | no (budget) | 3000 | 127 | 0.042 | -225.4469 | +28.2601 | 0.235 / 2.32 | 16 of 19 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 2 | profiled | no (budget) | 3000 | 18 | 0.006 | -231.9735 | +21.7336 | 0.121 / 0.41 | 10 of 19 |
| PEtab -> AMICI directly / L-BFGS-B | seed 2 | estimated jointly (PEtab parameters) | no (budget) | 501 | 80 | 0.159 | -225.2462 | +28.4609 | 0.225 / 0.60 | 16 of 19 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 3 | profiled | no (budget) | 3000 | 26 | 0.009 | -229.3682 | +24.3388 | 0.237 / 1.31 | 16 of 19 |
| PyAntiGen / amici / L-BFGS-B | seed 3 | profiled | no (budget) | 743 | 113 | 0.152 | -231.1493 | +22.5577 | 0.395 / 0.95 | 17 of 19 |
| PEtab -> AMICI directly / L-BFGS-B | seed 3 | estimated jointly (PEtab parameters) | yes | 353 | 197 | 0.559 | -228.6570 | +25.0501 | 0.230 / 0.85 | 13 of 19 |
| PyAntiGen / amici / L-BFGS-B | seed 4 | profiled | yes | 27 | 4 | 0.144 | -221.4821 | +32.2249 | 1.247 / 3.15 | 19 of 19 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 4 | profiled | no (budget) | 3000 | 16 | 0.005 | -224.5845 | +29.1225 | 0.789 / 4.20 | 17 of 19 |
| PEtab -> AMICI directly / L-BFGS-B | seed 4 | estimated jointly (PEtab parameters) | no (line search failed) | 189 | 28 | 0.148 | -224.5843 | +29.1227 | 0.702 / 3.87 | 17 of 19 |
| PyAntiGen / roadrunner / Nelder-Mead | seed 5 | profiled | no (budget) | 3000 | 24 | 0.008 | -224.2956 | +29.4114 | 0.183 / 0.91 | 13 of 19 |
| PEtab -> AMICI directly / L-BFGS-B | seed 5 | estimated jointly (PEtab parameters) | yes | 384 | 70 | 0.182 | -226.8643 | +26.8427 | 0.211 / 0.75 | 14 of 19 |
| PyAntiGen / amici / L-BFGS-B | seed 5 | profiled | no (budget) | 679 | 83 | 0.123 | -232.8633 | +20.8437 | 0.162 / 0.83 | 12 of 19 |

Platform / versions: Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39, Python 3.12.3

Notes: **direct_amici_lbfgsb_seed0**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed2**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed3**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed4**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)] **direct_amici_lbfgsb_seed5**: objective = -llh + priors - N/2 ln(2 pi) - N_est/2 (N_est: points of estimated noise parameters); solver rtol 1e-08, atol 1e-10, retry [(1e-06, 1e-08), (1e-05, 1e-07), (0.0001, 1e-06)]
