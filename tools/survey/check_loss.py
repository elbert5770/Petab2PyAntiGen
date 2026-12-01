"""Two checks of PyAntiGen's block objective (pyantigen.engine.Optimize), on synthetic results.
A: do noise_formula / sigma_method="relative" change the objective every fit uses (collect_loss_blocks -> concentrated_nll)?
B: does noise_column (per-point sigma) give the per-point Gaussian NLL, or the RMS-sigma one?"""
import numpy as np, pandas as pd
from pyantigen.engine import Optimize as O

rng = np.random.default_rng(0)
t = np.linspace(0, 10, 21)
y_model = 10.0 + 5.0 * t                      # the simulated observable, grows 10x over the window
sigma_true = 0.05 * y_model                   # proportional noise, 5 %
y_data = y_model + rng.normal(0, sigma_true)
res_arr = np.zeros(len(t), dtype=[("time", float), ("y", float), ("sig", float)])
res_arr["time"], res_arr["y"], res_arr["sig"] = t, y_model, 0.5   # "sig": a model variable, constant 0.5
df = pd.DataFrame({"time": t, "y": y_data, "sd": sigma_true})
item = {"results": res_arr, "data": df}
r = y_data - y_model
n = len(t)

def run(obs_extra):
    cfg = {"observables": [{"observed_variable": "y", "data_column": "y", "time_column": "time", **obs_extra}]}
    blocks = {}
    legacy = O.loss_function_evaluated({"sig": 0.5}, {"sim": item}, [], loss_config=cfg, blocks=blocks, block_key="sim")
    return legacy, blocks, O.concentrated_nll(blocks)

print("=== A: does a noise model change the objective the fits use? ===")
base = run({})
cases = {
  "default (profiled sigma)":              {},
  'noise_formula="sig" (scalar parameter)':  {"noise_formula": "sig"},
  'sigma_method="relative", 0.05':         {"sigma_method": "relative", "sigma_value": 0.05},
  'sigma_method="fixed", 0.5':             {"sigma_method": "fixed", "sigma_value": 0.5},
}
print(f"{'config':40s} {'legacy contrib':>15s} {'block [sse,n,known]':>40s} {'concentrated_nll':>17s}")
for name, extra in cases.items():
    try:
        legacy, blocks, nll = run(extra)
    except ValueError as e:        # since the guard in Optimize._reject_unsupported_noise; before it these ran and equalled the default
        print(f"{name:40s} refused: {str(e)[:100]}...")
        continue
    (k, v), = blocks.items()
    print(f"{name:40s} {legacy:15.6f} {str([round(v[0],3), v[1], v[2]]):>40s} {nll:17.6f}")
print("proportional-noise NLL a PEtab-style sigma = 0.05*y_model would give:",
      round(float(np.sum(np.log(0.05 * y_model) + 0.5 * (r / (0.05 * y_model)) ** 2)), 6), "(minus n/2 ln 2pi)")

print("\n=== B: noise_column with a different sigma on every point ===")
legacy, blocks, nll_engine = run({"noise_column": "sd"})
(k, v), = blocks.items()
sd = df["sd"].values
rms = float(np.sqrt(np.mean(sd ** 2)))
nll_true = float(np.sum(np.log(sd) + 0.5 * (r / sd) ** 2))        # per-point Gaussian NLL, constant n/2 ln 2pi dropped
nll_rms = float(n * np.log(rms) + 0.5 * np.sum(r ** 2) / rms ** 2)
print(f"sigma_i range {sd.min():.3f} .. {sd.max():.3f}  (ratio {sd.max()/sd.min():.1f}),  RMS {rms:.4f}")
print(f"block sigma the engine holds: {v[2]:.6f}   (RMS = {rms:.6f})")
print(f"engine concentrated_nll        : {nll_engine:.6f}")
print(f"per-point Gaussian NLL (PEtab) : {nll_true:.6f}")
print(f"single-RMS-sigma NLL           : {nll_rms:.6f}")
# what the LM residual vector would be (Analytic_gradient._residual_pass: sink / one scalar sigma per block)
sink = []
O._RESIDUAL_SINK = sink
blocks2 = {}
O.loss_function_evaluated({}, {"sim": item}, [], loss_config={"observables": [{"observed_variable": "y", "data_column": "y", "time_column": "time", "noise_column": "sd"}]},
                          blocks=blocks2, block_key="sim")
O._RESIDUAL_SINK = None
r_lm = sink[0][1] / list(blocks2.values())[0][2]
r_ok = r / sd
print(f"LM residuals: engine 0.5*r.r = {0.5*np.sum(r_lm**2):.4f}   per-point 0.5*sum((r/sd)^2) = {0.5*np.sum(r_ok**2):.4f}")
print(f"largest relative error in an LM residual: {np.max(np.abs(r_lm - r_ok) / np.maximum(np.abs(r_ok), 1e-12)):.2f}")

print("\n=== B2: the weight_column workaround (weights 1/sd^2, sigma declared 1) ===")
df["w"] = 1.0 / sd ** 2
legacy, blocks, nll_w = run({"weight_column": "w", "sigma_method": "fixed", "sigma_value": 1.0})
(k, v), = blocks.items()
print(f"block [sse, n_eff] = [{v[0]:.4f}, {v[1]:.2f}]  sse should be sum((r/sd)^2) = {np.sum(r_ok**2):.4f}")
print(f"engine concentrated_nll {nll_w:.6f};  0.5*sse = {0.5*v[0]:.6f};  difference to PEtab NLL {nll_true - nll_w:.6f}  vs sum(ln sd) = {np.sum(np.log(sd)):.6f}")
