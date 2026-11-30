"""Write fit JSONs for PyAntiGen runs that did not return (the engine's RoadRunner post-processing hangs after the deadline) from the engine's own progress snapshots.

    python benchmarks/Chen_MSB2009/recover_fits.py <label> <snapshot stamp> <seed> <spec> <method> <objective> <nfev> <wall_s> <message>
"""
import json
import platform
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
label, stamp, seed, spec, method, objective, nfev, wall, message = sys.argv[1:10]
snap = json.loads((ROOT / 'results' / 'Chen_MSB2009' / f'Chen_MSB2009_Chen_optimization_progress_{stamp}.json').read_text(encoding='utf-8'))
result = {
    'problem': 'Chen_MSB2009', 'label': label, 'route': f'PyAntiGen / amici / {method}', 'spec': spec, 'backend': 'amici', 'method': method, 'sigma': 'declared',
    'exact_derivatives': True, 'observables': 'column', 'derivatives': 'chain rule, exact', 'seed': int(seed),
    'note': 'recovered from the engine\'s progress snapshot (its best point): the process did not return (see README)',
    'params': {k: float(v) for k, v in snap['parameters'].items()}, 'objective': float(objective), 'success': False, 'message': message,
    'nfev': int(nfev), 'nit': None, 'wall_s': float(wall), 'platform': 'Linux-5.15.167.4-microsoft-standard-WSL2-x86_64-with-glibc2.39', 'python': '3.12.3',
}
out = ROOT / 'benchmarks' / 'Chen_MSB2009' / 'fits' / f'{label}.json'
out.write_text(json.dumps(result, indent=1), encoding='utf-8')
print('wrote', out, 'snapshot loss', snap['metadata']['total_loss'], 'n', len(result['params']))
