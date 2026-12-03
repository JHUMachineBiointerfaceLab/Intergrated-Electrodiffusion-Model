from itertools import chain, combinations
from pathlib import Path
import shutil as sh
import json
import multiprocessing as mp

import numpy as np
from scipy.signal import find_peaks
import pandas as pd

from util import *

Nae = 154.0
Nai = 11.4
Ke = 5.6
Ki = 121.7

TC = 37
TK = TC + 273
R = 8.314
F = 96.485

conductance_factor = 2

D = 1 * 1e-4    # 1 um, in the units of cm
d = D
w = 50 * 1e-4   # 50 um
Ai = np.pi * (d/2)**2
Voli = w * Ai

sp = 14.5e-7
Ap = np.pi * (d * sp + sp**2)
Volp = w * Ap

DNa = 1.33e-8 * TC / 25
DK = 1.96e-8 * TC / 25
XNa = (1/conductance_factor) * (R*TK)/(F*F*DNa * 1e6)
XK = (1/conductance_factor) * (R*TK)/(F*F*DK * 1e6)

rhoiNa = XNa / Nai
GiNa = 1 / (rhoiNa * w / Ai)

rhoiK = XK / Ki
GiK = 1 / (rhoiK * w / Ai)

rhopNa = XNa / Nae
GpNa = 1 / (rhopNa * w / Ap)

rhopK = XK / Ke
GpK = 1 / (rhopK * w / Ap)

INITIAL_VALUES = {
    'GiK': GiK,
    'GiNa': GiNa,
    'GpK': GpK,
    'GpNa': GpNa,
    'EmK': (R*TK)/(F) * np.log(Ke / Ki),
    'EmNa': (R*TK)/(F) * np.log(Nae / Nai),
    'EiK': 0,
    'EiNa': 0,
    'EpK': 0,
    'EpNa': 0,
}

# CONDITIONS = [
#     'GiK', 'GiNa',
#     'GpK', 'GpNa',
#     'EmK', 'EmNa',
#     'EiK', 'EiNa',
#     'EpK', 'EpNa',
# ]
VARS = [
    'Gi', 'Gp',
    'Em',
    'Ei', 'Ep'
]
IONS = ['K', 'Na']

C_TEMPLATE = exp_path / 'Tiger-DC-Block' / 'exp.json'

amp = 200.0
diameter = 1.0
dz = 0.05
INITIAL_EXP = C_TEMPLATE.parent / 'output-delay-final' / f'{amp}_{diameter}_{dz}'


def measure_latency(root: Path):
    vm_file = root / 'output' / 'Vm' / '60.h5'
    assert vm_file.exists()

    V = load_var('/V', vm_file)
    V = V[:,-1]
    t = load_var('/t', vm_file)

    pk_idxs, _ = find_peaks(V, height=0, prominence=10)
    assert len(pk_idxs) == 1
    pk_idxs = pk_idxs.squeeze()

    t_peak = t[pk_idxs]
    return t_peak - 60100


def perform_ablation_test(template: Path, dst: Path, ablation: dict[str, float]):
    key = '_'.join(ablation.keys())
    if key == '': key = 'None'
    out = dst / key
    if out.exists(): return
    out.mkdir()

    ablate_exp = sh.copy2(template / 'exp.json', out / 'exp.json')
    ablate_file = out / 'ablate.json'
    with open(ablate_file, 'w') as f:
        json.dump(ablation, f)

    initial_cpt = template / 'output' / 'checkpoints' / '60.checkpoint'
    ablate_cpt = out / 'output' / 'checkpoints' / '60.checkpoint'
    ablate_cpt.parent.mkdir(parents=True, exist_ok=False)
    sh.copy2(initial_cpt, ablate_cpt)

    run_exp(exe_path, ablate_exp, resume=True, ablation=ablate_file)


def ion_ablation_factory(vars: list[str]):
    if len(vars) == 0: return [dict()]

    trials = []
    ion_combos = list(chain.from_iterable(combinations(IONS, r) for r in range(1, len(IONS)+1)))
    for combo in ion_combos:
        ablations = dict()
        for ion in combo:
            for var in vars:
                name = f'{var}{ion}'
                ablations[name] = INITIAL_VALUES[name]

        trials.append(ablations)

    return trials


def main():
    assert (INITIAL_EXP / 'exp.json').exists()
    dst = INITIAL_EXP.parent.parent / 'output-ablation'
    dst.mkdir(exist_ok=True, parents=False)

    N = len(VARS)
    trials = list(chain.from_iterable(
        combinations(VARS, r) for r in range(0, N + 1)
    ))

    ablations = list(chain.from_iterable(ion_ablation_factory(t) for t in trials))
    args = [(INITIAL_EXP, dst, abl) for abl in ablations]
    print(len(args))

    # for t in trials:
    #     t = list(chain.from_iterable(t))
    #     ablation =  { var: INITIAL_VALUES[var] for var in t }
    #     perform_ablation_test(INITIAL_EXP, dst, ablation)

    with mp.Pool(min(20, len(trials))) as pool:
        pool.starmap(perform_ablation_test, args)

    rows = []
    for abl in ablations:
        key = '_'.join(abl.keys())
        if key == '': key = 'None'
        out = dst / key
        names = set(n[:2] for n in abl.keys())
        ions = set(n[2:] for n in abl.keys())
        barcode = ['0' if var in names else '1' for var in VARS]
        barcode = ''.join(barcode)
        for ion in IONS:
            barcode += '0' if ion in ions else '1'

        rows.append({ 
            'path': out.as_posix(),
            'barcode': barcode,
            'latency': measure_latency(out),
            **abl,
        })

    df = pd.DataFrame(rows)
    df.to_csv('__ablation__.csv')


if __name__ == '__main__':
    main()

