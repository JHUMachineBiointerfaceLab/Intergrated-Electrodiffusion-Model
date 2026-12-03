from pathlib import Path
from tempfile import TemporaryDirectory
import json
import re
from argparse import ArgumentParser
import multiprocessing as mp
import shutil

import numpy as np
import pandas as pd
from scipy.signal import find_peaks

from util import *

C_TEMPLATE = exp_path / 'Tiger-DC-Block' / 'exp.json'
C_GUESS = 400
C_STEPS = 6
C_DIAM = np.array([6, 8, 10, 12, 14]) / 10

DZS = np.array([0.03, 0.04, 0.05, 0.06, 0.07])


def actually_do_the_experiment(template_path, amp, diameter, dz):
    tmp_stim = template_path.parent / 'output-delay-final' / f'{amp}_{diameter}_{dz}'
    m_exp_path = tmp_stim / 'exp.json'

    if not tmp_stim.exists():

        tmp_stim.mkdir(parents=True, exist_ok=False)
        if True: # Can also use the TemporaryDirectory context

            template = None
            with open(template_path, 'r') as template_file:
                template = json.load(template_file)

            template['stim'][0]['waveform']['amp'] = amp
            if dz is not None: template['stim'][0]['electrode']['z'] = dz
            
            if diameter is not None: 
                template['fiber']['pattern']['diameter_um'] = diameter

                # Ensures that the compartment numbers line up across all fiber diameters
                model = template['fiber']['model']
                if model == 'Bellinger':
                    dx = 115 * diameter * 1e-4
                    template['fiber']['length'] = 21 * dx

            with open(m_exp_path, 'w') as exp_file:
                json.dump(template, exp_file)

            run_exp(exe_path, m_exp_path)

    tmp_cond = template_path.parent / 'output-cond-final' / f'{amp}_{diameter}_{dz}'
    if not tmp_cond.exists():
        tmp_cond.mkdir(parents=True, exist_ok=False)
        if True:

            template = None
            with open(m_exp_path, 'r') as stim_file:
                template = json.load(stim_file)

            template["loggers"]["Vm"]["compartments"] = "all"

            with open(tmp_cond / 'exp.json', 'w') as exp_file:
                json.dump(template, exp_file)

            sparse_cpt = tmp_stim / 'output' / 'checkpoints' / '60.checkpoint'
            dense_cpt = tmp_cond / 'output' / 'checkpoints' / '60.checkpoint'
            dense_cpt.parent.mkdir(parents=True, exist_ok=False)
            shutil.copy2(sparse_cpt, dense_cpt)

            run_exp(exe_path, tmp_cond / 'exp.json', resume=True)


def mp_run_experiment(template, trial_args={}):
    # df = pd.read_csv("/home/fridmanlab/dkopala/FiberModeling/Python/__dc_block__.csv")
    # for key,value in trial_args.items():
    #     df = df[df[key] == value]

    # assert len(df) == 2

    # anodic = df[df['guess'] < 0]
    # anodic = (anodic['guess'] - anodic['precision']).values.squeeze()

    # cathodic = df[df['guess'] > 0]
    # cathodic = (cathodic['guess'] - cathodic['precision']).values.squeeze()

    # print((trial_args, anodic, cathodic))

    anodic = 200
    # cathodic = -200

    actually_do_the_experiment(template, float(anodic), **trial_args)
    # actually_do_the_experiment(template, float(cathodic), **trial_args)
    actually_do_the_experiment(template, 0, **trial_args)




if __name__ == '__main__':
    # result = do_search(A_TEMPLATE, 25, 4)
    # print(result)

    max_tasks = mp.cpu_count() - 2
    
    parser = ArgumentParser()
    parser.add_argument('-n', type=int, default=max_tasks, help='Max number of concurrent processes')

    args = parser.parse_args()
    n = args.n

    trials = [(C_TEMPLATE, { "diameter": float(diam), "dz": float(dz) }) for diam in C_DIAM for dz in DZS]

    print(f'Number of trials: { len(trials) }')

    results = None
    with mp.Pool(processes=min(len(trials), n)) as pool:
        try:
            results = pool.starmap(mp_run_experiment, trials)
        except KeyboardInterrupt:
            print('Interrupted, waiting for tasks to terminate', flush=True)

    