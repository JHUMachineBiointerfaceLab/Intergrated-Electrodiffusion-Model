from pathlib import Path
from tempfile import TemporaryDirectory
import json
import re
from argparse import ArgumentParser
import multiprocessing as mp

import numpy as np
import pandas as pd
from scipy.signal import find_peaks

from util import *


A_TEMPLATE = exp_path / 'Bellinger-DC-Block' / 'exp.json'
A_GUESS = 40
A_STEPS = 5
A_DIAM = np.array([6, 8, 10, 12, 14])

C_TEMPLATE = exp_path / 'Tiger-DC-Block' / 'exp.json'
C_GUESS = 400
C_STEPS = 6
C_DIAM = A_DIAM / 10

DZS = np.array([0.03, 0.04, 0.05, 0.06, 0.07])


def did_conduct(root: Path, threshold: float = 0):
    """
    Checks if the injected AP actually propagated to the end
    Inspects the output data for the experiment in `root`
    Expects that Vm is being recorded densely during the anticipated conduction period
    Expects that the last column of Vm tracks the recoding node at the end of the axon
    True if the there is a spike above `threshold` after the current is injected 
    (injection time is known a priori)
    """

    vm_output_dir = root / 'output' / 'Vm'
    m_h5 = vm_output_dir.glob('*.h5')
    m_h5 = list(m_h5)
    print(m_h5)
    keys = lambda h5f: int(re.match(r"^(\d+).h5$", h5f.name).group(0)[:-3])
    print(keys)
    m_h5 = sorted(m_h5, key=keys)

    V = load_var('/V', m_h5[-1])
    V = V[:,-1]
    t = load_var('/t', m_h5[-1])

    pk_ts, _ = find_peaks(V, height=threshold, prominence=10)

    return len(pk_ts) > 0


def block_trial(template_path: Path, guess: float, diameter: float = None, dz: float = None) -> bool:
    """
    Determines if a DC stim current of `guess` is sufficient to block a fiber
    Runs 1 minute of DC stimulation (anodic/cathodic determined by sign of guess)
    Then, injects current to attempt propagation.
    Conduction is successful if the last node's membrane voltage exceeds a threshold
    """
    # with TemporaryDirectory() as tmp_dir:
    #     tmp = Path(tmp_dir)

    tmp = template_path.parent / 'output' / f'{guess}_{diameter}_{dz}'
    if not tmp.exists():

        tmp.mkdir(parents=True, exist_ok=False)
        if True: # Can also use the TemporaryDirectory context

            template = None
            with open(template_path, 'r') as template_file:
                template = json.load(template_file)

            template['stim'][0]['waveform']['amp'] = guess
            if dz is not None: template['stim'][0]['electrode']['z'] = dz
            
            if diameter is not None: 
                template['fiber']['pattern']['diameter_um'] = diameter

                # Ensures that the compartment numbers line up across all fiber diameters
                model = template['fiber']['model']
                if model == 'Bellinger':
                    dx = 115 * diameter * 1e-4
                    template['fiber']['length'] = 21 * dx

            m_exp_path = tmp / 'exp.json'
            with open(m_exp_path, 'w') as exp_file:
                json.dump(template, exp_file)

            run_exp(exe_path, m_exp_path)

    return did_conduct(tmp)


def do_search(template, guess, max_steps, trial_args={}) -> dict:
    step = guess
    has_blocked = False

    for i in range(max_steps):
        if block_trial(template, guess, **trial_args):
            # It did conduct -> increase guess
            print(f'Not blocked at { guess }uA')
            if has_blocked:
                step /= 2
            guess += step
        else:
            step /= 2
            guess -= step

    return {
        "guess": guess,
        "precision": step,
        **trial_args
    }



def check_result(template_path: Path, guess: float, diameter: float = None, dz: float = None) -> bool:
    tmp = template_path.parent / 'output' / f'{guess}_{diameter}_{dz}'
    assert tmp.exists(), f"Missing { tmp }"
    return did_conduct(tmp)


def read_results(template, guess, max_steps, trial_args={}) -> dict:
    step = guess
    has_blocked = False

    for i in range(max_steps):
        if check_result(template, guess, **trial_args):
            # It did conduct -> increase guess
            print(f'Not blocked at { guess }uA')
            if has_blocked:
                step /= 2
            guess += step
        else:
            step /= 2
            guess -= step

    return {
        "guess": guess,
        "precision": step,
        **trial_args
    }



if __name__ == '__main__':
    # result = do_search(A_TEMPLATE, 25, 4)
    # print(result)

    max_tasks = mp.cpu_count() - 2
    
    parser = ArgumentParser()
    parser.add_argument('-n', type=int, default=max_tasks, help='Max number of concurrent processes')

    args = parser.parse_args()
    n = args.n

    trials = []
    trials += [(A_TEMPLATE,  A_GUESS, A_STEPS, { "diameter": float(diam), "dz": float(dz) }) for diam in A_DIAM for dz in DZS]
    trials += [(A_TEMPLATE, -A_GUESS, A_STEPS, { "diameter": float(diam), "dz": float(dz) }) for diam in A_DIAM for dz in DZS]
    trials += [(C_TEMPLATE,  C_GUESS, C_STEPS, { "diameter": float(diam), "dz": float(dz) }) for diam in C_DIAM for dz in DZS]
    trials += [(C_TEMPLATE, -C_GUESS, C_STEPS, { "diameter": float(diam), "dz": float(dz) }) for diam in C_DIAM for dz in DZS]

    print(f'Number of trials: { len(trials) }')

    results = None
    with mp.Pool(processes=min(len(trials), n)) as pool:
        try:
            results = pool.starmap(do_search, trials)
        except KeyboardInterrupt:
            print('Interrupted, waiting for tasks to terminate', flush=True)

    # results = [read_results(*trial) for trial in trials]

    if results is None:
        print("No results!")
        exit()

    df = pd.DataFrame(results)
    df.to_csv(Path(__file__).parent / '__dc_block__.csv')
