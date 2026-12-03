from pathlib import Path
from argparse import ArgumentParser
import multiprocessing as mp
import subprocess as sp
import json
import signal
import platform
import zipfile
from datetime import datetime
import shutil

import numpy as np

FREQS = np.arange(1, 10+1)
DTS = np.array([1, 3, 5, 10])

A_DIAMS = np.array([6, 8, 10, 12, 14])
C_DIAMS = A_DIAMS / 10
DZS = np.array([0.03, 0.04, 0.05, 0.06])


def run_exp(exe_path: Path, exp_path: Path, resume=False):
    signal.signal(signal.SIGINT, signal.SIG_IGN)

    cmd = [exe_path.as_posix(), exp_path.as_posix()]
    if resume: cmd.append('--resume')
    result = sp.run(cmd)
    print(result)
    print(f'=============================\n' + 
          f'==== Finished: { exp_path.parent.name } ====\n' +
          f'=============================')



def conserve(root: Path):
    return [
        root / 'experiments' / 'Bellinger-Conserve' / 'exp.json',
        root / 'experiments' / 'Tiger-Conserve' / 'exp.json',
    ]


def pulse(root: Path):
    return [
        root / 'experiments' / 'Bellinger-Pulse' / 'exp.json',
        root / 'experiments' / 'Tiger-Pulse' / 'exp.json',
    ]


def paper(root: Path):
    return pulse(root) + [
        root / 'experiments' / 'Bellinger-ADS' / 'exp.json',
        root / 'experiments' / 'Bellinger-DC' / 'exp.json',
        root / 'experiments' / 'Bellinger-SS' / 'exp.json',
        root / 'experiments' / 'Tiger-ADS' / 'exp.json',
        root / 'experiments' / 'Tiger-DC' / 'exp.json',
        root / 'experiments' / 'Tiger-SS' / 'exp.json',
    ]


def prospective(root: Path):
    return [
        root / 'experiments' / 'Bellinger-DC-Recovery' / 'exp.json',
        root / 'experiments' / 'Tiger-DC-Recovery' / 'exp.json',
    ]


def ads_frequencies(root: Path, template: Path, freqs):
    template_exp = None
    with open(template, 'r+') as template_file:
        template_exp = json.load(template_file)

    paths = []
    for f in freqs:
        p = template.parent / 'freqs' / f'{f}'
        p.mkdir(parents=True, exist_ok=True)
        paths.append(p / 'exp.json')

        new_exp = template_exp
        new_exp['ap_injection']['waveform']['frequency'] = int(f)

        with open(p / 'exp.json', 'w') as template_out:
            json.dump(new_exp, template_out)

    return paths


def dt_sweep(root: Path, dts: list[float]):
    template_path = root / "experiments" / "Bellinger-Pulse" / "exp.json"
    template_exp = None
    with open(template_path, "r+") as template_file:
        template_exp = json.load(template_file)

    template_exp['ap_injection']['waveform']['delay'] = 2
    template_exp['t']['duration'] = 50

    paths = []
    for dt in dts:
        p = root / "experiments" / "dt-sweep" / f'{ dt }usec' / 'exp.json'
        p.parent.mkdir(parents=True, exist_ok=True)
        paths.append(p)

        new_exp = template_exp
        new_exp['t']['dt'] = float(dt) / 1000
        new_exp['config']['name'] = f'DT Sweep - { dt }usec'

        with open(p, 'w') as template_out:
            json.dump(new_exp, template_out)

    return paths


def dc_slow(root: Path, template_path: Path, model: str):
    amps = -100 * np.arange(-8, 8+1, 1)
    paths = []

    template_exp = None
    with open(template_path) as template_file:
        template_exp = json.load(template_file)

    for amp in amps:
        stim_cnt = len(template_exp['stim'])
        if stim_cnt == 1:
            template_exp['stim'][0]['waveform']['amp'] = int(amp)
        elif stim_cnt == 2:
            template_exp['stim'][0]['waveform']['amplitude'] = int(amp)
            template_exp['stim'][1]['waveform']['amp'] = int(amp)

        p = template_path.parent / f"{model}-{ amp }uA" / 'exp.json'
        p.parent.mkdir(parents=True, exist_ok=True)
        paths.append(p)

        with open(p, 'w') as template_out:
            json.dump(template_exp, template_out)

    return paths


def cv_var(root: Path, template_path: Path, diams: np.array, dzs: np.array):
    paths = []

    template_exp = None
    with open(template_path) as template_file:
        template_exp = json.load(template_file)

    model = template_exp['fiber']['model']

    for dz in dzs:
        template_exp['stim'][0]['electrode']['z'] = dz
        for diam in diams:
            template_exp['fiber']['pattern']['diameter_um'] = float(diam)

            name = f'{ model }-Var-{ str(diam).replace('.', '_') },{ str(dz).replace('.', '_') }'

            template_exp['config']['name'] = name

            # Ensures that the compartment numbers line up across all fiber diameters
            if model == 'Bellinger':
                dx = 115 * diam * 1e-4
                template_exp['fiber']['length'] = 21 * dx

            p = template_path.parent / name / 'exp.json'
            p.parent.mkdir(parents=True, exist_ok=True)
            paths.append(p)

            with open(p, 'w') as template_out:
                json.dump(template_exp, template_out)

    return paths


if __name__ == '__main__':
    max_tasks = mp.cpu_count() - 2

    parser = ArgumentParser()
    parser.add_argument('--resume', action='store_true')
    parser.add_argument('-n', type=int, default=max_tasks, help='Max number of concurrent processes')
    parser.add_argument('--root', default=Path(__file__).parent.parent)
    parser.add_argument('--paper', action='store_true')
    parser.add_argument('--prospective', action='store_true')
    parser.add_argument('--conserve', action='store_true')
    parser.add_argument('--ads_freq', type=Path)
    parser.add_argument('--pulse', action='store_true')
    parser.add_argument('--dt', action='store_true')
    parser.add_argument('--dc-slow', action='store_true')
    parser.add_argument('--var', action='store_true')


    args = parser.parse_args()
    root: Path = args.root
    n = args.n

    exps: list[Path] = []
    if args.paper: exps += paper(args.root)
    if args.prospective: exps += prospective(args.root)
    if args.conserve: exps += conserve(args.root)
    if args.ads_freq: exps += ads_frequencies(args.root, args.ads_freq, FREQS)
    if args.pulse: exps += pulse(args.root)
    if args.dt: exps += dt_sweep(args.root, DTS)
    if args.dc_slow: exps += dc_slow(args.root, args.root / 'experiments' / 'Bellinger-DC-Slow' / 'exp.json', "Bellinger")
    if args.dc_slow: exps += dc_slow(args.root, args.root / 'experiments' / 'Tiger-DC-Slow' / 'exp.json', "Tiger")
    if args.var: exps += cv_var(args.root, args.root / 'experiments' / 'Bellinger-Var' / 'exp.json', A_DIAMS, DZS)
    if args.var: exps += cv_var(args.root, args.root / 'experiments' / 'Tiger-Var' / 'exp.json', C_DIAMS, DZS)

    # Get just the unique elements
    exps = list(set(exps))

    
    exe_path = root / "FiberModelingProject"
    if platform.system() == 'Windows':
        exe_path = exe_path / 'build' / 'windows' / 'app' / 'Release' / 'FiberModeling.exe'
    elif platform.system() == 'Linux':
        exe_path = exe_path / 'build' / 'linux-release' / 'app' / 'FiberModeling'

    assert exe_path.exists()
    

    # for f in FREQS:
    #     perform_ads_exp(f)

    # with mp.Pool(processes=n) as pool:
    #     pool.map(perform_ads_exp, FREQS)

    
    # processes = [mp.Process(target=run_exp, args=(exe_path, p, args.resume)) for p in exps]
    # for p in processes:
    #     p.start()

    with mp.Pool(processes=min(len(exps), n)) as pool:
        try:
            pool.starmap(run_exp, [(exe_path, p, args.resume) for p in exps])
        except KeyboardInterrupt:
            print('Interrupted, waiting for tasks to terminate', flush=True)

    # try:
    #     for p in processes:
    #         p.join()
    # except KeyboardInterrupt:
    #     print('Interrupted, waiting for tasks to terminate')
        
    #     for p in processes:
    #         if p.is_alive():
    #             # Ctrl+C bubbles down to FiberModeling.exe sub-process
    #             # so we don't have to issue another signal to it
    #             p.join()

    print('All tasks exited', flush=True)

    archive_path = root / 'experiments' / f'{ datetime.now().strftime('%Y%m%d_%H%M') }.zip'
    with zipfile.ZipFile(archive_path, mode='w', compression=zipfile.ZIP_DEFLATED) as z:
        for exp_path in exps:
            for p in exp_path.parent.rglob('*'):
                if p.is_file():
                    print(f'Archiving: { p.as_posix() }')
                    z.write(p, arcname=p.relative_to(exp_path.parent.parent))

