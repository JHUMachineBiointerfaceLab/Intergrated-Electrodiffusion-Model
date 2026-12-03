from pathlib import Path
import re
import json
import platform
import subprocess as sp
import shutil
import tempfile

from tqdm import tqdm
from tqdm.contrib.concurrent import process_map
from argparse import ArgumentParser
import pandas as pd
import h5py
from scipy.signal import find_peaks
import numpy as np

BELL_AP = {
    "log": [ "Vm" ],
    "log_timeout": 5,
    "refractory": 20,

    "x": 1725e-4,

    "waveform": {
        "type": "biphasic",
        "frequency": 1e-12,
        "delay": 100,
        "first_amp": 0.001,
        "first_period": 0.5,
        "ipi": 0,
        "second_amp": -0.00005,
        "second_period": 10
    }
}

TIGER_AP = {
    "log": [ "Vm" ],
    "log_timeout": 50,
    "refractory": 20,

    "x": 1725e-4,

    "waveform": {
        "type": "biphasic",
        "frequency": 1e-12,
        "delay": 100,
        "first_amp": 0.005,
        "first_period": 0.5,
        "ipi": 0,
        "second_amp": -0.00025,
        "second_period": 10
    }
}

AP_MAP = {
    'Bellinger': BELL_AP,
    'Tigerholm': TIGER_AP
}

DURATION = {
    'Bellinger': 40,
    'Tigerholm': 100
}

# cm
DX = {
    'Bellinger': 1.035,
    'Tigerholm': 1.040
}


def load_var(name: str, h5_path: Path):
    if not h5_path.exists():
        print(f"H5 File doesn't exist: { h5_path }")
        return None
    
    with h5py.File(h5_path, 'r') as h5f:
        # def show(name, obj):
        #     if isinstance(obj, h5py.Dataset):
        #         print(name, obj.shape, obj.dtype)
        # h5f.visititems(show)

        data = np.asarray(h5f[name])

    if name in ('/t', '/Iinj'):
        data = data.T

    return data


def calc_latency(h5_path: Path):
    t = load_var('/t', h5_path)
    V = load_var('/V', h5_path)

    t = np.squeeze(t)

    V_mid = V[:,1]
    V_rec = V[:,-1]
    starts, _ = find_peaks(V_mid, height=0, prominence=10)
    ends, _ = find_peaks(V_rec, height=0, prominence=10)

    if len(starts) != 1:
        # print(f'Did not find just one peak!')
        # print(starts, ends)
        return None

    end_positions = np.searchsorted(ends, starts)
    if len(starts) != len(ends) or np.any(end_positions >= starts):
        # print('At least one start peak has no corresponding later peak')
        return None

    clean_ends = ends[end_positions]
    dt = t[clean_ends] - t[starts]

    return dt[0]



def process_result(h5_path: Path):
    # print(f"Processing result: { h5_path }")
    latency = calc_latency(h5_path)
    return latency


def process_checkpoint(args: tuple[Path]):
    checkpoint, root = args

    if not checkpoint.exists():
        print(f'Checkpoint doesn\'t exist! { checkpoint }')
        return

    m = re.match(r'^(\d+)\.checkpoint$', checkpoint.name)
    if m is None:
        print(f'Invalid filename: { checkpoint }')
        return


    sec = int(m.group(1))

    exp = None
    exp_path = checkpoint.parent.parent.parent / 'exp.json'
    with open(exp_path, 'r+') as exp_file:
        exp = json.load(exp_file)

    amp = None
    if len(exp['stim']) == 2:
        amp = exp['stim'][0]['waveform']['amplitude']
    else:
        amp = exp['stim'][0]['waveform']['amp']

    # print(f"Processing: { exp['fiber']['model'] } w/ { amp }uA @ { sec }s")

    exe_path = root / "FiberModelingProject"
    if platform.system() == 'Windows':
        exe_path = exe_path / 'cmake-build-relwithdebinfo' / 'app' / 'FiberModeling.exe'
    elif platform.system() == 'Linux':
        exe_path = exe_path / 'build' / 'linux-release' / 'app' / 'FiberModeling'

    assert exe_path.exists()

    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        chkp_dir = tmp / 'output' / 'checkpoints'
        chkp_dir.mkdir(exist_ok=False, parents=True)
        shutil.copy(checkpoint, chkp_dir)

        exp['t']['duration'] = (sec * 1e3) + DURATION[exp['fiber']['model']]
        exp['ap_injection'] = AP_MAP[exp['fiber']['model']]
        exp['ap_injection']['waveform']['delay'] = (sec * 1e3) + 10

        chkp_exp_path = tmp / 'exp.json'
        with open(chkp_exp_path, 'w') as probe_file:
            json.dump(exp, probe_file)

        cmd = [exe_path.as_posix(), chkp_exp_path.as_posix(), '--resume']
        result = sp.run(cmd, stdout=sp.DEVNULL)

        vm_output_dir = tmp / 'output' / 'Vm'
        if not vm_output_dir.exists():
            print(f'No output for probe: { checkpoint.name }', flush=True)
            return None

        m_h5 = vm_output_dir.glob('*.h5')
        m_h5 = list(m_h5)
        if len(m_h5) != 2:
            print(f'Did not get just two H5 files for checkpoint: { checkpoint.name }')
            print(m_h5, flush=True)
            return None

        # m_h5 includes 00.h5 and the file that we really care about
        m_h5 = [f for f in m_h5 if f.name != '00.h5']

        latency = process_result(m_h5[0])
        row = {
            "model": exp['fiber']['model'],
            "amp": amp,
            "t": sec,
            "latency": float(latency) if latency is not None else None
        }
        # print(json.dumps(row), flush=True)
        return row


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--root', default=Path(__file__).parent.parent)

    args = parser.parse_args()
    root: Path = args.root

    checkpoints = root.glob('./experiments/Tiger-DC-Slow/**/*.checkpoint')
    checkpoints = list(checkpoints)
    print(f'Probes: { len(checkpoints) }')
    f_args = [(c, root) for c in checkpoints]
    rows = process_map(process_checkpoint, f_args, chunksize=1, max_workers=20)    
    # rows = list(tqdm(map(process_checkpoint, f_args), total=len(f_args)))

    df = pd.DataFrame(rows)
    df.to_csv(Path(__file__).parent / 'probe.csv')
