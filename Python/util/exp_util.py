from pathlib import Path
import subprocess as sp
import signal

def run_exp(exe_path: Path, exp_path: Path, resume=False, ablation=None):
    signal.signal(signal.SIGINT, signal.SIG_IGN)

    cmd = [exe_path.as_posix(), exp_path.as_posix()]
    if resume: cmd.append('--resume')
    if ablation is not None: cmd.extend(['--ablate', ablation.as_posix()])
    result = sp.run(cmd)
    # print(result)
    # print(f'=============================\n' + 
    #       f'==== Finished: { exp_path.parent.name } ====\n' +
    #       f'=============================')