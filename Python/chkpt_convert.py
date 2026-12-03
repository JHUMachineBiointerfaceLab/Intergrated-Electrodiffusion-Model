import subprocess as sp
import multiprocessing as mp
from pathlib import Path


N = 10
EXP_DIR = Path("/home/fridmanlab/dkopala/FiberModeling/experiments/Bellinger-ULF")
EXP_PATH = Path("/home/fridmanlab/dkopala/FiberModeling-2/experiments/Bellinger-ULF") / "exp.json"
CHECKPOINT_DIR = EXP_DIR / "output/checkpoints"
EXE_PATH = Path("/home/fridmanlab/dkopala/FiberModeling-2/FiberModelingProject/build/linux-release/cli/fiber-dump-chkpt")


def convert(name: str):
    input = CHECKPOINT_DIR / (name + ".checkpoint")
    output = CHECKPOINT_DIR / (name + ".h5")

    assert input.exists()
    if output.exists(): 
        # output.unlink(False)
        return

    cmd = [EXE_PATH.as_posix(), EXP_PATH.as_posix(), input.as_posix(), output.as_posix()]
    result = sp.run(cmd)


if __name__ == "__main__":

    assert EXP_PATH.exists()
    assert CHECKPOINT_DIR.exists()
    assert EXE_PATH.exists()

    chkpts = list(CHECKPOINT_DIR.glob("*.checkpoint"))
    names = list(map(lambda f: f.stem, chkpts))

    with mp.Pool(N) as pool:
        pool.map(convert, names)
