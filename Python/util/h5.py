from pathlib import Path
import numpy as np

import h5py

def load_var(name: str, h5_path: Path):
    if not h5_path.exists():
        print(f"H5 File doesn't exist: { h5_path }")
        return None
    
    with h5py.File(h5_path, 'r') as h5f:
        data = np.asarray(h5f[name])

    if name in ('/t', '/Iinj'):
        data = data.T

    return data
