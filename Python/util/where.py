from pathlib import Path
import platform

root = Path(__file__).parent.parent.parent

exp_path = root / 'experiments'

exe_path = root / "FiberModelingProject"
if platform.system() == 'Windows':
    exe_path = exe_path / 'cmake-build-relwithdebinfo' / 'app' / 'FiberModeling.exe'
elif platform.system() == 'Linux':
    exe_path = exe_path / 'build' / 'linux-release' / 'app' / 'FiberModeling'
