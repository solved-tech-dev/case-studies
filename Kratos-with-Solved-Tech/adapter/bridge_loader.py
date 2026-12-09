"""Load the adapter built for the active Kratos Python interpreter."""
import importlib.util
import os
from pathlib import Path
import sys
import sysconfig

root = Path(__file__).resolve().parents[1]
target = Path(os.environ.get('KRATOS_ADAPTER_PATH',
    root / 'work/build' / ('_kratos_solver_bench' + sysconfig.get_config_var('EXT_SUFFIX')))).resolve()
if not target.is_file():
    raise FileNotFoundError(f'Build the adapter with scripts/build-adapter.sh: {target}')
spec = importlib.util.spec_from_file_location('_kratos_solver_bench', target)
bridge = importlib.util.module_from_spec(spec)
sys.modules['_kratos_solver_bench'] = bridge
spec.loader.exec_module(bridge)
