"""Build HollowFiber models with OpenModelica and run parameter sweeps."""
import os, subprocess, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__)))
from omres import read
LIB = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', 'HollowFiber', 'package.mo'))
OMC = os.environ.get('OMC', 'omc')
MSL_SCRIPT = os.environ.get('MSL_SCRIPT', '')   # optional .mos that loads the Modelica Standard Library

def build(model, workdir):
    os.makedirs(workdir, exist_ok=True)
    load = f'runScript("{MSL_SCRIPT}");' if MSL_SCRIPT else 'loadModel(Modelica, {"4.0.0"});'
    mos = os.path.join(workdir, 'build.mos')
    open(mos, 'w').write(f'{load} getErrorString();\nloadFile("{LIB}"); getErrorString();\nbuildModel({model}); getErrorString();\n')
    out = subprocess.run([OMC, mos], cwd=workdir, capture_output=True, text=True).stdout
    exe = os.path.join(workdir, model)
    if not os.path.exists(exe):
        raise RuntimeError(out)
    return exe

def run(exe, overrides, keys):
    wd = os.path.dirname(exe)
    ov = ','.join(f'{k}={v}' for k, v in overrides.items())
    p = subprocess.run([exe] + ([f'-override={ov}'] if ov else []), cwd=wd, capture_output=True, text=True)
    res = read(exe + '_res.mat')
    warn = [l for l in p.stdout.splitlines() if 'warning' in l.lower() and 'assert' in l.lower()]
    return {k: res[k] for k in keys}, warn
