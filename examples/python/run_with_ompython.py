"""Run a HollowFiber example from Python with OMPython, change parameters, read results.

    pip install OMPython          (OpenModelica must be installed; omc on the PATH)
    python run_with_ompython.py

Works with OMPython 4.1+ (ModelicaSystemOMC) and older 3.x/4.0 versions (ModelicaSystem)."""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
LIB = os.path.join(HERE, '..', '..', 'HollowFiber', 'package.mo')
MODEL = 'HollowFiber.Examples.CO2CH4RealGas'


def load(model_name, lib_file):
    """Load the multi-file HollowFiber package with loadFile, then build the model by name."""
    lib_file = os.path.abspath(lib_file)
    try:                                   # OMPython >= 4.1
        from OMPython import ModelicaSystemOMC
        m = ModelicaSystemOMC()
        m.sendExpression('loadModel(Modelica, {"4.0.0"})')
        m.sendExpression(f'loadFile("{lib_file}")')
        m.model(model_name=model_name)     # no model_file: the package is already loaded
    except ImportError:                    # OMPython 3.x / 4.0
        from OMPython import ModelicaSystem
        m = ModelicaSystem(fileName=lib_file, modelName=model_name, lmodel=['Modelica'])
    return m


def set_params(m, values):
    """setParameters changed form between OMPython versions."""
    try:
        m.setParameters(**values)                                    # OMPython >= 4.1
    except TypeError:
        m.setParameters([f'{k}={v}' for k, v in values.items()])     # older versions


m = load(MODEL, LIB)
outputs = ['mod.stageCut', 'mod.y_perm[1]', 'mod.y_ret[1]', 'ret.inlet.T', 'mod.energyBalanceError']

def show(tag):
    vals = m.getSolutions(outputs)
    print(f'{tag:28s}', '  '.join(f'{k.split(".")[-1]}={v[-1]:.4g}' for k, v in zip(outputs, vals)))

m.simulate()
show('default (Peng-Robinson)')
# change parameters without recompiling: fiber length and module diameter
set_params(m, {'mod.L': 0.8, 'mod.d_sh': 0.04})
m.simulate()
show('L = 0.8 m, d_sh = 4 cm')
