"""Fast parameter sweep without OMPython: compile a model once with omc, then rerun the executable with
-override for every point (no recompilation, a fraction of a second per run).

    python parameter_sweep.py
    (needs OpenModelica: omc on the PATH; numpy, scipy and matplotlib for reading and plotting)

The example sweeps the fiber length of the CO2/CH4 module and plots stage cut and permeate purity."""
import os, subprocess, sys, tempfile
import numpy as np
from scipy.io import loadmat

HERE = os.path.dirname(os.path.abspath(__file__))
LIB = os.path.abspath(os.path.join(HERE, '..', '..', 'HollowFiber', 'package.mo'))
MODEL = 'HollowFiber.Examples.CO2CH4RealGas'
OMC = os.environ.get('OMC', 'omc')


def build(model, workdir):
    """Compile `model` into an executable in `workdir` and return its path."""
    os.makedirs(workdir, exist_ok=True)
    msl = os.environ.get('MSL_SCRIPT')   # optional: a .mos file that loads the MSL from a custom place
    load_msl = f'runScript("{msl}");' if msl else 'loadModel(Modelica, {"4.0.0"});'
    mos = os.path.join(workdir, 'build.mos')
    with open(mos, 'w') as f:
        f.write(f'{load_msl} getErrorString();\nloadFile("{LIB}"); getErrorString();\n'
                f'buildModel({model}); getErrorString();\n')
    out = subprocess.run([OMC, mos], cwd=workdir, capture_output=True, text=True).stdout
    exe = os.path.join(workdir, model + ('.exe' if sys.platform == 'win32' else ''))
    if not os.path.exists(exe):
        raise RuntimeError('build failed:\n' + out)
    return exe


def run(exe, overrides, keys):
    """Run the executable with parameter overrides; return the final value of each variable in `keys`."""
    wd = os.path.dirname(exe)
    res = os.path.join(wd, 'sweep_res.mat')
    ov = ','.join(f'{k}={v}' for k, v in overrides.items())
    p = subprocess.run([exe, '-override=' + ov, '-r=' + res], cwd=wd, capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(p.stdout[-2000:])
    m = loadmat(res, chars_as_strings=False)
    names = [''.join(row).rstrip() for row in m['name'].T]          # OpenModelica binTrans format
    info = m['dataInfo']
    out = {}
    for k in keys:
        i = names.index(k)
        table, col = int(info[0, i]), int(info[1, i])
        data = m['data_%d' % table]
        out[k] = float(np.sign(col) * data[abs(col) - 1, -1])
    return out


if __name__ == '__main__':
    exe = build(MODEL, os.path.join(tempfile.gettempdir(), 'hf_sweep'))
    keys = ['mod.stageCut', 'mod.y_perm[1]', 'mod.y_ret[1]', 'ret.inlet.T']
    lengths = np.linspace(0.1, 1.0, 10)
    rows = []
    print(f'{"L, m":>6} {"stage cut":>10} {"CO2 in permeate":>16} {"CO2 in retentate":>17} {"T_ret, C":>9}')
    for L in lengths:
        r = run(exe, {'mod.L': L}, keys)
        rows.append(r)
        print(f'{L:6.2f} {r["mod.stageCut"]:10.3f} {r["mod.y_perm[1]"]:16.3f} {r["mod.y_ret[1]"]:17.4f} {r["ret.inlet.T"] - 273.15:9.2f}')
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
        ax[0].plot(lengths, [r['mod.stageCut'] for r in rows], color='#257de0', lw=2, marker='o')
        ax[0].set_xlabel('fiber length L, m'); ax[0].set_ylabel('stage cut')
        ax[1].plot(lengths, [100 * r['mod.y_ret[1]'] for r in rows], color='#257de0', lw=2, marker='o')
        ax[1].set_xlabel('fiber length L, m'); ax[1].set_ylabel('CO2 left in retentate, %')
        for a in ax:
            a.grid(color='#e6e6e6'); a.spines[['top', 'right']].set_visible(False)
        fig.tight_layout()
        fig.savefig(os.path.join(HERE, 'parameter_sweep.png'), dpi=150)
        print('plot written to parameter_sweep.png')
    except ImportError:
        pass
