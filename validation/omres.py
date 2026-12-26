"""Read OpenModelica .mat results (Dymola 'Aclass' format v1.1, binTrans)."""
import numpy as np
from scipy.io import loadmat

def read(path):
    m = loadmat(path, chars_as_strings=False)
    trans = ''.join(np.array(m['Aclass'])[3]).strip() == 'binTrans'
    n = np.array(m['name'])
    names = [''.join(n[:, k] if trans else n[k, :]).replace('\x00', '').strip() for k in range(n.shape[1] if trans else n.shape[0])]
    info = np.array(m['dataInfo'])
    if trans:
        info = info.T
    d1, d2 = np.array(m['data_1']), np.array(m['data_2'])
    if not trans:
        d1, d2 = d1.T, d2.T
    out = {}
    for k, nm in enumerate(names):
        mat, col = int(info[k][0]), int(info[k][1])
        if col == 0:
            out[nm] = None
            continue
        src = d2 if mat == 2 else d1
        out[nm] = float(src[abs(col) - 1, -1]) * (1 if col > 0 else -1)
    return out
