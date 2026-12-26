"""Vacuum membrane dehumidifier of Bui et al. (2022): parameters from Oh et al. (2025) Table A2,
measured outlet humidity ratios digitized from Oh et al. Fig. A4 (x axis).
Caveat: Fig. A4 does not label which air velocity belongs to which point; points are assumed to be in
increasing velocity order over the stated 0.25-2.5 m/s range."""
import os, sys, json, numpy as np
sys.path.insert(0, os.path.dirname(__file__)); import omtools
MEAS = [2.1, 4.5, 5.8, 6.9, 7.7, 8.6, 9.7]           # g/kg, digitized (+-0.1)
OH_MODEL = [3.1, 4.7, 5.8, 6.9, 7.9, 8.7, 9.5]       # Oh et al. model, digitized (y axis)
U = [0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 2.5]           # assumed velocities
if __name__ == '__main__':
    exe = omtools.build('HollowFiber.Examples.Validation.BuiVMD', os.path.join(os.path.dirname(__file__), 'build', 'vmd'))
    keys = ['mod.residual', 'w_out_gkg', 'mod.Re_feed_max', 'mod.retentate.T', 'mod.permeate.T', 'mod.stageCut', 'mod.y_perm[1]', 'mod.A_o']
    sweep = [(u, omtools.run(exe, {'u_air': u}, keys)[0]) for u in np.r_[0.1, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5]]
    print('u m/s   w_out g/kg   Re_lumen   T_out C   T_perm C   y_H2O,perm')
    for u, r in sweep:
        print(f'{u:5.2f}    {r["w_out_gkg"]:6.2f}      {r["mod.Re_feed_max"]:6.0f}     {r["mod.retentate.T"]-273.15:6.2f}   {r["mod.permeate.T"]-273.15:6.2f}     {r["mod.y_perm[1]"]:.4f}')
    pred = {u: r['w_out_gkg'] for u, r in sweep}
    rows = [dict(u=u, meas=m, oh=o, model=pred[u]) for u, m, o in zip(U, MEAS, OH_MODEL)]
    print('\nassumed u   measured   Oh et al. model   this library')
    for r in rows:
        print(f"  {r['u']:4.2f}       {r['meas']:4.1f}         {r['oh']:4.1f}            {r['model']:5.2f}")
    err = np.array([r['model'] - r['meas'] for r in rows]); erro = np.array([r['oh'] - r['meas'] for r in rows])
    print(f'MAE this library {np.mean(np.abs(err)):.2f} g/kg, Oh et al. model {np.mean(np.abs(erro)):.2f} g/kg; range of measured 2.1-9.7')
    json.dump(dict(sweep=[(u, r) for u, r in sweep], rows=rows), open(os.path.join(os.path.dirname(__file__), 'results_vmd.json'), 'w'), indent=1)
