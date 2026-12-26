"""Blind prediction of the 14 DCMD experiments of Hylle et al. (2023), Energies 16:3447, Tables 1 and 3."""
import os, sys, numpy as np, json
sys.path.insert(0, os.path.dirname(__file__)); import omtools
# No, Tf_in, Tp_in, Qf, Qp, Tf_out, Tp_out, J (kg/m2 h)
DATA = [(1,35,12,99,29,34,18,1.05),(2,39,13,99,29,38,20,1.35),(3,44,14,99,29,42,21,1.84),(4,48,15,99,29,46,24,2.35),
        (5,49,18,99,29,47,27,2.27),(6,49,22,99,29,47,29,2.38),(7,57,17,99,29,54,29,3.76),(8,65,16,99,29,60,32,6.07),
        (9,48,14,68,29,42,23,2.13),(10,48,14,43,29,42,23,2.15),(11,47,14,29,29,38,22,1.84),(12,49,14,99,23,47,25,2.45),
        (13,48,15,99,32,47,23,2.43),(14,48,15,99,50,46,22,2.48)]
def r2(y, f):
    y, f = np.array(y), np.array(f); return 1 - np.sum((y - f)**2)/np.sum((y - y.mean())**2)
if __name__ == '__main__':
    exe = omtools.build('HollowFiber.Examples.Validation.HylleDCMD', os.path.join(os.path.dirname(__file__), 'build', 'dcmd'))
    keys = ['MD.feedOut.T', 'MD.permOut.T', 'MD.flux_inner', 'MD.flux_lm', 'MD.Re_feed_max', 'MD.Re_perm_max', 'MD.TPC']
    rows = []
    for no, tf, tp, qf, qp, tfo, tpo, J in DATA:
        res, warn = omtools.run(exe, {'Tf_in': tf + 273.15, 'Tp_in': tp + 273.15, 'Qf_Lh': qf, 'Qp_Lh': qp}, keys)
        rows.append(dict(no=no, J=J, J_m=res['MD.flux_inner'], Tfo=tfo, Tfo_m=res['MD.feedOut.T'] - 273.15, Tpo=tpo,
                         Tpo_m=res['MD.permOut.T'] - 273.15, Ref=res['MD.Re_feed_max'], Rep=res['MD.Re_perm_max'], TPC=res['MD.TPC']))
    print(' No   J meas  J model   err%   Tf,out meas/model   Tp,out meas/model   Re_f   Re_p   TPC')
    for r in rows:
        print(f"{r['no']:3d}  {r['J']:6.2f}  {r['J_m']:6.2f}  {100*(r['J_m']/r['J']-1):+6.1f}   {r['Tfo']:5.1f} / {r['Tfo_m']:5.1f}       {r['Tpo']:5.1f} / {r['Tpo_m']:5.1f}    {r['Ref']:5.0f}  {r['Rep']:4.0f}  {r['TPC']:.2f}")
    J = [r['J'] for r in rows]; Jm = [r['J_m'] for r in rows]
    stats = dict(R2_J=r2(J, Jm), R2_Tfo=r2([r['Tfo'] for r in rows], [r['Tfo_m'] for r in rows]),
                 R2_Tpo=r2([r['Tpo'] for r in rows], [r['Tpo_m'] for r in rows]),
                 MAPE_J=float(np.mean(np.abs(np.array(Jm)/np.array(J) - 1))*100),
                 MAE_Tfo=float(np.mean([abs(r['Tfo_m'] - r['Tfo']) for r in rows])),
                 MAE_Tpo=float(np.mean([abs(r['Tpo_m'] - r['Tpo']) for r in rows])))
    print(json.dumps(stats, indent=1))
    json.dump(dict(rows=rows, stats=stats), open(os.path.join(os.path.dirname(__file__), 'results_dcmd.json'), 'w'), indent=1)
