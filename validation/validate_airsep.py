"""Blind prediction of the 4 mixed-air runs of the polysulfone element in Fibers 7 (2019) 43, Table 3,
from the element's PURE-gas permeances (O2 80 L(STP)/m2 h bar, O2/N2 = 5.5)."""
import os, sys, json
sys.path.insert(0, os.path.dirname(__file__)); import omtools
# dP bar, O2 in retentate %, q_r m3/h, q_p m3/h, stage cut
# dP bar, O2 in retentate %, q_r, q_p (m3/h), stage cut, mixed-gas O2 permeance L(STP)/(m2 h bar), mixed-gas alpha
DATA = [(5, 6.2, 0.29, 0.36, 0.55, 74.4, 4.1), (5, 4.8, 0.21, 0.33, 0.61, 74.2, 4.0), (5, 0.9, 0.06, 0.31, 0.83, 81.1, 3.6), (7, 4.9, 0.40, 0.53, 0.57, 87.6, 4.2)]
if __name__ == '__main__':
    exe = omtools.build('HollowFiber.Examples.Validation.AirSeparation2019', os.path.join(os.path.dirname(__file__), 'build', 'air'))
    keys = ['stageCut', 'O2_retentate_pct', 'q_perm_m3h', 'q_ret_m3h', 'mod.Re_feed_max', 'mod.Re_perm_max', 'mod.retentate.p',
            'mod.permeate.p', 'mod.retentate.T', 'mod.y_perm[1]', 'mod.residual']
    out = {}
    for label, extra in [('full model (films + pressure drop + real gas)', {}),
                         ('no films', {'mod.feedFilm': 'false', 'mod.permeateFilm': 'false'}),
                         ('consistency check: mixed-gas permeances of Table 3', 'mixed')]:
        rows = []
        for dP, xr, qr, qp, th, Pm, am in DATA:
            ov = {'dP': dP*1e5, 'qFeed_m3h': qr + qp}
            if extra == 'mixed':
                ov.update({'O2_GPU': Pm*0.3703, 'selectivity': am})
            elif extra:
                ov.update(extra)
            res, warn = omtools.run(exe, ov, keys)
            rows.append(dict(dP=dP, xr=xr, xr_m=res['O2_retentate_pct'], th=th, th_m=res['stageCut'], qp=qp, qp_m=res['q_perm_m3h'],
                             yp=res['mod.y_perm[1]'], Ref=res['mod.Re_feed_max'], Rep=res['mod.Re_perm_max'],
                             dpf=(1e5*dP + 101325 - res['mod.retentate.p'])/1e5, Tr=res['mod.retentate.T'] - 273.15, residual=res['mod.residual']))
        out[label] = rows
        print('==', label)
        print(' dP   O2 ret % meas/model   stage cut meas/model   q_perm meas/model   O2 perm %  Re_f  Re_p  feed dp bar  T_ret C')
        for r in rows:
            print(f"{r['dP']:3.0f}     {r['xr']:5.1f} / {r['xr_m']:5.2f}          {r['th']:.2f} / {r['th_m']:.3f}          {r['qp']:.2f} / {r['qp_m']:.3f}       {100*r['yp']:5.1f}  {r['Ref']:5.0f} {r['Rep']:5.1f}   {r['dpf']:.3f}     {r['Tr']:.2f}")
    json.dump(out, open(os.path.join(os.path.dirname(__file__), 'results_airsep.json'), 'w'), indent=1)
