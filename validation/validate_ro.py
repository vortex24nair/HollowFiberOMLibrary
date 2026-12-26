"""Blind prediction of the Toyobo HR8355 seawater module of Sekino (1995), Desalination 100:85-97.
Module data: Table 3. Mass transfer: Sh = 0.048 Re^0.6 Sc^1/3 (Eq. 43, the paper's own correlation).
Measured points digitized from Figs. 3b, 4b, 5b, 6b (+-0.03 on Q_p x 1e4 m3/s, +-0.02 on salt passage %).
Each point is run at the paper's recovery: the feed flow is adjusted until recovery = Rc."""
import os, sys, json, numpy as np
from scipy.optimize import brentq
sys.path.insert(0, os.path.dirname(__file__)); import omtools
# fig, C_F kg/m3, P_F MPa, T degC, Rc, Q_p meas (1e-4 m3/s or None), salt passage meas % (or None)
DATA = [('3b', 30, 5.5, 25, 0.3, 1.62, 0.23), ('3b', 35, 5.5, 25, 0.3, 1.22, 0.30), ('3b', 40, 5.5, 25, 0.3, None, 0.48),
        ('3b', 45, 5.5, 25, 0.3, 0.35, 1.03),
        ('4b', 35, 5.5, 25, 0.1, 1.75, 0.20), ('4b', 35, 5.5, 25, 0.2, 1.50, 0.25), ('4b', 35, 5.5, 25, 0.3, 1.24, 0.34),
        ('4b', 35, 5.5, 25, 0.4, 0.83, 0.57),
        ('5b', 35, 5.0, 25, 0.4, 0.42, 0.98), ('5b', 35, 5.5, 25, 0.4, 0.80, 0.58), ('5b', 35, 6.0, 25, 0.4, 1.18, 0.39),
        ('5b', 35, 6.5, 25, 0.4, 1.57, 0.30),
        ('6b', 35, 5.5, 20, 0.4, 0.77, 0.56), ('6b', 35, 5.5, 25, 0.4, 0.85, 0.57), ('6b', 35, 5.5, 35, 0.4, 0.99, 0.61),
        ('6b', 35, 5.5, 40, 0.4, 1.03, 0.65)]
if __name__ == '__main__':
    exe = omtools.build('HollowFiber.Examples.Validation.SekinoRO', os.path.join(os.path.dirname(__file__), 'build', 'ro_radial'))
    keys = ['RO.Q_perm', 'RO.recovery', 'saltPassage_pct', 'RO.CP_inlet', 'RO.CP_outlet', 'RO.Re_feed_max', 'RO.dp_feed']
    allstats = {}
    for variant, flags in [('full (FCP-equivalent)', {}),
                           ('no concentration polarization (Sekino NC)', {'RO.concentrationPolarization': 'false'}),
                           ('no bore pressure drop (Sekino NF)', {'RO.boreDrop': 'false'})]:
        rows = []
        for fig, C, P, T, Rc, Q, SP in DATA:
            ov = {'C_feed': C, 'p_feed': P*1e6 + 101325, 'T_feed': T + 273.15, **flags}
            def f(V):
                try:
                    return omtools.run(exe, {**ov, 'V_feed_m3h': V}, keys)[0]['RO.recovery'] - Rc
                except Exception:
                    return 1.0
            lo = 0.2
            while f(lo) < 0:
                lo /= 2
            V = brentq(f, lo, 40, xtol=1e-5)
            r = omtools.run(exe, {**ov, 'V_feed_m3h': V}, keys)[0]
            rows.append(dict(fig=fig, C=C, P=P, T=T, Rc=Rc, Q=Q, Q_m=r['RO.Q_perm']*1e4, SP=SP, SP_m=r['saltPassage_pct'],
                             V_feed=V, CPin=r['RO.CP_inlet'], CPout=r['RO.CP_outlet'], Re=r['RO.Re_feed_max']))
        print('== ' + variant)
        print('fig  C   P    T   Rc   Qp meas/model (1e-4 m3/s)   salt passage % meas/model   feed m3/h  CP in/out   Re')
        for r in rows:
            q = f"{r['Q']:.2f}" if r['Q'] else '  - '
            print(f"{r['fig']}  {r['C']}  {r['P']}  {r['T']}  {r['Rc']}      {q} / {r['Q_m']:.2f}                {r['SP']:.2f} / {r['SP_m']:.2f}          {r['V_feed']:.2f}    {r['CPin']:.2f}/{r['CPout']:.2f}   {r['Re']:.2f}")
        eq = [r['Q_m']/r['Q'] - 1 for r in rows if r['Q']]; es = [r['SP_m']/r['SP'] - 1 for r in rows]
        stats = dict(n_flux=len(eq), MAPE_flux=100*float(np.mean(np.abs(eq))), bias_flux=100*float(np.mean(eq)),
                     n_sp=len(es), MAPE_SP=100*float(np.mean(np.abs(es))), bias_SP=100*float(np.mean(es)))
        print(json.dumps(stats))
        allstats[variant] = dict(stats=stats, rows=rows)
    json.dump(allstats, open(os.path.join(os.path.dirname(__file__), 'results_ro_sekino.json'), 'w'), indent=1)
