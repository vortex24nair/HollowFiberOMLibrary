"""RO module verification (no open hollow-fiber RO dataset with tabulated values was found).
1. Analytic limit: no CP, no bore pressure drop, tiny recovery -> Jw = A (dP - pi_feed + pi_perm).
2. Salt and water mass balance.
3. Effect of concentration polarization and of bore pressure build-up (Toyobo-type module, Sekino 1995)."""
import os, sys, json
sys.path.insert(0, os.path.dirname(__file__)); import omtools
import math
if __name__ == '__main__':
    exe = omtools.build('HollowFiber.Examples.Validation.SekinoROAxial', os.path.join(os.path.dirname(__file__), 'build', 'ro'))
    keys = ['RO.Q_perm', 'RO.recovery', 'RO.rejection', 'RO.CP_inlet', 'RO.CP_outlet', 'RO.p_bore_closed', 'RO.dp_feed',
            'RO.A_o', 'sea.outlet.m', 'RO.brine.m', 'RO.brine.w_s', 'RO.permeate.m', 'RO.permeate.w_s', 'RO.Re_feed_max', 'permeate_m3d', 'sea.outlet.w_s']
    out = {}
    cases = [('limit: no CP, no bore drop, no friction, high feed flow', {'RO.concentrationPolarization': 'false', 'RO.boreDrop': 'false', 'frictionless': 'true', 'V_feed_m3h': 200}),
             ('no CP, no bore drop', {'RO.concentrationPolarization': 'false', 'RO.boreDrop': 'false'}),
             ('CP, no bore drop', {'RO.boreDrop': 'false'}),
             ('CP + bore drop (axial mode)', {'radial': 'false'}),
             ('axial mode, 6.5 MPa', {'p_feed': 6.6e6})]
    for name, ov in cases:
        r, w = omtools.run(exe, ov, keys); out[name] = r
        salt_in = r['sea.outlet.m']*r['sea.outlet.w_s']; salt_out = r['RO.brine.m']*r['RO.brine.w_s'] + r['RO.permeate.m']*r['RO.permeate.w_s']
        water_err = (r['sea.outlet.m'] - r['RO.brine.m'] - r['RO.permeate.m'])/r['sea.outlet.m']
        print(f"{name:45s} perm {r['permeate_m3d']:6.2f} m3/d  rec {100*r['RO.recovery']:5.1f}%  rej {100*r['RO.rejection']:6.2f}%  CPin {r['RO.CP_inlet']:.3f}  "
              f"p_bore,closed {r['RO.p_bore_closed']/1e5:5.2f} bar  dp_feed {r['RO.dp_feed']/1e5:.3f} bar  Re {r['RO.Re_feed_max']:.1f}  "
              f"mass bal: water {water_err:+.1e}, salt {(salt_in-salt_out)/salt_in:+.1e}")
    # analytic check for case 1
    A, B = 2.89e-13, 8.12e-10
    import CoolProp  # noqa: only to make sure the same environment as the media check
    rho_w = 997.05; T = 298.15; R = 8.314462618
    def phi(m): s = math.sqrt(m); return 1 - 0.3915*s/(1+1.2*s) + m*(0.0765 + 0.2664*math.exp(-2*s)) + m*m*0.00127
    def pi(w): m = w/(0.058443*(1-w)); return R*T*rho_w/0.018015*2*m*0.018015*phi(m)
    r = out['limit: no CP, no bore drop, no friction, high feed flow']
    # with negligible recovery: cp from B cm/(Jw+B), solve Jw = A (dP - pi(cb) + pi(cp))
    dP = 5.5e6; cb = 35.0; J = A*dP
    for _ in range(200):
        cpl = B*cb/(J + B); J = A*(dP - pi(35/1023.3) + pi(cpl/1000))
    print(f"analytic Jw at feed conditions = {J:.4e} m/s -> {J*r['RO.A_o']*86400:.2f} m3/d ; module at 0.2 % recovery gives {r['permeate_m3d']:.2f} m3/d")
    json.dump(out, open(os.path.join(os.path.dirname(__file__), 'results_ro.json'), 'w'), indent=1)
