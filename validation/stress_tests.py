"""v0.3 stress tests: feed-side orientation, cross-flow end zones, thin disks ("dinner plates"),
parallel-channel maldistribution, grid convergence, shape invariance and two independent references.

Models: HollowFiber.Examples.Verification.*   Results: results_stress.json   Log: stress_log.txt
Run:   PATH=/path/to/omc:$PATH MSL_SCRIPT=/path/to/load_msl.mos python3 stress_tests.py
"""
import os, sys, json, time
from math import exp, factorial
import numpy as np
sys.path.insert(0, os.path.dirname(__file__)); import omtools

HERE = os.path.dirname(os.path.abspath(__file__))
V = 'HollowFiber.Examples.Verification.'
_exe = {}
def exe(m):
    if m not in _exe:
        _exe[m] = omtools.build(V + m, os.path.join(HERE, 'build', 'stress', m))
    return _exe[m]
def run(m, ov, keys):
    r, w = omtools.run(exe(m), ov, keys)
    return {k: float(v) for k, v in r.items()}, w
out = {}
log = []
def p(*a):
    s = ' '.join(str(x) for x in a); print(s); log.append(s)

# ------------------------------------------------------------------ A + B: orientation and end zones
GK = ['mod.stageCut', 'mod.y_perm[1]', 'mod.massBalanceError', 'mod.energyBalanceError', 'mod.residual']
DK = ['MD.J_total', 'MD.feedOut.T', 'MD.permOut.T', 'MD.massBalanceError', 'MD.energyBalanceError', 'MD.iterations']
RK = ['RO.Q_perm', 'RO.rejection', 'RO.dp_feed', 'RO.p_bore_closed', 'RO.massBalanceError']
A = []
p('== A/B. orientation x flow direction x end zones (long modules)')
for name, m, keys, combos in [
        ('gas CO2/CH4 (PR)', 'Gas', GK, [dict(feedInLumen=fl, counterCurrent=cc, crossFlowEnds=xe, eos='2')
                                         for fl in ['true', 'false'] for cc in ['true', 'false'] for xe in ['false', 'true']]),
        ('DCMD seawater', 'DC', DK, [dict(feedInLumen=fl, counterCurrent=cc, crossFlowEnds=xe)
                                     for fl in ['true', 'false'] for cc in ['true', 'false'] for xe in ['false', 'true']]),
        ('RO seawater', 'ROa', RK, [dict(feedInLumen=fl, permeateCoCurrent=cc, crossFlowEnds=xe)
                                    for fl in ['false', 'true'] for cc in ['false', 'true'] for xe in ['false', 'true']])]:
    for ov in combos:
        t = time.time(); r, w = run(m, ov, keys)
        r.update(case=name, **ov, seconds=round(time.time() - t, 2), warnings=len(w)); A.append(r)
        p(f'{name:18s}', ov, {k.split(".")[-1]: float(f"{v:.5g}") for k, v in r.items() if k in keys})
out['A_orientation_endzones'] = A

# ------------------------------------------------------------------ C: thin disks and dinner plates
p('\n== C. thin disks (same area as the long module) and 0.5 m dinner plates')
C = []
for name, m, keys, ovs in [
        ('gas disk, cross flow', 'GasDisk', GK, [dict(feedInLumen=f, eos=e) for f in ['true', 'false'] for e in ['1', '2']]),
        ('gas disk, solved 1-D', 'GasDiskAxial', GK, [dict(feedInLumen=f, eos='2') for f in ['true', 'false']]),
        ('gas 0.5 m plate', 'GasPlate', GK, [dict(feedInLumen=f, eos='2') for f in ['true', 'false']]),
        ('DCMD disk, cross flow', 'DCDisk', DK, [dict(feedInLumen=f) for f in ['true', 'false']]),
        ('DCMD disk, solved 1-D', 'DCDiskAxial', DK, [dict(feedInLumen=f) for f in ['true', 'false']]),
        ('DCMD 0.5 m plate', 'DCPlate', DK, [dict(feedInLumen=f) for f in ['true', 'false']]),
        ('RO disk', 'RODisk', RK, [dict(feedInLumen=f) for f in ['false', 'true']])]:
    for ov in ovs:
        t = time.time(); r, w = run(m, ov, keys)
        r.update(case=name, **ov, seconds=round(time.time() - t, 2), warnings=len(w)); C.append(r)
        p(f'{name:22s}', ov, {k.split(".")[-1]: float(f"{v:.5g}") for k, v in r.items() if k in keys})
out['C_thin_disks'] = C

# ------------------------------------------------------------------ D: grid convergence
p('\n== D. grid convergence')
D = []
for n in [10, 20, 40, 80, 160]:
    r, _ = run('DC', {'n': n}, ['MD.J_total']); D.append(dict(case='DCMD long counter', n=n, J=r['MD.J_total']))
for n, nc in [(10, 5), (20, 10), (40, 20), (80, 40)]:
    r, _ = run('DCDisk', {'n': n, 'nCross': nc}, ['MD.J_total']); D.append(dict(case='DCMD disk cross', n=n, nCross=nc, J=r['MD.J_total']))
for n, nc in [(10, 5), (20, 10), (40, 20), (80, 40)]:
    r, _ = run('GasDisk', {'n': n, 'nCross': nc, 'feedInLumen': 'false', 'eos': '2'}, ['mod.stageCut'])
    D.append(dict(case='gas disk cross PR', n=n, nCross=nc, stageCut=r['mod.stageCut']))
for n in [10, 20, 40, 80]:
    r, _ = run('Gas', {'n': n, 'eos': '2'}, ['mod.stageCut']); D.append(dict(case='gas long counter PR', n=n, stageCut=r['mod.stageCut']))
for d in D:
    p(d)
out['D_grid'] = D

# ------------------------------------------------------------------ E: shape invariance (1-D model depends on area only)
p('\n== E. shape invariance: films and friction off, long module vs disk of the same area, both solved 1-D')
E = []
base = {'films': 'false', 'frictionless': 'true', 'eos': '1'}
for extra in [{}, {'counterCurrent': 'false'}, {'feedInLumen': 'false'}]:
    o = dict(base); o.update(extra)
    a, _ = run('Gas', o, ['mod.stageCut', 'mod.A_o']); b, _ = run('GasDiskAxial', o, ['mod.stageCut', 'mod.A_o'])
    E.append(dict(case=str(extra), long=a['mod.stageCut'], disk=b['mod.stageCut'], area_ratio=b['mod.A_o']/a['mod.A_o']))
    p(E[-1])
out['E_shape_invariance'] = E

# ------------------------------------------------------------------ F1: gas cross flow vs an independent 2-D integration
p('\n== F1. gas cross flow (ideal, isothermal, no films, no friction) vs an independent 2-D integration')
F1 = {}
o = dict(base); o.update({'feedInLumen': 'false'})
for nx, nz in [(10, 20), (20, 40), (40, 80)]:
    o2 = dict(o); o2.update({'nCross': nx, 'n': nz}); r, _ = run('GasDisk', o2, ['mod.stageCut', 'mod.y_perm[1]', 'mod.A_o'])
    F1[f'model {nx}x{nz}'] = r; p(f'model {nx}x{nz}', r)
GPU = 3.35e-10; Q = np.array([60, 2])*GPU; nf = np.array([0.3, 0.7])*0.02; pf, pp = 30e5, 1.2e5; Aarea = r['mod.A_o']
def ref(Nx, Nz):
    dA = Aarea/(Nx*Nz); shell = np.tile(nf/Nz, (Nz, 1)); lumen = np.zeros((Nx, 2))
    def rate(f, q):
        yf = f/f.sum(); yp = q/q.sum() if q.sum() > 0 else (Q*yf*pf)/(Q*yf*pf).sum()
        return Q*(yf*pf - yp*pp)*dA
    for i in range(Nx):
        for j in range(Nz):
            f, q = shell[j], lumen[i]; k1 = rate(f, q); k2 = rate(f - k1, q + k1); N = 0.5*(k1 + k2)
            shell[j] = f - N; lumen[i] = q + N
    perm = lumen.sum(0); return dict(stageCut=perm.sum()/nf.sum(), y_perm=perm[0]/perm.sum())
for Nx, Nz in [(40, 80), (160, 320)]:
    F1[f'reference {Nx}x{Nz}'] = ref(Nx, Nz); p(f'reference {Nx}x{Nz}', F1[f'reference {Nx}x{Nz}'])
out['F1_gas_cross_reference'] = F1

# ------------------------------------------------------------------ F2: DCMD heat-exchanger limit vs analytic epsilon-NTU
p('\n== F2. DCMD with vapour flux off and films very large: a pure heat exchanger, UA = k_m/delta*A_lm')
def cpw(T):
    t = T - 273.15
    return 4.218111375e+03 - 2.811244005e+00*t + 6.902589782e-02*t**2 - 6.847910967e-04*t**3 + 2.741301280e-06*t**4
def hint(T0, T1, w):   # integral of cp over [T0, T1] (library: cpSolution = cpWater (1 - 1.3 w))
    x, wt = np.polynomial.legendre.leggauss(6); m, h = 0.5*(T0 + T1), 0.5*(T1 - T0)
    return h*sum(wi*cpw(m + h*xi) for xi, wi in zip(x, wt))*(1 - 1.3*w)
def e_counter(N, Cr): return (1 - exp(-N*(1 - Cr)))/(1 - Cr*exp(-N*(1 - Cr)))
def e_co(N, Cr): return (1 - exp(-N*(1 + Cr)))/(1 + Cr)
def e_cross(N, Cr, terms=80):  # both streams unmixed, exact series
    s = 0
    for n in range(terms):
        a = 1 - exp(-N)*sum(N**k/factorial(k) for k in range(n + 1))
        b = 1 - exp(-Cr*N)*sum((Cr*N)**k/factorial(k) for k in range(n + 1))
        s += a*b
    return s/(Cr*N)
F2 = []
K2 = ['MD.feedOut.T', 'MD.permOut.T', 'MD.A_lm', 'MD.k_m', 'MD.delta', 'MD.feedIn.m', 'MD.permIn.m', 'MD.feedIn.T', 'MD.permIn.T', 'MD.J_total']
for tag, m, ov, kind, scale in [('long counter', 'DC', {}, e_counter, 1), ('long co-current', 'DC', {'counterCurrent': 'false'}, e_co, 1),
                                ('long counter, shell feed', 'DC', {'feedInLumen': 'false'}, e_counter, 1),
                                ('long counter, NTU ~ 3', 'DC', {'Lf': 5.1}, e_counter, 1),
                                ('disk cross flow', 'DCDisk', {}, e_cross, 1), ('disk cross flow, shell feed', 'DCDisk', {'feedInLumen': 'false'}, e_cross, 1),
                                ('plate cross flow, NTU ~ 3', 'DCDisk', {'nf': 4845}, e_cross, 1)]:
    o = {'C_factor': 1e-12, 'Nuf': 1e7}; o.update(ov); r, _ = run(m, o, K2)
    Tf0, Tp0, Tf1, Tp1 = r['MD.feedIn.T'], r['MD.permIn.T'], r['MD.feedOut.T'], r['MD.permOut.T']
    Cf = r['MD.feedIn.m']*hint(Tf1, Tf0, 0.035)/(Tf0 - Tf1); Cp = r['MD.permIn.m']*hint(Tp0, Tp1, 0)/(Tp1 - Tp0)
    Cmin, Cmax = min(Cf, Cp), max(Cf, Cp); UA = r['MD.k_m']/r['MD.delta']*r['MD.A_lm']; N = UA/Cmin
    em = Cf*(Tf0 - Tf1)/(Cmin*(Tf0 - Tp0)); ea = kind(N, Cmin/Cmax)
    F2.append(dict(case=tag, NTU=N, Cr=Cmin/Cmax, eps_model=em, eps_analytic=ea, diff_pct=100*(em/ea - 1)))
    p(f'{tag:28s} NTU {N:6.3f}  Cr {Cmin/Cmax:.3f}  eps model {em:.5f}  analytic {ea:.5f}  diff {100*(em/ea - 1):+.3f} %')
out['F2_dcmd_hx_limit'] = F2

# ------------------------------------------------------------------ G: maldistribution (parallel shell channels)
p('\n== G. calculated maldistribution: 5 channels (wall annulus + 4 bulk) vs uniform shell')
G = []
for tag, m1, m5, c, ov, key in [('gas, shell feed', 'Gas', 'Gas5', 'mod', {'feedInLumen': 'false'}, 'mod.stageCut'),
                                ('DCMD, lumen feed', 'DC', 'DC5', 'MD', {}, 'MD.J_total'),
                                ('DCMD, shell feed', 'DC', 'DC5', 'MD', {'feedInLumen': 'false'}, 'MD.J_total'),
                                ('RO, shell feed', 'ROa', 'RO5', 'RO', {}, 'RO.Q_perm')]:
    r1 = run(m1, ov, [key])[0][key]
    for lab, extra in [('no spread (sigma -> 0)', {c + '.sigmaPhi_user': 1e-6}), ('1 fiber/cell (no lateral mixing)', {}),
                       ('10 fibers/cell', {c + '.fibersPerCell': 10}), ('100 fibers/cell', {c + '.fibersPerCell': 100}),
                       ('auto: molecular lateral mixing', {c + '.fibersPerCell': 0})]:
        o = dict(ov); o.update(extra); r, w = run(m5, o, [key, c + '.sigmaPhi', c + '.shellFlowFraction[1]'])
        G.append(dict(case=tag, variant=lab, change_pct=100*(r[key]/r1 - 1), sigmaPhi=r[c + '.sigmaPhi'], wallFlow=r[c + '.shellFlowFraction[1]']))
        p(f'{tag:18s} {lab:34s} {100*(r[key]/r1 - 1):+6.1f} %   sigma_Phi {r[c + ".sigmaPhi"]:.3f}   wall-annulus flow {100*r[c + ".shellFlowFraction[1]"]:.1f} %')
out['G_maldistribution'] = G

json.dump(out, open(os.path.join(HERE, 'results_stress.json'), 'w'), indent=1)
open(os.path.join(HERE, 'stress_log.txt'), 'w').write('\n'.join(log) + '\n')
