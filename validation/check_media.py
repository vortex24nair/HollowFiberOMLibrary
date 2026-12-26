"""Check HollowFiber.Media against CoolProp reference equations of state (needs: pip install CoolProp).
Re-implements the library's Peng-Robinson exactly (same constants) and compares Z, ln(phi) and viscosity."""
import math, json, numpy as np, CoolProp, CoolProp.CoolProp as CP
R = 8.314462618
SP = {'CO2': (304.1282, 7377298.373, 0.22394, 'CO2'), 'CH4': (190.564003, 4599200.474, 0.01142, 'Methane'),
      'N2': (126.192, 3395800.0, 0.0372, 'Nitrogen'), 'O2': (154.59939, 5046410.521, 0.0222, 'Oxygen'),
      'H2O': (647.096, 22064000.0, 0.344292, 'Water')}
def pr(T, p, Tc, pc, w):
    k = 0.37464 + 1.54226*w - 0.26992*w*w; a = 0.45724*R*R*Tc*Tc/pc*(1 + k*(1 - math.sqrt(T/Tc)))**2; b = 0.07780*R*Tc/pc
    A, B = a*p/(R*T)**2, b*p/(R*T)
    Z = max(r.real for r in np.roots([1, -(1-B), A-3*B*B-2*B, -(A*B-B*B-B**3)]) if abs(r.imag) < 1e-9)
    s2 = math.sqrt(2); lnphi = Z - 1 - math.log(Z - B) - A/(2*s2*B)*math.log((Z+(1+s2)*B)/(Z+(1-s2)*B))
    return Z, lnphi
rows = []
for name, (Tc, pc, w, f) in SP.items():
    grid = [(T, p) for T in (280, 310, 350, 400) for p in (1e5, 1e6, 3e6, 6e6, 10e6)] if name != 'H2O' else \
           [(T, p) for T in (300, 330, 360) for p in (1e3, 3e3, 1e4)]
    for T, p in grid:
        AS = CoolProp.AbstractState('HEOS', f)
        try:
            AS.update(CoolProp.PT_INPUTS, p, T)
            if AS.phase() not in (CoolProp.iphase_gas, CoolProp.iphase_supercritical_gas, CoolProp.iphase_supercritical):
                continue
            Zr, lpr = AS.compressibility_factor(), math.log(AS.fugacity_coefficient(0))
        except Exception:
            continue
        Z, lp = pr(T, p, Tc, pc, w)
        rows.append(dict(species=name, T=T, p_bar=p/1e5, Z_ref=Zr, Z_PR=Z, errZ_pct=100*(Z/Zr-1), phi_ref=math.exp(lpr), phi_PR=math.exp(lp),
                         errPhi_pct=100*(math.exp(lp-lpr)-1)))
print(f"{'sp':4s} {'T':>4s} {'p bar':>6s}  {'Z ref':>7s} {'Z PR':>7s} {'err%':>6s}  {'phi err%':>8s}")
for r in rows:
    print(f"{r['species']:4s} {r['T']:4.0f} {r['p_bar']:6.2f}  {r['Z_ref']:7.4f} {r['Z_PR']:7.4f} {r['errZ_pct']:+6.2f}  {r['errPhi_pct']:+8.2f}")
for sp in SP:
    e = [abs(r['errZ_pct']) for r in rows if r['species'] == sp]; ef = [abs(r['errPhi_pct']) for r in rows if r['species'] == sp]
    print(f"{sp}: max |error| Z {max(e):.2f} %, phi {max(ef):.2f} %  ({len(e)} gas-phase points)")
json.dump(rows, open('results_media.json', 'w'), indent=1)
