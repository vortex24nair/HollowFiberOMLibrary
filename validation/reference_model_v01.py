"""Reference implementation of the HollowFiber Modelica library (line-by-line copy of its equations).
Use it to check OpenModelica results:  python3 reference_model.py

Mirror of Examples.DMHP_Nominal and SMHP_Nominal.
Same equations, same constants (k_w = M_v/M_a), same simultaneous RM formulation with n segments,
so the numbers are what OpenModelica should report."""
import math, json, sys
import numpy as np
from scipy.optimize import brentq, fsolve, root

R = 8.314462618; Mv = 0.018015; Ma = 0.028965; Rv = R/Mv; Ra = R/Ma; kw = Mv/Ma
BARRER = 3.35e-16; GPU = 3.35e-10; cpa, cpv = 1006.0, 1860.0; ga, gv = 1.40, 1.33

def psat(T):
    if T >= 273.15:
        return math.exp(-5.8002206e3/T + 1.3914993 - 4.8640239e-2*T + 4.1764768e-5*T**2
                        - 1.4452093e-8*T**3 + 6.5459673*math.log(T))
    return math.exp(-5.6745359e3/T + 6.3925247 - 9.6778430e-3*T + 6.2215701e-7*T**2
                    + 2.0747825e-9*T**3 - 9.4840240e-13*T**4 + 4.1635019*math.log(T))
def Tsat(p): return brentq(lambda T: psat(T)-p, 200, 450)
def Dva(T, p): return 1.87e-10*T**2.072/(p/101325)
def mu_mix(T, ya):
    mua = 1.716e-5*(T/273.15)**1.5*(273.15+110.4)/(T+110.4); muv = 8.02e-6+4.0e-8*(T-273.15)
    return ya*mua+(1-ya)*muv
def lam_mix(T, ya): return ya*(0.0241+7.6e-5*(T-273.15))+(1-ya)*(0.0171+8.0e-5*(T-273.15))
def h_ha(T, w): return cpa*(T-273.15)+w*(2501e3+cpv*(T-273.15))
def eps_counter(NTU, CR):
    if abs(1-CR) < 1e-6: return NTU/(1+NTU)
    e = math.exp(-NTU*(1-CR)); return (1-e)/(1-CR*e)
def eps_cross(NTU, CR, shellmin):
    return 1-math.exp(-(1/CR)*(1-math.exp(-NTU*CR))) if shellmin else (1/CR)*(1-math.exp(-CR*(1-math.exp(-NTU))))
def transferRate(UA, Cl, Cs, cross):
    Cmin, Cmax = min(Cl, Cs), max(Cl, Cs)
    e = eps_cross(UA/Cmin, Cmin/Cmax, Cs <= Cl) if cross else eps_counter(UA/Cmin, Cmin/Cmax)
    return e*Cmin
def logMean(a, b): return 0.5*(a+b) if abs(a-b) <= 1e-9*max(abs(a), abs(b)) else (a-b)/math.log(a/b)
def P_porous(T, yo, Rs, p, dp=0.2e-6, ep=0.5, tau=3.0):
    DK = ep/tau*dp/3*math.sqrt(8*Rs*T/math.pi); DM = ep/tau*Dva(T, p)
    return 1/(R*T*(yo/DK+1/DM))
def mixGas(mv, ma):
    nv, na = mv/Mv, ma/Ma; return (nv+na)*R/(mv+ma), (na*ga+nv*gv)/(na+nv)
def wis(Rva, g, T, rp): return g/(g-1)*Rva*T*(rp**((g-1)/g)-1)
def vacuumPumpPower(mv, ma, psuc, pdis, T, nst=2, rV=2.0, erel=0.7):
    Rva, g = mixGas(mv, ma); rps = (pdis/psuc)**(1/nst); W = 0; ps = psuc
    for k in range(nst):
        pd = rps*ps; w_is = wis(Rva, g, T, rps); w_ad = wis(Rva, g, T, rV**g)
        pad = rV**g*ps; vad = Rva*T/(ps*rV); ead = w_is/(w_ad+vad*(pd-pad)); eis = erel*ead
        W += (mv+ma)*w_is/eis; ps = pd
    return W, rps, eis

def geom(d_sh, r_Ld, Phi, d_o=1.5e-3, r_td=0.1, t_d=1.5e-6):
    nf = Phi*d_sh**2/d_o**2; tp = r_td*d_o; dm = d_o-2*tp; di = dm-2*t_d; L = r_Ld*d_sh
    return dict(nf=nf, tp=tp, d_o=d_o, dm=dm, di=di, L=L, d_sh=d_sh, Phi=Phi,
                Ac_sh=(1-Phi)*math.pi*d_sh**2/4, Ac_lu=nf*math.pi*di**2/4,
                dh_sh=d_o*Phi**-0.5-d_o, Ao=nf*math.pi*d_o*L)

def source(T=333.15, Tdp=288.15, V=11.3/60, p=101325):
    pv = psat(Tdp); w = kw*pv/(p-pv); ma = V*(p-pv)/(Ra*T)
    return dict(p=p, T=T, ma=ma, mv=ma*w), w

def dryer(inl, eps=0.3, dp=200, adiab=True):
    w1 = inl['mv']/inl['ma']; pv1 = inl['p']*w1/(kw+w1); h1 = h_ha(inl['T'], w1); p2 = inl['p']-dp
    if adiab:
        Tas = brentq(lambda T: h_ha(T, kw*psat(T)/(p2-psat(T)))-h1, 273.2, inl['T'])
        pvs = psat(Tas); pv2 = pv1+eps*(pvs-pv1); w2 = kw*pv2/(p2-pv2)
        T2 = brentq(lambda T: h_ha(T, w2)-h1, 250, inl['T']+1)
    else:
        def f(T):
            pv2 = pv1+eps*(psat(T)-pv1); return h_ha(T, kw*pv2/(p2-pv2))-h1
        T2 = brentq(f, 273.2, inl['T']); Tas = T2
        pv2 = pv1+eps*(psat(T2)-pv1); w2 = kw*pv2/(p2-pv2)
    d = dict(w1=w1, w2=w2, pv1=pv1, pv2=pv2, pvsat=psat(Tas), Tas=Tas, T2=T2, p2=p2, h1=h1,
             m_evap=inl['ma']*(w2-w1))
    return dict(p=p2, T=T2, ma=inl['ma'], mv=inl['ma']*w2), d

LIMIT = False  # same as the Modelica parameter limitSh
def DM(inl, w_set, g, Pdv_B=1e5, alpha=1e5, SumK=1.5, ef=0.75, em=0.9):
    Pdv = Pdv_B*BARRER; Pda = Pdv/alpha
    T = inl['T']; w2 = inl['mv']/inl['ma']; pv2 = inl['p']*w2/(kw+w2); pa2 = inl['p']-pv2
    rho = pa2/(Ra*T)+pv2/(Rv*T); mu = mu_mix(T, pa2/inl['p']); G = (inl['ma']+inl['mv'])/g['Ac_lu']
    Re = G*g['di']/mu; dp = 0.5*G**2/rho*(64/Re*g['L']/g['di']+SumK); p3 = inl['p']-dp
    mv4 = inl['ma']*(w2-w_set)
    pv3 = brentq(lambda x: inl['ma']*(kw/pa2+kw/(p3-x))/2*(pv2-x)-mv4, 1, pv2)
    pa3 = p3-pv3
    D = Dva(T, inl['p']); Sc = mu/(rho*D); Gz = g['di']/g['L']*Re*Sc; Sh = max(1.62*Gz**(1/3), 3.66 if LIMIT else 0); klu = Sh*D/g['di']
    def coeffs(pv4, pa4):
        p4 = pv4+pa4
        Ppv = P_porous(T, pa4/p4, Rv, p4); Ppa = P_porous(T, pv4/p4, Ra, p4)
        do, di, dm = g['d_o'], g['di'], g['dm']
        Umv = 1/(Rv*T/klu*do/di+math.log(dm/di)*do/(2*Pdv*Mv)+math.log(do/dm)*do/(2*Ppv*Mv))
        Uma = 1/(Ra*T/klu*do/di+math.log(dm/di)*do/(2*Pda*Ma)+math.log(do/dm)*do/(2*Ppa*Ma))
        return Umv, Uma
    pa4, pv4 = 100.0, 1650.0
    for _ in range(80):
        Umv, Uma = coeffs(pv4, pa4)
        X = Umv*g['Ao']*(pv2-pv3)/mv4; pv4 = (pv2-pv3*math.exp(X))/(1-math.exp(X))
        def air(x):
            Umv_, Uma_ = coeffs(pv4, x); ma4 = Uma_*g['Ao']*logMean(pa2-x, pa3-x)
            return mv4*x - kw*pv4*ma4
        pa4 = brentq(air, 1e-8, 0.99*min(pa2, pa3))
    Umv, Uma = coeffs(pv4, pa4); ma4 = Uma*g['Ao']*logMean(pa2-pa4, pa3-pa4); p4 = pv4+pa4
    V = (inl['ma']+inl['mv'])/rho
    d = dict(T=T, w2=w2, pv2=pv2, pa2=pa2, p3=p3, pv3=pv3, pa3=pa3, pv4=pv4, pa4=pa4, p4=p4,
             mv4=mv4, ma4=ma4, rho=rho, mu=mu, G=G, Re=Re, dp=dp, D=D, Sc=Sc, Gz=Gz, Sh=Sh, k_lu=klu,
             U_mv=Umv, U_ma=Uma, X=X, NTU_v=Umv*g['Ao']/(inl['ma']*kw/pa2), eps_v=(pv2-pv3)/(pv2-pv4),
             permeance_GPU=Umv/Mv/GPU, w_3real=(inl['mv']-mv4)/(inl['ma']-ma4),
             selectivity_actual=(mv4/Mv)/(ma4/Ma), V_flow=V, W_fan=V*dp/(ef*em), A_o=g['Ao'], n_f=g['nf'],
             d_i=g['di'], L_f=g['L'], Ac_lu=g['Ac_lu'])
    return dict(p=p3, T=T, ma=inl['ma']-ma4, mv=inl['mv']-mv4), dict(p=p4, T=T, ma=ma4, mv=mv4), d

def WVC(inl, pv_amb, dpv=3000, eta=0.7, dTSH=5):
    pvs = inl['p']*(inl['mv']/Mv)/(inl['mv']/Mv+inl['ma']/Ma); rp = (pv_amb+dpv)/pvs
    Rva, g = mixGas(inl['mv'], inl['ma']); W = (inl['mv']+inl['ma'])/eta*wis(Rva, g, inl['T'], rp)
    Ts = Tsat(rp*pvs)
    d = dict(p_v_suc=pvs, r_p=rp, p_v_dis=rp*pvs, R_va=Rva, gamma=g, W=W, T_sat_dis=Ts,
             T_dis_adiabatic=inl['T']+W/((inl['mv']+inl['ma'])*g/(g-1)*Rva))
    return dict(p=rp*inl['p'], T=Ts+dTSH, ma=inl['ma'], mv=inl['mv']), d

def AH(inl, Tsd, eHRV=0.8, dpH=250, ef=0.75, em=0.9):
    w = inl['mv']/inl['ma']; on = inl['T'] < Tsd; T10 = Tsd if on else inl['T']
    T9 = inl['T']+eHRV*(T10-inl['T']); W = inl['ma']*(h_ha(T10, w)-h_ha(T9, w)) if on else 0
    Wf = (inl['ma']+inl['mv'])*Ra*inl['T']/inl['p']*2*dpH/(ef*em)
    return dict(p=inl['p']-dpH, T=T10, ma=inl['ma'], mv=inl['mv']), dict(heaterOn=on, T_9=T9, T_10=T10, W_AH=W, W_fan=Wf)

def rmSegment(Tl, pl, mvl, mal, Ts, ps, mvs, mas, g, A, dz, SumKs, lam=0.2, Pdv=1e5*BARRER, alpha=1e5, cross=False):
    nl = mvl/Mv+mal/Ma; ns = mvs/Mv+mas/Ma; yal = (mal/Ma)/nl; yas = (mas/Ma)/ns
    pvl, pal, pvs, pas = pl*(1-yal), pl*yal, ps*(1-yas), ps*yas
    rhol = pl*(mvl+mal)/(nl*R*Tl); rhos = ps*(mvs+mas)/(ns*R*Ts)
    mul, mus = mu_mix(Tl, yal), mu_mix(Ts, yas)
    Gl, Gs = (mvl+mal)/g['Ac_lu'], (mvs+mas)/g['Ac_sh']
    Rel, Res = Gl*g['di']/mul, Gs*g['dh_sh']/mus
    Dl, Ds = Dva(Tl, pl), Dva(Ts, ps); Scl, Scs = mul/(rhol*Dl), mus/(rhos*Ds)
    cpl = (mal*cpa+mvl*cpv)/(mal+mvl); cps = (mas*cpa+mvs*cpv)/(mas+mvs)
    laml, lams = lam_mix(Tl, yal), lam_mix(Ts, yas); Prl, Prs = mul*cpl/laml, mus*cps/lams
    kl = max(1.62*(g['di']/g['L']*Rel*Scl)**(1/3), 3.66 if LIMIT else 0)*Dl/g['di']; hl = max(1.62*(g['di']/g['L']*Rel*Prl)**(1/3), 3.66 if LIMIT else 0)*laml/g['di']
    cc = (0.53-0.58*g['Phi'])*Res**0.53; ks = cc*Scs**0.33*Ds/g['dh_sh']; hs = cc*Prs**0.33*lams/g['dh_sh']
    Ppv = P_porous(Ts, yas, Rv, ps); Ppa = P_porous(Ts, 1-yas, Ra, ps)
    do, di, dm = g['d_o'], g['di'], g['dm']
    Umv = 1/(Rv*Tl/kl*do/di+math.log(dm/di)*do/(2*Pdv*Mv)+math.log(do/dm)*do/(2*Ppv*Mv)+Rv*Ts/ks)
    Uma = 1/(Ra*Tl/kl*do/di+math.log(dm/di)*do/(2*(Pdv/alpha)*Ma)+math.log(do/dm)*do/(2*Ppa*Ma)+Ra*Ts/ks)
    Uh = 1/(1/hl*do/di+math.log(do/di)*do/(2*lam)+1/hs)
    Cvl, Cvs, Cal, Cas = Mv*nl/pl, Mv*ns/ps, Ma*nl/pl, Ma*ns/ps
    Chl, Chs = (mvl+mal)*cpl, (mvs+mas)*cps
    dmv = transferRate(Umv*A, Cvl, Cvs, cross)*(pvl-pvs)
    dma = transferRate(Uma*A, Cal, Cas, cross)*(pas-pal)
    dQ = transferRate(Uh*A, Chl, Chs, cross)*(Tl-Ts)
    dpl = 0.5*Gl**2/rhol*(64/Rel*dz/g['di']+SumKs); dps = 0.5*Gs**2/rhos*(64/Res*dz/g['dh_sh']+SumKs)
    return dmv, dma, dQ, dpl, dps, dict(Umv=Umv, Uma=Uma, Uh=Uh, kl=kl, ks=ks, hl=hl, hs=hs, Rel=Rel, Res=Res,
               Cvl=Cvl, Cvs=Cvs, pvl=pvl, pvs=pvs, Ppv=Ppv, Scl=Scl, Scs=Scs, Dl=Dl)

def rmMarch(lin, guess, g, n, SumK):
    """Fig. 5(b): start at the lumen inlet with a guessed shell OUTLET state, march segment by segment."""
    A = g['Ao']/n; dz = g['L']/n
    Tl, pl, mvl, mal = lin['T'], lin['p'], lin['mv'], lin['ma']
    Ts, ps, mvs, mas = guess
    prof = dict(pvl=[], pvs=[], Tl=[], Ts=[], pl=[], ps=[])
    def rec():
        nl = mvl/Mv+mal/Ma; ns = mvs/Mv+mas/Ma
        prof['pvl'].append(pl*(mvl/Mv)/nl); prof['pvs'].append(ps*(mvs/Mv)/ns)
        prof['Tl'].append(Tl); prof['Ts'].append(Ts); prof['pl'].append(pl); prof['ps'].append(ps)
    rec(); segs = []
    for i in range(n):
        cross = i < 0.5*g['d_sh']/g['L']*n or i >= (g['L']-0.5*g['d_sh'])/g['L']*n
        dmv, dma, dQ, dpl, dps, info = rmSegment(Tl, pl, mvl, mal, Ts, ps, mvs, mas, g, A, dz, SumK/n, cross=cross)
        segs.append(info)
        Chl = (mvl+mal)*(mal*cpa+mvl*cpv)/(mal+mvl); Chs = (mvs+mas)*(mas*cpa+mvs*cpv)/(mas+mvs)
        Tl -= dQ/Chl; pl -= dpl; mvl = max(mvl-dmv, 1e-12); mal += dma
        Ts -= dQ/Chs; ps += dps; mvs = max(mvs-dmv, 1e-12); mas += dma
        rec()
    return (Ts, ps, mvs, mas), dict(T=Tl, p=pl, mv=mvl, ma=mal), prof, segs

def RM(lin, sin, g, n=20, SumK=1.5, ef=0.75, em=0.9, tol=1e-10):
    target = np.array([sin['T'], sin['p'], sin['mv'], sin['ma']])
    scale = np.array([1.0, 1e3, max(sin['mv'], 1e-6), sin['ma']])
    x = np.array([sin['T'], sin['p'] - 500.0, sin['mv'] + 0.9*lin['mv'], sin['ma']])
    def F(x): return (np.array(rmMarch(lin, tuple(x), g, n, SumK)[0]) - target)/scale
    for it in range(30):
        r = F(x)
        if np.max(np.abs(r)) < tol: break
        J = np.zeros((4, 4))
        for k in range(4):
            dx = np.zeros(4); dx[k] = 1e-6*scale[k]
            J[:, k] = (F(x+dx)-r)/dx[k]
        x = x - np.linalg.solve(J, r)
    shin, lout, prof, segs = rmMarch(lin, tuple(x), g, n, SumK)
    dpsh = sin['p'] - x[1]
    d = dict(iterations=it, r_vb=(lin['mv']-lout['mv'])/lin['mv'], m_a_in=lout['ma']-lin['ma'], dp_shell=dpsh,
             dp_lumen=lin['p']-lout['p'], W_fan=(sin['ma']+sin['mv'])*Ra*sin['T']/sin['p']*dpsh/(ef*em),
             A_o=g['Ao'], n_f=g['nf'], L_f=g['L'], seg_first=segs[0], seg_mid=segs[n//2], **prof)
    return lout, dict(T=x[0], p=x[1], mv=x[2], ma=x[3]), d

def DMHP(T_amb=293.15, phi_amb=0.5, m_a_sh=0.30, n=20, eps_dry=0.3, Tdp=288.15, T1=333.15, adiab=True, dpv=3000):
    s1, w1 = source(T=T1, Tdp=Tdp); s2, dd = dryer(s1, eps=eps_dry, adiab=adiab)
    s3, s4, dm = DM(s2, w1, geom(0.4, 2, 0.8))
    pv_amb = phi_amb*psat(T_amb)
    s5, wv = WVC(s4, pv_amb, dpv)
    a8 = dict(p=101325, T=T_amb, ma=m_a_sh, mv=m_a_sh*kw*pv_amb/(101325-pv_amb))
    s10, ah = AH(a8, wv['T_sat_dis'])
    s6, s11, rm = RM(s5, s10, geom(0.4, 3, 0.2), n=n)
    Wvp, rps, eis = vacuumPumpPower(s6['mv'], s6['ma'], s6['p'], 101325, s6['T'])
    W = wv['W']+Wvp+ah['W_AH']+dm['W_fan']+rm['W_fan']+ah['W_fan']
    return dict(s1=s1, w1=w1, s2=s2, dryer=dd, s3=s3, s4=s4, DM=dm, s5=s5, WVC=wv, s8=a8, s10=s10, AH=ah,
                s6=s6, s11=s11, RM=rm, VP=dict(W=Wvp, r_p_stage=rps, eta_is=eis),
                W_DMHP=W, SMER_DMHP=dm['mv4']*3600/(W/1000), pv_amb=pv_amb)

def SMHP():
    s1, w1 = source(); s2, dd = dryer(s1); s3, s4, dm = DM(s2, w1, geom(0.4, 2, 0.8))
    Wvp, rps, eis = vacuumPumpPower(s4['mv'], s4['ma'], s4['p'], 101325, s4['T'])
    W = Wvp+dm['W_fan']
    return dict(VP=dict(W=Wvp, r_p_stage=rps, eta_is=eis), W_SMHP=W, SMER_SMHP=dm['mv4']*3600/(W/1000))

if __name__ == '__main__':
    r = DMHP(); s = SMHP()
    print("Nominal case (Table 2 of Oh et al. 2025) - compare with OpenModelica")
    print(f"  m_removed        {r['DM']['mv4']*1e3:8.4f} g/s")
    print(f"  DM.p_v4          {r['DM']['pv4']:8.1f} Pa      DM.p_4 {r['DM']['p4']:.1f} Pa   DM.m_a4 {r['DM']['ma4']*1e3:.4f} g/s")
    print(f"  DM.permeance_GPU {r['DM']['permeance_GPU']:8.0f}         DM.NTU_v {r['DM']['NTU_v']:.2f}")
    print(f"  WVC.r_p          {r['WVC']['r_p']:8.3f}   (paper 2.46)")
    print(f"  VP.r_p_stage     {r['VP']['r_p_stage']:8.3f}   (paper 4.80)")
    print(f"  RM.r_vb          {r['RM']['r_vb']:8.4f}   (paper 0.958)")
    for k, v in [('WVC.W', r['WVC']['W']), ('VP.W', r['VP']['W']), ('AH.W_AH', r['AH']['W_AH']),
                 ('DM.W_fan', r['DM']['W_fan']), ('RM.W_fan', r['RM']['W_fan']), ('AH.W_fan', r['AH']['W_fan']),
                 ('W_DMHP', r['W_DMHP'])]:
        print(f"  {k:16s} {v:8.1f} W")
    print(f"  SMER_DMHP        {r['SMER_DMHP']:8.3f} kg/kWh")
    print(f"  SMHP VP.W        {s['VP']['W']:8.1f} W   -> DMHP saves {100*(1-r['VP']['W']/s['VP']['W']):.1f} % VP power (paper 91.4 %)")
    print()
    print("Off-nominal checks against values quoted in the paper (Sec. 4.1-4.2)")
    for name, opts, paper in [("phi_amb = 0.1", dict(phi_amb=0.1), "rvb 0.991, WVC 1.91, VP 5.48"),
                            ("T_amb = 40 C", dict(T_amb=313.15), "rvb 0.878, WVC 3.95, VP 3.77, AH off"),
                            ("T_dp = 10 C", dict(Tdp=283.15), "WVC 3.44, removal 0.84 g/s"),
                            ("T_dp = 20 C", dict(Tdp=293.15), "WVC 1.80, removal 0.77 g/s")]:
        q = DMHP(**opts)
        print(f"  {name:14s} rvb {q['RM']['r_vb']:.3f}, WVC {q['WVC']['r_p']:.2f}, VP {q['VP']['r_p_stage']:.2f}, "
              f"AH {'on' if q['AH']['heaterOn'] else 'off'}, removal {q['DM']['mv4']*1e3:.2f} g/s   | paper: {paper}")
