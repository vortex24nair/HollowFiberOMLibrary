within HollowFiber;
package GasModules "General non-isothermal hollow fiber modules for gas and vapour separation"
  extends Modelica.Icons.Package;
  import SI = Modelica.Units.SI;
  import M = HollowFiber.Media;
  import Cor = HollowFiber.Correlations;

  // ================================================================= connectors, sources, sinks
  connector MultiGasInlet "Multicomponent gas stream entering a component (molar flows)"
    parameter Integer nS = 2 "Number of species";
    input SI.AbsolutePressure p;
    input SI.Temperature T;
    input Real n[nS](each unit="mol/s") "Species molar flow rates";
    annotation (Icon(graphics={Ellipse(extent={{-100,100},{100,-100}}, lineColor={0,127,0},
      fillColor={0,127,0}, fillPattern=FillPattern.Solid)}));
  end MultiGasInlet;

  connector MultiGasOutlet "Multicomponent gas stream leaving a component (molar flows)"
    parameter Integer nS = 2 "Number of species";
    output SI.AbsolutePressure p;
    output SI.Temperature T;
    output Real n[nS](each unit="mol/s") "Species molar flow rates";
    annotation (Icon(graphics={Ellipse(extent={{-100,100},{100,-100}}, lineColor={0,127,0},
      fillColor={255,255,255}, fillPattern=FillPattern.Solid)}));
  end MultiGasOutlet;

  model GasSource "Gas stream with fixed composition, pressure, temperature and flow"
    extends HollowFiber.Icons.Source;
    parameter Integer nS = 2;
    parameter Real y[nS] = fill(1/nS, nS) "Mole fractions";
    parameter SI.AbsolutePressure p = 101325;
    parameter SI.Temperature T = 298.15;
    parameter Boolean useStandardVolume = false "true: flow given as standard volume flow (0 degC, 1 atm)";
    parameter Real n_total(unit="mol/s") = 0.01 "Total molar flow (if useStandardVolume = false)";
    parameter SI.VolumeFlowRate V_std = 1e-4 "Standard volume flow (if useStandardVolume = true)";
    MultiGasOutlet outlet(nS=nS) annotation (Placement(transformation(extent={{90,-10},{110,10}})));
  protected
    final parameter Real nTot = if useStandardVolume then V_std*101325/(HollowFiber.Constants.R*273.15) else n_total;
  equation
    outlet.p = p;
    outlet.T = T;
    outlet.n = y*nTot/sum(y);

  end GasSource;

  model ClosedEnd "No sweep: sets the pressure at the closed end of the permeate side"
    extends HollowFiber.Icons.ClosedEnd;
    parameter Integer nS = 2;
    parameter SI.AbsolutePressure p = 101325 "Permeate pressure at the closed end (vacuum level, or ambient)";
    parameter SI.Temperature T = 298.15 "Not used with zero flow (permeate takes the local feed temperature)";
    MultiGasOutlet outlet(nS=nS) annotation (Placement(transformation(extent={{90,-10},{110,10}})));
  equation
    outlet.p = p;
    outlet.T = T;
    outlet.n = zeros(nS);
  end ClosedEnd;

  model GasSink "Absorbs a stream and reports composition"
    extends HollowFiber.Icons.Sink;
    parameter Integer nS = 2;
    MultiGasInlet inlet(nS=nS) annotation (Placement(transformation(extent={{-110,-10},{-90,10}})));
    Real y[nS] "Mole fractions";
    Real n_total(unit="mol/s");
  equation
    n_total = sum(inlet.n);
    y = inlet.n/max(n_total, 1e-30);
  end GasSink;

  // ================================================================= module data and functions
  record GasModuleData "Geometry, membrane and model options"
    extends Modelica.Icons.Record;
    SI.Length d_o;
    SI.Length d_i;
    Real n_f;
    SI.Length L;
    SI.Area Ac_lu;
    SI.Area Ac_sh;
    SI.Length dh_sh;
    Real Phi;
    Boolean feedInLumen;
    Boolean counterCurrent;
    M.EOS eos;
    Boolean useFugacity;
    Boolean denseViscosity;
    Boolean feedFilm;
    Boolean permeateFilm;
    Cor.LumenTransfer lumenModel;
    Cor.ShellTransfer shellModel;
    Real Sh_lumen_user;
    Real Sh_shell_user;
    Real Sh_shell_min;
    Cor.Friction frictionModel;
    Real f_user;
    SI.ThermalConductivity k_wall;
    SI.Temperature T_ref;
    Integer n "Segments";
    SI.Length d_sh "Shell diameter";
    Boolean crossFlowEnds "Cross-flow zones at the shell ports";
    SI.Length L_end "Effective length of each end zone";
    Cor.CrossFlowTransfer crossModel;
    Real Sh_cross_user;
    Real shellFactor "Maldistribution multiplier on shell Sh and Nu";
    Real areaFactor "Effective membrane-area fraction";
    Real dx_cross "Cell mode of the 2-D cross-flow solver: shell flow path per cell (0 = axial module)";
  end GasModuleData;

  record StreamDiag "Transport diagnostics of one side at one node"
    extends Modelica.Icons.Record;
    Real Re;
    Real Z;
    Real Ma "Mach number";
    Boolean condensing;
  end StreamDiag;

  function sideTransport "Film coefficients, pressure gradient and diagnostics of one side"
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    input SI.AbsolutePressure p;
    input Real y[:];
    input Real nTot(unit="mol/s");
    input M.Species sp[size(y, 1)];
    input Real kij[size(y, 1), size(y, 1)];
    input GasModuleData md;
    input Boolean isLumen;
    input Boolean inEnd = false "Segment lies in a cross-flow end zone";
    output Real k[size(y, 1)](each unit="m/s") "Species film mass transfer coefficients";
    output Real h(unit="W/(m2.K)") "Film heat transfer coefficient";
    output Real dpdz(unit="Pa/m") "Frictional pressure gradient";
    output Real lnphi[size(y, 1)];
    output Real hDep(unit="J/mol");
    output StreamDiag diag;
  protected
    Real Z; Boolean liq; Real Mm; Real rho; Real mu; Real lam; Real cpm; Real G; Real Re; Real Pr;
    Real Dm[size(y, 1)]; Real Sh; Real Nu; Real f; Real dh; Real Ac; Real dL; Real u; Real cs; Real gam;
    Real cpi[size(y, 1)]; Boolean cross; Real Rec; Real uc; Real fac;
  algorithm
    (Z, lnphi, hDep, liq) := M.gasState(T, p, y, sp, kij, md.eos);
    Mm := y*sp.M;
    rho := p*Mm/(Z*HollowFiber.Constants.R*T);
    mu := M.gasViscosity(T, y, sp, p/(Z*HollowFiber.Constants.R*T), md.denseViscosity and md.eos == M.EOS.PengRobinson);
    lam := M.gasConductivity(T, y, sp);
    cpi := M.cpIdeal(T, sp);
    cpm := (y*cpi)/Mm;
    dh := if isLumen then md.d_i else md.dh_sh;
    Ac := if isLumen then md.Ac_lu else md.Ac_sh;
    G := nTot*Mm/Ac;
    Re := G*dh/mu;
    Pr := mu*cpm/lam;
    Dm := M.mixtureDiffusivity(T, p, y, sp);
    dL := dh/md.L;
    // shell cross-flow end zone: flow across the bundle through a frontal area d_sh x L_end
    cross := (not isLumen) and inEnd and md.crossModel <> Cor.CrossFlowTransfer.SameAsAxial;
    // frontal area of one end zone; when the two zones meet (thin disk) the whole bundle is one cross-flow
    // region and the shell flow crosses it through d_sh x L
    uc := nTot*Mm/rho/max(md.d_sh*(if md.dx_cross > 0 then md.L_end elseif 2*md.L_end >= md.L*(1 - 1e-9) then md.L
      else md.L_end), 1e-12);
    Rec := rho*uc*md.d_o/mu;
    fac := if isLumen then 1 else md.shellFactor;
    for i in 1:size(y, 1) loop
      if isLumen then
        Sh := Cor.lumenNumber(Re, mu/(rho*Dm[i]), dL, md.lumenModel, md.Sh_lumen_user);
        k[i] := Sh*Dm[i]/dh;
      elseif cross then
        Sh := Cor.crossNumber(Rec, mu/(rho*Dm[i]), md.crossModel, md.Sh_cross_user, md.Sh_shell_min, md.Phi);
        k[i] := fac*Sh*Dm[i]/md.d_o;
      else
        Sh := Cor.shellNumber(Re, mu/(rho*Dm[i]), md.Phi, dL, md.shellModel, md.Sh_shell_user, md.Sh_shell_min);
        k[i] := fac*Sh*Dm[i]/dh;
      end if;
    end for;
    if isLumen then
      Nu := Cor.lumenNumber(Re, Pr, dL, md.lumenModel, md.Sh_lumen_user);
      h := Nu*lam/dh;
    elseif cross then
      Nu := Cor.crossNumber(Rec, Pr, md.crossModel, md.Sh_cross_user, md.Sh_shell_min, md.Phi);
      h := fac*Nu*lam/md.d_o;
    else
      Nu := Cor.shellNumber(Re, Pr, md.Phi, dL, md.shellModel, md.Sh_shell_user, md.Sh_shell_min);
      h := fac*Nu*lam/dh;
    end if;
    if cross and md.dx_cross > 0 then
      // 2-D cross-flow cell: flow across the fiber bed, Ergun gradient along the shell flow path
      u := uc/(1 - md.Phi);
      dpdz := Cor.ergunGradient(uc, 1 - md.Phi, md.d_o, rho, mu);
      Re := Rec;
    else
      f := Cor.frictionFactor(Re, md.frictionModel, md.f_user);
      u := G/rho;
      dpdz := f/dh*rho*u^2/2;
    end if;
    gam := (y*cpi)/(y*cpi - HollowFiber.Constants.R);
    cs := sqrt(max(gam, 1.01)*max(Z, 0.05)*HollowFiber.Constants.R*T/Mm);
    diag := StreamDiag(Re=Re, Z=Z, Ma=u/cs, condensing=liq);
  end sideTransport;

  function partialDeparture "Partial molar enthalpy departures (finite difference on mole numbers)"
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    input SI.AbsolutePressure p;
    input Real y[:];
    input M.Species sp[size(y, 1)];
    input Real kij[size(y, 1), size(y, 1)];
    input M.EOS eos;
    input Real hDep;
    output Real hbar[size(y, 1)];
  protected
    Real yp[size(y, 1)]; Real Z; Real lp[size(y, 1)]; Real hd; Boolean liq; constant Real d = 1e-6;
  algorithm
    if eos == M.EOS.IdealGas then
      hbar := zeros(size(y, 1));
    else
      for i in 1:size(y, 1) loop
        yp := y;
        yp[i] := yp[i] + d;
        yp := yp/sum(yp);
        (Z, lp, hd, liq) := M.gasState(T, p, yp, sp, kij, eos);
        hbar[i] := ((1 + d)*hd - hDep)/d;
      end for;
    end if;
  end partialDeparture;

  function effectiveness "Heat-exchanger effectiveness for one segment"
    extends Modelica.Icons.Function;
    input Real NTU;
    input Real CR;
    input Boolean counter;
    output Real eps;
  protected
    Real e;
  algorithm
    if counter then
      if abs(1 - CR) < 1e-6 then
        eps := NTU/(1 + NTU);
      else
        e := exp(-NTU*(1 - CR));
        eps := (1 - e)/(1 - CR*e);
      end if;
    else
      eps := (1 - exp(-NTU*(1 + CR)))/(1 + CR);
    end if;
  end effectiveness;

  function feedLimited "Flux factor UA*(1-exp(-NTU))/NTU with NTU = UA/C_feed: exact feed-side depletion within a segment"
    extends Modelica.Icons.Function;
    input Real UA;
    input Real Cf;
    output Real g;
  protected
    Real ntu;
  algorithm
    ntu := UA/max(Cf, 1e-300);
    g := if ntu < 1e-8 then UA else UA*(1 - exp(-ntu))/ntu;
  end feedLimited;

  function epsCmin "epsilon times Cmin for a pair of capacities and a UA"
    extends Modelica.Icons.Function;
    input Real UA;
    input Real C1;
    input Real C2;
    input Boolean counter;
    output Real ec;
  protected
    Real Cmin; Real Cmax;
  algorithm
    Cmin := max(min(C1, C2), 1e-300);
    Cmax := max(C1, C2);
    ec := if UA <= 0 then 0 else effectiveness(UA/Cmin, Cmin/max(Cmax, 1e-300), counter)*Cmin;
  end epsCmin;

  function epsCminCross "epsilon Cmin for a cross-flow element with the shell stream mixed (Oh et al. Eq. 55)"
    extends Modelica.Icons.Function;
    input Real UA;
    input Real Cshell;
    input Real Clumen;
    output Real ec;
  protected
    Real Cmin; Real Cmax;
  algorithm
    Cmin := max(min(Cshell, Clumen), 1e-300);
    Cmax := max(Cshell, Clumen);
    ec := if UA <= 0 then 0 else HollowFiber.Functions.eps_cross(UA/Cmin, Cmin/max(Cmax, 1e-300), Cshell <= Clumen)*Cmin;
  end epsCminCross;

  function isEnd "true if segment j lies in a cross-flow end zone"
    extends Modelica.Icons.Function;
    input Integer j;
    input GasModuleData md;
    output Boolean e;
  protected
    Real z;
  algorithm
    z := (j - 0.5)*md.L/md.n;
    e := md.crossFlowEnds and (z < md.L_end or z > md.L - md.L_end);
  end isEnd;

  function gasRates "Local transfer coefficients and driving forces at one node (both sides)"
    extends Modelica.Icons.Function;
    input SI.Temperature Tf;
    input SI.AbsolutePressure pf;
    input Real nf[:];
    input SI.Temperature Tp;
    input SI.AbsolutePressure pp;
    input Real np[size(nf, 1)];
    input M.Species sp[size(nf, 1)];
    input Real kij[size(nf, 1), size(nf, 1)];
    input Real Q[size(nf, 1)](each unit="mol/(m2.s.Pa)") "Permeance at T_ref, outer-area basis";
    input Real Ea[size(nf, 1)](each unit="J/mol") "Activation energy of permeance";
    input GasModuleData md;
    input Real frac = 1 "Fraction of a segment (adaptive sub-steps)";
    input Boolean inEnd = false;
    output Real UAm[size(nf, 1)] "Overall K_i dA, mol/(s Pa)";
    output Real dF[size(nf, 1)] "Driving force f_feed - f_perm, Pa";
    output Real Cmf[size(nf, 1)] "Feed-side species capacity dn_i/df_i, mol/(s Pa)";
    output Real Cmp[size(nf, 1)] "Permeate-side species capacity";
    output Real hcf[size(nf, 1)] "Molar enthalpy carried when leaving the feed side, J/mol";
    output Real hcp[size(nf, 1)] "Molar enthalpy carried when leaving the permeate side (back-permeation)";
    output Real UAh "Overall heat UA of the segment, W/K";
    output Real Chf "Feed heat capacity flow, W/K";
    output Real Chp "Permeate heat capacity flow, W/K";
    output Real dpf "Feed pressure drop over the segment";
    output Real dpp "Permeate pressure drop over the segment";
    output StreamDiag df;
    output StreamDiag dp;
  protected
    Integer nS = size(nf, 1);
    Real yf[size(nf, 1)]; Real yp[size(nf, 1)]; Real ntf; Real ntp;
    Real kf[size(nf, 1)]; Real kp[size(nf, 1)]; Real hf; Real hp; Real gf; Real gp;
    Real lpf[size(nf, 1)]; Real lpp[size(nf, 1)]; Real hdf; Real hdp;
    Real Qi; Real Tm; Real dA; Real dz; Real ratio_f; Real ratio_p; Real hlu; Real hsh;
    Real hbf[size(nf, 1)]; Real hbp[size(nf, 1)]; Real cpf[size(nf, 1)]; Real cpp[size(nf, 1)];
    Real cond_f; Real cond_p; Real phif; Real phip;
  algorithm
    dA := md.areaFactor*frac*md.n_f*Modelica.Constants.pi*md.d_o*md.L/md.n;
    dz := frac*md.L/md.n;
    ntf := sum(nf);
    ntp := max(sum(np), 1e-14*ntf);
    yf := nf/ntf;
    yp := if sum(np) > 1e-14*ntf then np/sum(np) else yf;
    (kf, hf, gf, lpf, hdf, df) := sideTransport(Tf, pf, yf, ntf, sp, kij, md, md.feedInLumen, inEnd);
    (kp, hp, gp, lpp, hdp, dp) := sideTransport(Tp, pp, yp, ntp, sp, kij, md, not md.feedInLumen, inEnd);
    cond_f := 0; cond_p := 0;
    for i in 1:nS loop
      if sp[i].name == "H2O" then
        cond_f := yf[i]*pf/HollowFiber.Functions.psat(Tf);
        cond_p := yp[i]*pp/HollowFiber.Functions.psat(Tp);
      end if;
    end for;
    df.condensing := df.condensing or cond_f > 1;
    dp.condensing := dp.condensing or cond_p > 1;
    ratio_f := if md.feedInLumen then md.d_o/md.d_i else 1;
    ratio_p := if md.feedInLumen then 1 else md.d_o/md.d_i;
    Tm := 0.5*(Tf + Tp);
    hbf := partialDeparture(Tf, pf, yf, sp, kij, md.eos, hdf);
    hbp := partialDeparture(Tp, pp, yp, sp, kij, md.eos, hdp);
    cpf := M.cpIdeal(Tf, sp);
    cpp := M.cpIdeal(Tp, sp);
    hcf := M.hIdeal(Tf, sp) + hbf;
    hcp := M.hIdeal(Tp, sp) + hbp;
    for i in 1:nS loop
      phif := if md.useFugacity then exp(lpf[i]) else 1;
      phip := if md.useFugacity then exp(lpp[i]) else 1;
      dF[i] := yf[i]*pf*phif - yp[i]*pp*phip;
      Qi := Q[i]*exp(-Ea[i]/HollowFiber.Constants.R*(1/Tm - 1/md.T_ref));
      UAm[i] := dA/(1/max(Qi, 1e-30)
        + (if md.feedFilm then HollowFiber.Constants.R*Tf/kf[i]*ratio_f else 0)
        + (if md.permeateFilm then HollowFiber.Constants.R*Tp/kp[i]*ratio_p else 0));
      // capacities: adding dn_i to a stream raises f_i by about phi p (1 - y_i)/n_tot (generalizes Eqs. 44-48 of Oh et al.)
      Cmf[i] := ntf/(pf*phif*max(1 - yf[i], 1e-6));
      Cmp[i] := ntp/(pp*phip*max(1 - yp[i], 1e-6));
    end for;
    hlu := if md.feedInLumen then hf else hp;
    hsh := if md.feedInLumen then hp else hf;
    UAh := dA/(md.d_o/(md.d_i*hlu) + md.d_o*log(md.d_o/md.d_i)/(2*md.k_wall) + 1/hsh);
    Chf := nf*cpf;
    Chp := (if sum(np) > 1e-14*ntf then np else yf*ntp)*cpp;
    // in a 2-D cross-flow cell the shell stream travels dx_cross, the lumen stream dz
    dpf := gf*(if md.dx_cross > 0 and inEnd and not md.feedInLumen then frac*md.dx_cross else dz);
    dpp := gp*(if md.dx_cross > 0 and inEnd and md.feedInLumen then frac*md.dx_cross else dz);
  end gasRates;

  function feedSegment "Feed side over one segment with adaptive sub-steps; permeate state held fixed"
    extends Modelica.Icons.Function;
    input SI.Temperature Tf;
    input SI.AbsolutePressure pf;
    input Real nf[:];
    input Real Hf;
    input SI.Temperature Tp;
    input SI.AbsolutePressure pp;
    input Real np[size(nf, 1)];
    input M.Species sp[size(nf, 1)];
    input Real kij[size(nf, 1), size(nf, 1)];
    input Real Q[size(nf, 1)];
    input Real Ea[size(nf, 1)];
    input GasModuleData md;
    input Real tiny;
    input Boolean inEnd = false;
    output SI.Temperature TfOut;
    output SI.AbsolutePressure pfOut;
    output Real nfOut[size(nf, 1)];
    output Real HfOut;
    output Real Nsum[size(nf, 1)] "Total transfer feed -> permeate";
    output Real Htr "Enthalpy carried";
    output Real Qs "Heat through the wall";
    output Real dppSeg "Permeate-side pressure drop of the segment";
    output StreamDiag df;
    output StreamDiag dp;
  protected
    Integer nS = size(nf, 1);
    Real UAm[size(nf, 1)]; Real dF[size(nf, 1)]; Real Cmf[size(nf, 1)]; Real Cmp[size(nf, 1)];
    Real hcf[size(nf, 1)]; Real hcp[size(nf, 1)]; Real UAh; Real Chf; Real Chp; Real dpf; Real dpp;
    Real N[size(nf, 1)]; Real nfe[size(nf, 1)]; Real npe[size(nf, 1)]; Integer nsub; Real fr; Real worst;
    Real UAh1; Real Chf1; Real Chp1;
  algorithm
    npe := {max(np[i], tiny) for i in 1:nS};
    nfe := {max(nf[i], tiny) for i in 1:nS};
    // trial with the whole segment to choose the number of sub-steps
    (UAm, dF, Cmf, Cmp, hcf, hcp, UAh, Chf, Chp, dpf, dpp, df, dp) := gasRates(Tf, pf, nfe, Tp, pp, npe, sp, kij, Q, Ea, md, 1, inEnd);
    UAh1 := UAh; Chf1 := Chf; Chp1 := Chp;
    worst := 0;
    for i in 1:nS loop
      worst := max(worst, feedLimited(UAm[i], Cmf[i])*max(dF[i], 0)/nfe[i]);
    end for;
    nsub := integer(min(64, max(1, ceil(worst/0.1))));
    fr := 1/nsub;
    TfOut := Tf; pfOut := pf; nfOut := nf; HfOut := Hf;
    Nsum := zeros(nS); Htr := 0; Qs := 0; dppSeg := 0;
    for k in 1:nsub loop
      nfe := {max(nfOut[i], tiny) for i in 1:nS};
      (UAm, dF, Cmf, Cmp, hcf, hcp, UAh, Chf, Chp, dpf, dpp, df, dp) :=
        gasRates(TfOut, pfOut, nfe, Tp, pp, npe, sp, kij, Q, Ea, md, fr, inEnd);
      for i in 1:nS loop
        N[i] := feedLimited(UAm[i], Cmf[i])*dF[i];
        N[i] := min(N[i], nfOut[i] - tiny);
        Htr := Htr + (if N[i] >= 0 then N[i]*hcf[i] else N[i]*hcp[i]);
        HfOut := HfOut - (if N[i] >= 0 then N[i]*hcf[i] else N[i]*hcp[i]);
      end for;
      nfOut := nfOut - N;
      Nsum := Nsum + N;
      pfOut := pfOut - dpf;
      dppSeg := dppSeg + dpp;
      nfe := {max(nfOut[i], tiny) for i in 1:nS};
      TfOut := M.gasTemperature(HfOut/sum(nfe), pfOut, nfe/sum(nfe), sp, kij, md.eos, TfOut);
    end for;
    // heat through the wall once per segment (whole-segment UA and capacities from the first evaluation)
    Qs := (if inEnd then (if md.feedInLumen then epsCminCross(UAh1, Chp1, Chf1) else epsCminCross(UAh1, Chf1, Chp1))
      else epsCmin(UAh1, Chf1, Chp1, md.counterCurrent))*(TfOut - Tp);
    HfOut := HfOut - Qs;
    TfOut := M.gasTemperature(HfOut/sum(nfe), pfOut, nfe/sum(nfe), sp, kij, md.eos, TfOut);
  end feedSegment;

  function gasMarch "March from the feed inlet with segment-wise epsilon-NTU for every species and for heat"
    extends Modelica.Icons.Function;
    input SI.Temperature Tf0;
    input SI.AbsolutePressure pf0;
    input Real nf0[:];
    input SI.Temperature Tp0 "Permeate at the feed-inlet end";
    input SI.AbsolutePressure pp0;
    input Real np0[size(nf0, 1)];
    input M.Species sp[size(nf0, 1)];
    input Real kij[size(nf0, 1), size(nf0, 1)];
    input Real Q[size(nf0, 1)];
    input Real Ea[size(nf0, 1)];
    input GasModuleData md;
    output SI.Temperature TfN;
    output SI.AbsolutePressure pfN;
    output Real nfN[size(nf0, 1)];
    output SI.Temperature TpN "Permeate at the feed-outlet end";
    output SI.AbsolutePressure ppN;
    output Real npN[size(nf0, 1)];
    output Real HpN(unit="W") "Permeate enthalpy flow at the feed-outlet end";
    output Real Re_f_max;
    output Real Re_p_max;
    output Real Z_f_min;
    output Real Ma_max;
    output Boolean condensing;
  protected
    Integer nS = size(nf0, 1);
    Real Tf; Real pf; Real nf[size(nf0, 1)]; Real Hf;
    Real Tp; Real pp; Real np[size(nf0, 1)]; Real Hp;
    Real UAm[size(nf0, 1)]; Real dF[size(nf0, 1)]; Real Cmf[size(nf0, 1)]; Real Cmp[size(nf0, 1)];
    Real hcf[size(nf0, 1)]; Real hcp[size(nf0, 1)]; Real UAh; Real Chf; Real Chp; Real dpf; Real dpp;
    StreamDiag df; StreamDiag dp; Real N[size(nf0, 1)]; Real Htr; Real Qh; Real sgn; Real tiny;
    Real nfe[size(nf0, 1)] "Floored flows used for properties"; Real npe[size(nf0, 1)];
  algorithm
    sgn := if md.counterCurrent then -1 else 1;
    tiny := 1e-14*sum(nf0);
    Tf := Tf0; pf := pf0; nf := nf0;
    Tp := Tp0; pp := pp0; np := np0;
    npe := {max(np[i], tiny) for i in 1:nS};
    Hf := sum(nf)*M.gasEnthalpy(Tf, pf, nf/sum(nf), sp, kij, md.eos);
    Hp := sum(np)*M.gasEnthalpy(Tp, pp, npe/sum(npe), sp, kij, md.eos);
    Re_f_max := 0; Re_p_max := 0; Z_f_min := 1; Ma_max := 0; condensing := false;
    for j in 1:md.n loop
      (Tf, pf, nf, Hf, N, Htr, Qh, dpp, df, dp) := feedSegment(Tf, pf, nf, Hf, Tp, pp, np, sp, kij, Q, Ea, md, tiny, isEnd(j, md));
      np := np + sgn*N;
      npe := {max(np[i], tiny) for i in 1:nS};
      Hp := Hp + sgn*(Htr + Qh);
      pp := pp - sgn*dpp;
      Tp := if sum(np) > 10*tiny*nS then M.gasTemperature(Hp/sum(npe), pp, npe/sum(npe), sp, kij, md.eos, Tp) else Tf;
      Re_f_max := max(Re_f_max, df.Re); Re_p_max := max(Re_p_max, dp.Re);
      Z_f_min := min(Z_f_min, df.Z); Ma_max := max({Ma_max, df.Ma, dp.Ma});
      condensing := condensing or df.condensing or dp.condensing;
    end for;
    TfN := Tf; pfN := pf; nfN := nf; TpN := Tp; ppN := pp; npN := np; HpN := Hp;
  end gasMarch;

  function gasSweep "One counter-current sweep: feed march against permeate state x, then backward permeate pass"
    extends Modelica.Icons.Function;
    input Real x[:] "Permeate state at nodes 2..n: per node {n_1..n_nS, T, p}";
    input SI.Temperature Tf0;
    input SI.AbsolutePressure pf0;
    input Real nf0[:];
    input SI.Temperature Ts;
    input SI.AbsolutePressure ps;
    input Real ns[size(nf0, 1)];
    input M.Species sp[size(nf0, 1)];
    input Real kij[size(nf0, 1), size(nf0, 1)];
    input Real Q[size(nf0, 1)];
    input Real Ea[size(nf0, 1)];
    input GasModuleData md;
    output Real xnew[size(x, 1)];
    output SI.Temperature Tr;
    output SI.AbsolutePressure pr;
    output Real nr[size(nf0, 1)];
    output SI.Temperature Tperm;
    output SI.AbsolutePressure pperm;
    output Real nperm[size(nf0, 1)];
    output Real Re_f_max;
    output Real Re_p_max;
    output Real Z_f_min;
    output Real Ma_max;
    output Boolean condensing;
  protected
    Integer nS = size(nf0, 1);
    Integer n = md.n;
    Integer w = size(nf0, 1) + 2;
    Real npP[md.n + 1, size(nf0, 1)]; Real TpP[md.n + 1]; Real ppP[md.n + 1];
    Real npNew[md.n + 1, size(nf0, 1)]; Real HpNew[md.n + 1]; Real ppNew[md.n + 1]; Real TpNew[md.n + 1];
    Real Nseg[md.n, size(nf0, 1)]; Real Htr[md.n]; Real Qs[md.n]; Real dpp[md.n]; Real TfP[md.n + 1];
    Real Tf; Real pf; Real nf[size(nf0, 1)]; Real Hf; Real nfe[size(nf0, 1)]; Real npe[size(nf0, 1)];
    Real UAm[size(nf0, 1)]; Real dF[size(nf0, 1)]; Real Cmf[size(nf0, 1)]; Real Cmp[size(nf0, 1)];
    Real hcf[size(nf0, 1)]; Real hcp[size(nf0, 1)]; Real UAh; Real Chf; Real Chp; Real dpf; Real dppj;
    StreamDiag df; StreamDiag dp; Real tiny; Real Hs; Boolean closed; Real Nj[size(nf0, 1)];
  algorithm
    tiny := 1e-14*sum(nf0);
    closed := sum(ns) <= 1e-12*sum(nf0);
    Hs := if closed then 0 else sum(ns)*M.gasEnthalpy(Ts, ps, ns/sum(ns), sp, kij, md.eos);
    for j in 2:n loop
      npP[j, :] := x[(j - 2)*w + 1:(j - 2)*w + nS];
      TpP[j] := min(max(x[(j - 2)*w + nS + 1], 200), 800);
      ppP[j] := max(x[(j - 2)*w + nS + 2], 1);
    end for;
    npP[n + 1, :] := ns;
    ppP[n + 1] := ps;
    TpP[n + 1] := if closed then TpP[n] else Ts;
    // feed march
    Tf := Tf0; pf := pf0; nf := nf0;
    Hf := sum(nf)*M.gasEnthalpy(Tf, pf, nf/sum(nf), sp, kij, md.eos);
    TfP[1] := Tf;
    Re_f_max := 0; Re_p_max := 0; Z_f_min := 1; Ma_max := 0; condensing := false;
    for j in 1:n loop
      (Tf, pf, nf, Hf, Nj, Htr[j], Qs[j], dpp[j], df, dp) := feedSegment(Tf, pf, nf, Hf,
        (if closed and j == n then Tf else TpP[j + 1]), ppP[j + 1], npP[j + 1, :], sp, kij, Q, Ea, md, tiny, isEnd(j, md));
      Nseg[j, :] := Nj;
      TfP[j + 1] := Tf;
      Re_f_max := max(Re_f_max, df.Re); Re_p_max := max(Re_p_max, dp.Re);
      Z_f_min := min(Z_f_min, df.Z); Ma_max := max({Ma_max, df.Ma, dp.Ma});
      condensing := condensing or df.condensing or dp.condensing;
    end for;
    // backward permeate pass from the closed / sweep end
    npNew[n + 1, :] := ns;
    HpNew[n + 1] := Hs;
    ppNew[n + 1] := ps;
    for j in n:-1:1 loop
      npNew[j, :] := npNew[j + 1, :] + Nseg[j, :];
      HpNew[j] := HpNew[j + 1] + Htr[j] + Qs[j];
      ppNew[j] := ppNew[j + 1] - dpp[j];
      npe := {max(npNew[j, i], tiny) for i in 1:nS};
      TpNew[j] := M.gasTemperature(HpNew[j]/sum(npe), ppNew[j], npe/sum(npe), sp, kij, md.eos, TfP[j]);
    end for;
    for j in 2:n loop
      xnew[(j - 2)*w + 1:(j - 2)*w + nS] := npNew[j, :];
      xnew[(j - 2)*w + nS + 1] := TpNew[j];
      xnew[(j - 2)*w + nS + 2] := ppNew[j];
    end for;
    Tr := Tf; pr := pf; nr := nf;
    Tperm := TpNew[1]; pperm := ppNew[1]; nperm := npNew[1, :];
  end gasSweep;

  function gasCounter "Counter-current module: Picard sweeps, then Newton on the fixed point x = G(x)"
    extends Modelica.Icons.Function;
    input SI.Temperature Tf0;
    input SI.AbsolutePressure pf0;
    input Real nf0[:];
    input SI.Temperature Ts;
    input SI.AbsolutePressure ps;
    input Real ns[size(nf0, 1)];
    input M.Species sp[size(nf0, 1)];
    input Real kij[size(nf0, 1), size(nf0, 1)];
    input Real Q[size(nf0, 1)];
    input Real Ea[size(nf0, 1)];
    input GasModuleData md;
    input Real tol;
    input Integer maxIter;
    output SI.Temperature Tr;
    output SI.AbsolutePressure pr;
    output Real nr[size(nf0, 1)];
    output SI.Temperature Tperm;
    output SI.AbsolutePressure pperm;
    output Real nperm[size(nf0, 1)];
    output Real iterations;
    output Real residual;
    output Real Re_f_max;
    output Real Re_p_max;
    output Real Z_f_min;
    output Real Ma_max;
    output Boolean condensing;
  protected
    Integer nS = size(nf0, 1);
    Integer w = size(nf0, 1) + 2;
    Integer nx = (md.n - 1)*(size(nf0, 1) + 2);
    Real x[(md.n - 1)*(size(nf0, 1) + 2)]; Real g[(md.n - 1)*(size(nf0, 1) + 2)];
    Real xt[(md.n - 1)*(size(nf0, 1) + 2)]; Real gt[(md.n - 1)*(size(nf0, 1) + 2)];
    Real r[(md.n - 1)*(size(nf0, 1) + 2)]; Real rt[(md.n - 1)*(size(nf0, 1) + 2)];
    Real dx[(md.n - 1)*(size(nf0, 1) + 2)]; Real sc[(md.n - 1)*(size(nf0, 1) + 2)];
    Real J[(md.n - 1)*(size(nf0, 1) + 2), (md.n - 1)*(size(nf0, 1) + 2)];
    Real d1; Real d2; Real d3; Real d4; Real d5; Real d6[size(nf0, 1)]; Real d7; Real d8; Real d9[size(nf0, 1)];
    Real e1; Real e2; Real e3; Real e4; Boolean b1; Real nrm; Real nrmt; Real lam; Real h; Integer it; Boolean closed;
    Boolean fresh; Integer stalls;
  algorithm
    closed := sum(ns) <= 1e-12*sum(nf0);
    for j in 2:md.n loop
      x[(j - 2)*w + 1:(j - 2)*w + nS] := ns;
      x[(j - 2)*w + nS + 1] := if closed then Tf0 else Ts;
      x[(j - 2)*w + nS + 2] := ps;
      sc[(j - 2)*w + 1:(j - 2)*w + nS] := fill(sum(nf0), nS);
      sc[(j - 2)*w + nS + 1] := 100;
      sc[(j - 2)*w + nS + 2] := max(ps, 1);
    end for;
    // Picard sweeps (fast for the mass balance)
    for k in 1:8 loop
      (g, d1, d2, d6, d4, d5, d9, e1, e2, e3, e4, b1) := gasSweep(x, Tf0, pf0, nf0, Ts, ps, ns, sp, kij, Q, Ea, md);
      for i in 1:nx loop
        x[i] := if mod(i - 1, w) == nS then 0.5*g[i] + 0.5*x[i] else g[i];
      end for;
    end for;
    // Newton on r(x) = x - G(x): finite-difference Jacobian once, then Broyden rank-one updates
    it := 0;
    residual := 1e30;
    (g, d1, d2, d6, d4, d5, d9, e1, e2, e3, e4, b1) := gasSweep(x, Tf0, pf0, nf0, Ts, ps, ns, sp, kij, Q, Ea, md);
    r := (x - g) ./ sc;
    nrm := max(abs(r));
    residual := nrm;
    fresh := false;
    stalls := 0;
    while it < maxIter and residual >= tol loop
      if not fresh and (it == 0 or stalls >= 2) then
        // finite-difference Jacobian (first pass, and again whenever Broyden stops making progress)
        for k in 1:nx loop
          xt := x;
          h := 1e-7*max(abs(x[k]), 1e-3*sc[k]);
          xt[k] := x[k] + h;
          (gt, d1, d2, d6, d4, d5, d9, e1, e2, e3, e4, b1) := gasSweep(xt, Tf0, pf0, nf0, Ts, ps, ns, sp, kij, Q, Ea, md);
          rt := (xt - gt) ./ sc;
          for m in 1:nx loop
            J[m, k] := (rt[m] - r[m])/h;
          end for;
        end for;
        fresh := true;
        stalls := 0;
      end if;
      dx := -Modelica.Math.Matrices.solve(J, r);
      lam := 1;
      for ls in 1:12 loop
        xt := x + lam*dx;
        (gt, d1, d2, d6, d4, d5, d9, e1, e2, e3, e4, b1) := gasSweep(xt, Tf0, pf0, nf0, Ts, ps, ns, sp, kij, Q, Ea, md);
        rt := (xt - gt) ./ sc;
        nrmt := max(abs(rt));
        if nrmt < nrm and nrmt == nrmt then
          break;
        end if;
        lam := lam/2;
      end for;
      if nrmt < nrm and nrmt == nrmt then
        // Broyden update: J += (dr - J ds) ds' / (ds' ds)
        dx := xt - x;
        J := J + outerProduct(rt - r - J*dx, dx)/max(dx*dx, 1e-300);
        stalls := if nrmt > 0.5*nrm then stalls + 1 else 0;
        // (two weak steps in a row trigger a fresh Jacobian)
        fresh := false;
        x := xt;
        r := rt;
        nrm := nrmt;
      elseif fresh then
        // no descent even with a fresh Jacobian: take a damped Picard step to move off the stall
        x := 0.5*x + 0.5*g;
        (g, d1, d2, d6, d4, d5, d9, e1, e2, e3, e4, b1) := gasSweep(x, Tf0, pf0, nf0, Ts, ps, ns, sp, kij, Q, Ea, md);
        r := (x - g) ./ sc;
        nrm := max(abs(r));
        fresh := false;
        stalls := 2;
      else
        stalls := 2;
      end if;
      g := x - r .* sc;
      residual := nrm;
      it := it + 1;
    end while;
    assert(residual <= tol, "GasModules: counter-current solution did not converge (residual " + String(residual) + ")",
      AssertionLevel.warning);
    (g, Tr, pr, nr, Tperm, pperm, nperm, Re_f_max, Re_p_max, Z_f_min, Ma_max, condensing) :=
      gasSweep(x, Tf0, pf0, nf0, Ts, ps, ns, sp, kij, Q, Ea, md);
    iterations := it;
  end gasCounter;

  function cellData "Module data for one cell of the 2-D cross-flow grid"
    extends Modelica.Icons.Function;
    input GasModuleData md;
    input Integer nx;
    output GasModuleData mc;
  algorithm
    mc := GasModuleData(d_o=md.d_o, d_i=md.d_i, n_f=md.n_f/nx, L=md.L, Ac_lu=md.Ac_lu/nx, Ac_sh=md.Ac_sh, dh_sh=md.dh_sh,
      Phi=md.Phi, feedInLumen=md.feedInLumen, counterCurrent=false, eos=md.eos, useFugacity=md.useFugacity,
      denseViscosity=md.denseViscosity, feedFilm=md.feedFilm, permeateFilm=md.permeateFilm, lumenModel=md.lumenModel,
      shellModel=md.shellModel, Sh_lumen_user=md.Sh_lumen_user, Sh_shell_user=md.Sh_shell_user, Sh_shell_min=md.Sh_shell_min,
      frictionModel=md.frictionModel, f_user=md.f_user, k_wall=md.k_wall, T_ref=md.T_ref, n=md.n, d_sh=md.d_sh,
      crossFlowEnds=true, L_end=md.L/md.n,
      crossModel=(if md.crossModel == Cor.CrossFlowTransfer.SameAsAxial then Cor.CrossFlowTransfer.YangCussler else md.crossModel),
      Sh_cross_user=md.Sh_cross_user, shellFactor=md.shellFactor, areaFactor=md.areaFactor,
      dx_cross=Modelica.Constants.pi*md.d_sh/4/nx);
  end cellData;

  function gasCross "Thin module in full cross flow: 2-D grid, shell stream across the bundle, lumen stream along the fibers"
    extends Modelica.Icons.Function;
    input SI.Temperature Tf0;
    input SI.AbsolutePressure pf0;
    input Real nf0[:];
    input SI.Temperature Ts;
    input SI.AbsolutePressure ps;
    input Real ns[size(nf0, 1)];
    input M.Species sp[size(nf0, 1)];
    input Real kij[size(nf0, 1), size(nf0, 1)];
    input Real Q[size(nf0, 1)];
    input Real Ea[size(nf0, 1)];
    input GasModuleData md;
    input Integer nx "Cells across the bundle (shell flow direction)";
    output SI.Temperature Tr;
    output SI.AbsolutePressure pr;
    output Real nr[size(nf0, 1)];
    output SI.Temperature Tperm;
    output SI.AbsolutePressure pperm;
    output Real nperm[size(nf0, 1)];
    output Real Re_f_max;
    output Real Re_p_max;
    output Real Z_f_min;
    output Real Ma_max;
    output Boolean condensing;
  protected
    Integer nS = size(nf0, 1); Integer nz = md.n;
    GasModuleData mc;
    // shell rows (one per z cell) and lumen columns (one per x cell)
    Real Tsh[md.n]; Real psh[md.n]; Real nsh[md.n, size(nf0, 1)]; Real Hsh[md.n];
    Real Tlu[nx]; Real plu[nx]; Real nlu[nx, size(nf0, 1)]; Real Hlu[nx];
    Real Tf; Real pf; Real nf[size(nf0, 1)]; Real Hf; Real Tp; Real pp; Real np[size(nf0, 1)]; Real Hp;
    Real N[size(nf0, 1)]; Real Htr; Real Qh; Real dpp; StreamDiag df; StreamDiag dp; Real tiny; Real npe[size(nf0, 1)];
    Boolean closed; Real Hs; Real Ht; Real nt[size(nf0, 1)]; Real pw;
  algorithm
    mc := cellData(md, nx);
    tiny := 1e-14*sum(nf0);
    closed := sum(ns) <= 1e-12*sum(nf0);
    Hs := if closed then 0 else sum(ns)*M.gasEnthalpy(Ts, ps, ns/sum(ns), sp, kij, md.eos);
    Hf := sum(nf0)*M.gasEnthalpy(Tf0, pf0, nf0/sum(nf0), sp, kij, md.eos);
    // inlet distribution: shell stream equally over the rows, lumen stream equally over the columns
    for j in 1:nz loop
      if md.feedInLumen then
        Tsh[j] := if closed then Tf0 else Ts; psh[j] := ps; nsh[j, :] := ns/nz; Hsh[j] := Hs/nz;
      else
        Tsh[j] := Tf0; psh[j] := pf0; nsh[j, :] := nf0/nz; Hsh[j] := Hf/nz;
      end if;
    end for;
    for i in 1:nx loop
      if md.feedInLumen then
        Tlu[i] := Tf0; plu[i] := pf0; nlu[i, :] := nf0/nx; Hlu[i] := Hf/nx;
      else
        Tlu[i] := if closed then Tf0 else Ts; plu[i] := ps; nlu[i, :] := ns/nx; Hlu[i] := Hs/nx;
      end if;
    end for;
    Re_f_max := 0; Re_p_max := 0; Z_f_min := 1; Ma_max := 0; condensing := false;
    // one sweep: cell (i, j) needs the shell row j after column i-1 and the lumen column i after row j-1
    for i in 1:nx loop
      for j in 1:nz loop
        if md.feedInLumen then
          Tf := Tlu[i]; pf := plu[i]; nf := nlu[i, :]; Hf := Hlu[i]; Tp := Tsh[j]; pp := psh[j]; np := nsh[j, :]; Hp := Hsh[j];
        else
          Tf := Tsh[j]; pf := psh[j]; nf := nsh[j, :]; Hf := Hsh[j]; Tp := Tlu[i]; pp := plu[i]; np := nlu[i, :]; Hp := Hlu[i];
        end if;
        if sum(np) <= 10*tiny*nS then
          Tp := Tf;
        end if;
        (Tf, pf, nf, Hf, N, Htr, Qh, dpp, df, dp) := feedSegment(Tf, pf, nf, Hf, Tp, pp, np, sp, kij, Q, Ea, mc, tiny/nx, true);
        np := np + N;
        Hp := Hp + Htr + Qh;
        pp := pp - dpp;
        npe := {max(np[k], tiny/nx) for k in 1:nS};
        Tp := if sum(np) > 10*tiny*nS/nx then M.gasTemperature(Hp/sum(npe), pp, npe/sum(npe), sp, kij, md.eos, Tp) else Tf;
        if md.feedInLumen then
          Tlu[i] := Tf; plu[i] := pf; nlu[i, :] := nf; Hlu[i] := Hf; Tsh[j] := Tp; psh[j] := pp; nsh[j, :] := np; Hsh[j] := Hp;
        else
          Tsh[j] := Tf; psh[j] := pf; nsh[j, :] := nf; Hsh[j] := Hf; Tlu[i] := Tp; plu[i] := pp; nlu[i, :] := np; Hlu[i] := Hp;
        end if;
        Re_f_max := max(Re_f_max, df.Re); Re_p_max := max(Re_p_max, dp.Re);
        Z_f_min := min(Z_f_min, df.Z); Ma_max := max({Ma_max, df.Ma, dp.Ma});
        condensing := condensing or df.condensing or dp.condensing;
      end for;
    end for;
    // mix the outlets (enthalpy mixing; pressure flow-weighted)
    nt := zeros(nS); Ht := 0; pw := 0;
    for j in 1:nz loop
      nt := nt + nsh[j, :]; Ht := Ht + Hsh[j]; pw := pw + psh[j]*sum(nsh[j, :]);
    end for;
    if md.feedInLumen then
      nperm := nt; pperm := pw/max(sum(nt), 1e-300);
      Tperm := M.gasTemperature(Ht/max(sum(nt), 1e-300), pperm, nt/max(sum(nt), 1e-300), sp, kij, md.eos, Tf0);
    else
      nr := nt; pr := pw/max(sum(nt), 1e-300);
      Tr := M.gasTemperature(Ht/max(sum(nt), 1e-300), pr, nt/max(sum(nt), 1e-300), sp, kij, md.eos, Tf0);
    end if;
    nt := zeros(nS); Ht := 0; pw := 0;
    for i in 1:nx loop
      nt := nt + nlu[i, :]; Ht := Ht + Hlu[i]; pw := pw + plu[i]*sum(nlu[i, :]);
    end for;
    if md.feedInLumen then
      nr := nt; pr := pw/max(sum(nt), 1e-300);
      Tr := M.gasTemperature(Ht/max(sum(nt), 1e-300), pr, nt/max(sum(nt), 1e-300), sp, kij, md.eos, Tf0);
    else
      nperm := nt; pperm := pw/max(sum(nt), 1e-300);
      Tperm := M.gasTemperature(Ht/max(sum(nt), 1e-300), pperm, nt/max(sum(nt), 1e-300), sp, kij, md.eos, Tf0);
    end if;
  end gasCross;

  function gasSolve "Co-current: direct march. Counter-current: successive substitution on the permeate profile"
    extends Modelica.Icons.Function;
    input SI.Temperature Tf0;
    input SI.AbsolutePressure pf0;
    input Real nf0[:];
    input SI.Temperature Ts "Sweep / closed-end temperature";
    input SI.AbsolutePressure ps "Sweep / closed-end pressure";
    input Real ns[size(nf0, 1)] "Sweep flows (zeros = closed end)";
    input M.Species sp[size(nf0, 1)];
    input Real kij[size(nf0, 1), size(nf0, 1)];
    input Real Q[size(nf0, 1)];
    input Real Ea[size(nf0, 1)];
    input GasModuleData md;
    input Real tol = 1e-8 "Scaled residual (flows relative to the feed, T per 100 K)";
    input Integer maxIter = 80;
    input Boolean fullCross = false "Thin module: 2-D cross-flow solver";
    input Integer nx = 10 "Cross-flow cells across the bundle";
    output SI.Temperature Tr "Retentate";
    output SI.AbsolutePressure pr;
    output Real nr[size(nf0, 1)];
    output SI.Temperature Tperm "Permeate outlet";
    output SI.AbsolutePressure pperm;
    output Real nperm[size(nf0, 1)];
    output Real iterations;
    output Real residual;
    output Real Re_f_max;
    output Real Re_p_max;
    output Real Z_f_min;
    output Real Ma_max;
    output Boolean condensing;
  protected
    Boolean closed; Real HpN;
  algorithm
    closed := sum(ns) <= 1e-12*sum(nf0);
    if fullCross then
      (Tr, pr, nr, Tperm, pperm, nperm, Re_f_max, Re_p_max, Z_f_min, Ma_max, condensing) :=
        gasCross(Tf0, pf0, nf0, Ts, ps, ns, sp, kij, Q, Ea, md, nx);
      iterations := 0;
      residual := 0;
    elseif not md.counterCurrent then
      (Tr, pr, nr, Tperm, pperm, nperm, HpN, Re_f_max, Re_p_max, Z_f_min, Ma_max, condensing) :=
        gasMarch(Tf0, pf0, nf0, (if closed then Tf0 else Ts), ps, ns, sp, kij, Q, Ea, md);
      iterations := 0;
      residual := 0;
    else
      (Tr, pr, nr, Tperm, pperm, nperm, iterations, residual, Re_f_max, Re_p_max, Z_f_min, Ma_max, condensing) :=
        gasCounter(Tf0, pf0, nf0, Ts, ps, ns, sp, kij, Q, Ea, md, tol, maxIter);
    end if;
  end gasSolve;

  function gasSolveChannels "Solve the module as parallel shell channels (calculated maldistribution) and mix the outlets"
    extends Modelica.Icons.Function;
    input SI.Temperature Tf0;
    input SI.AbsolutePressure pf0;
    input Real nf0[:];
    input SI.Temperature Ts;
    input SI.AbsolutePressure ps;
    input Real ns[size(nf0, 1)];
    input M.Species sp[size(nf0, 1)];
    input Real kij[size(nf0, 1), size(nf0, 1)];
    input Real Q[size(nf0, 1)];
    input Real Ea[size(nf0, 1)];
    input GasModuleData md;
    input Integer nCh "Number of shell channels";
    input SI.Length wallGap;
    input Real fibersPerCell;
    input Real sigma_user;
    input Boolean fullCross = false;
    input Integer nx = 10;
    output SI.Temperature Tr;
    output SI.AbsolutePressure pr;
    output Real nr[size(nf0, 1)];
    output SI.Temperature Tperm;
    output SI.AbsolutePressure pperm;
    output Real nperm[size(nf0, 1)];
    output Real iterations;
    output Real residual;
    output Real Re_f_max;
    output Real Re_p_max;
    output Real Z_f_min;
    output Real Ma_max;
    output Boolean condensing;
    output Real shellFrac[nCh] "Shell-flow fraction of each channel";
    output Real chPhi[nCh] "Local packing fraction of each channel";
    output Real sigma "Relative packing spread used";
  protected
    Integer nc = nCh; Integer nS = size(nf0, 1); Cor.ChannelLayout ch[nCh];
    Real lumFrac[nCh]; Real fFrac; Real sFrac; GasModuleData mk; Real Z; Real lp[size(nf0, 1)]; Real hd; Boolean liq;
    Real rho; Real mu; Real yS[size(nf0, 1)]; Real TS; Real pS; Real nSh[size(nf0, 1)];
    Real Trk; Real prk; Real nrk[size(nf0, 1)]; Real Tpk; Real ppk; Real npk[size(nf0, 1)]; Real itk; Real rk;
    Real a1; Real a2; Real a3; Real a4; Boolean b1; Real Hr; Real Hp; Real pr_w; Real pp_w; Real fpc;
  algorithm
    // shell stream used for the flow split and the mixing scale: the feed if it is on the shell side, otherwise the
    // permeate (sweep or, for a closed end, a typical permeate estimated from the feed composition)
    if md.feedInLumen then
      nSh := if sum(ns) > 1e-12*sum(nf0) then ns else 0.3*nf0;
      TS := if sum(ns) > 1e-12*sum(nf0) then Ts else Tf0;
      pS := ps;
    else
      nSh := nf0; TS := Tf0; pS := pf0;
    end if;
    yS := nSh/sum(nSh);
    (Z, lp, hd, liq) := M.gasState(TS, pS, yS, sp, kij, md.eos);
    rho := pS*(yS*sp.M)/(Z*HollowFiber.Constants.R*TS);
    mu := M.gasViscosity(TS, yS, sp, pS/(Z*HollowFiber.Constants.R*TS), md.denseViscosity and md.eos == M.EOS.PengRobinson);
    // fibersPerCell <= 0: cell size from molecular lateral mixing with the slowest-diffusing species
    fpc := if fibersPerCell > 0 then fibersPerCell else Cor.mixingCellFibers(min(M.mixtureDiffusivity(TS, pS, yS, sp)),
      sum(nSh)*(yS*sp.M)/rho/md.Ac_sh, md.L, md.Phi, md.d_o);
    (ch, sigma) := Cor.channelLayout(md.n_f, md.d_o, md.d_sh, nCh, wallGap, fpc, sigma_user);
    chPhi := ch.Phi;
    if nc == 1 or fullCross then
      // (the parallel-channel model describes axial shell flow; a cross-flow module is solved on its 2-D grid)
      (Tr, pr, nr, Tperm, pperm, nperm, iterations, residual, Re_f_max, Re_p_max, Z_f_min, Ma_max, condensing) :=
        gasSolve(Tf0, pf0, nf0, Ts, ps, ns, sp, kij, Q, Ea, md, 1e-8, 80, fullCross, nx);
      shellFrac := fill(1/nc, nc);
    else
      shellFrac := Cor.flowSplit(ch.Ac, ch.dh, sum(nSh)*(yS*sp.M)/rho, rho, mu, md.frictionModel, md.f_user);
      lumFrac := ch.n_f/sum(ch.n_f);
      nr := zeros(nS); nperm := zeros(nS); Hr := 0; Hp := 0; pr_w := 0; pp_w := 0;
      iterations := 0; residual := 0; Re_f_max := 0; Re_p_max := 0; Z_f_min := 1; Ma_max := 0; condensing := false;
      for k in 1:nc loop
        fFrac := if md.feedInLumen then lumFrac[k] else shellFrac[k];
        sFrac := if md.feedInLumen then shellFrac[k] else lumFrac[k];
        mk := GasModuleData(d_o=md.d_o, d_i=md.d_i, n_f=ch[k].n_f, L=md.L, Ac_lu=ch[k].n_f*Modelica.Constants.pi*md.d_i^2/4,
          Ac_sh=ch[k].Ac, dh_sh=ch[k].dh, Phi=ch[k].Phi, feedInLumen=md.feedInLumen, counterCurrent=md.counterCurrent,
          eos=md.eos, useFugacity=md.useFugacity, denseViscosity=md.denseViscosity, feedFilm=md.feedFilm,
          permeateFilm=md.permeateFilm, lumenModel=md.lumenModel, shellModel=md.shellModel, Sh_lumen_user=md.Sh_lumen_user,
          Sh_shell_user=md.Sh_shell_user, Sh_shell_min=md.Sh_shell_min, frictionModel=md.frictionModel, f_user=md.f_user,
          k_wall=md.k_wall, T_ref=md.T_ref, n=md.n, d_sh=sqrt(4*ch[k].A/Modelica.Constants.pi), crossFlowEnds=md.crossFlowEnds,
          L_end=md.L_end, crossModel=md.crossModel, Sh_cross_user=md.Sh_cross_user, shellFactor=md.shellFactor,
          areaFactor=md.areaFactor, dx_cross=0);
        (Trk, prk, nrk, Tpk, ppk, npk, itk, rk, a1, a2, a3, a4, b1) :=
          gasSolve(Tf0, pf0, fFrac*nf0, Ts, ps, sFrac*ns, sp, kij, Q, Ea, mk);
        nr := nr + nrk;
        nperm := nperm + npk;
        Hr := Hr + sum(nrk)*M.gasEnthalpy(Trk, prk, nrk/max(sum(nrk), 1e-300), sp, kij, md.eos);
        Hp := Hp + sum(npk)*M.gasEnthalpy(Tpk, ppk, npk/max(sum(npk), 1e-300), sp, kij, md.eos);
        pr_w := pr_w + prk*sum(nrk);
        pp_w := pp_w + ppk*sum(npk);
        iterations := max(iterations, itk);
        residual := max(residual, rk);
        Re_f_max := max(Re_f_max, a1); Re_p_max := max(Re_p_max, a2); Z_f_min := min(Z_f_min, a3); Ma_max := max(Ma_max, a4);
        condensing := condensing or b1;
      end for;
      pr := pr_w/max(sum(nr), 1e-300);
      pperm := pp_w/max(sum(nperm), 1e-300);
      Tr := M.gasTemperature(Hr/max(sum(nr), 1e-300), pr, nr/max(sum(nr), 1e-300), sp, kij, md.eos, Tf0);
      Tperm := M.gasTemperature(Hp/max(sum(nperm), 1e-300), pperm, nperm/max(sum(nperm), 1e-300), sp, kij, md.eos, Tf0);
    end if;
  end gasSolveChannels;

  function lumenEntranceInfo "Entrance-length diagnostics of the stream inside the fibers"
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    input SI.AbsolutePressure p;
    input Real n[:];
    input M.Species sp[size(n, 1)];
    input Real kij[size(n, 1), size(n, 1)];
    input GasModuleData md;
    output Cor.EntranceInfo e;
  protected
    Real y[size(n, 1)]; Real Z; Real lp[size(n, 1)]; Real hd; Boolean liq; Real rho; Real mu; Real lam; Real cpm; Real Dm[size(n, 1)];
    Real Re; Real Sc; Real Pr;
  algorithm
    y := n/max(sum(n), 1e-300);
    (Z, lp, hd, liq) := M.gasState(T, p, y, sp, kij, md.eos);
    rho := p*(y*sp.M)/(Z*HollowFiber.Constants.R*T);
    mu := M.gasViscosity(T, y, sp, p/(Z*HollowFiber.Constants.R*T), false);
    lam := M.gasConductivity(T, y, sp);
    cpm := (y*M.cpIdeal(T, sp))/(y*sp.M);
    Dm := M.mixtureDiffusivity(T, p, y, sp);
    Re := sum(n)*(y*sp.M)/md.Ac_lu*md.d_i/mu;
    Sc := mu/(rho*max(Dm*y, 1e-12));
    Pr := mu*cpm/lam;
    e := Cor.entranceInfo(Re, Sc, Pr, md.d_i, md.L);
  end lumenEntranceInfo;

  // ================================================================= the module
  model GasMembraneModule "Non-isothermal hollow fiber gas/vapour separation module"
    extends HollowFiber.Icons.Module;
    parameter Integer nS = 2 "Number of species" annotation (Dialog(tab="General", group="Gas mixture"));
    parameter M.Species sp[nS] = {M.Data.CO2, M.Data.CH4} "Species (see Media.Data)" annotation (Dialog(tab="General", group="Gas mixture"));
    parameter Real kij[nS, nS] = zeros(nS, nS) "Peng-Robinson binary interaction parameters" annotation (Dialog(tab="Physics", group="Equation of state"));
    parameter M.EOS eos = M.EOS.PengRobinson "Equation of state (Peng-Robinson reduces to ideal gas at low pressure)" annotation (Dialog(tab="Physics", group="Equation of state"));
    parameter Boolean useFugacity = true "Driving force: fugacity difference (true) or partial-pressure difference" annotation (Dialog(tab="Physics", group="Equation of state"));
    parameter Boolean denseViscosity = true "Jossi-Stiel-Thodos dense-gas viscosity correction (Peng-Robinson only)" annotation (Dialog(tab="Physics", group="Equation of state"));
    // geometry
    parameter Boolean specifyFiberCount = false "true: give n_f; false: from shell diameter and packing fraction" annotation (Dialog(tab="General", group="Geometry"));
    parameter SI.Length d_sh = 0.05 "Shell inner diameter" annotation (Dialog(tab="General", group="Geometry"));
    parameter Real Phi = 0.4 "Packing fraction (if specifyFiberCount = false)" annotation (Dialog(tab="General", group="Geometry"));
    parameter Real n_f_user = 1000 "Number of fibers (if specifyFiberCount = true)" annotation (Dialog(tab="General", group="Geometry"));
    parameter SI.Length d_o = 0.5e-3 "Fiber outer diameter" annotation (Dialog(tab="General", group="Geometry"));
    parameter SI.Length d_i = 0.3e-3 "Fiber inner diameter" annotation (Dialog(tab="General", group="Geometry"));
    parameter SI.Length L = 0.3 "Active fiber length" annotation (Dialog(tab="General", group="Geometry"));
    // membrane
    parameter Real Q_GPU[nS] = {100, 4} "Permeance of each species at T_ref, GPU, outer-area basis" annotation (Dialog(tab="General", group="Membrane"));
    parameter Real Ea[nS](each unit="J/mol") = zeros(nS) "Permeance activation energy (Arrhenius)" annotation (Dialog(tab="General", group="Membrane"));
    parameter SI.Temperature T_ref = 298.15 "Reference temperature of Q_GPU" annotation (Dialog(tab="General", group="Membrane"));
    parameter SI.ThermalConductivity k_wall = 0.2 "Fiber wall thermal conductivity" annotation (Dialog(tab="General", group="Membrane"));
    // configuration
    parameter Boolean feedInLumen = true "Feed inside the fibers (bore feed)" annotation (Dialog(tab="General", group="Flow arrangement"));
    parameter Boolean counterCurrent = true "Permeate flows against the feed" annotation (Dialog(tab="General", group="Flow arrangement"));
    parameter Integer n = 40 "Number of segments" annotation (Dialog(tab="Numerics", group="Discretization"));
    // correlations (all overridable)
    parameter Boolean feedFilm = true "Include the feed-side boundary layer (concentration polarization)" annotation (Dialog(tab="Physics", group="Boundary layers (films)"));
    parameter Boolean permeateFilm = true "Include the permeate-side boundary layer" annotation (Dialog(tab="Physics", group="Boundary layers (films)"));
    parameter Cor.LumenTransfer lumenModel = Cor.LumenTransfer.Auto annotation (Dialog(tab="Physics", group="Boundary layers (films)"));
    parameter Cor.ShellTransfer shellModel = Cor.ShellTransfer.Costello annotation (Dialog(tab="Physics", group="Boundary layers (films)"));
    parameter Real Sh_lumen_user = 3.66 annotation (Dialog(tab="Physics", group="Boundary layers (films)"));
    parameter Real Sh_shell_user = 3 annotation (Dialog(tab="Physics", group="Boundary layers (films)"));
    parameter Real Sh_shell_min = 0.5 "Floor on shell Sh/Nu (stagnant or very slow shell flow)" annotation (Dialog(tab="Physics", group="Boundary layers (films)"));
    parameter Cor.Friction frictionModel = Cor.Friction.Auto annotation (Dialog(tab="Physics", group="Pressure drop"));
    parameter Real f_user = 0.02 annotation (Dialog(tab="Physics", group="Pressure drop"));
    // shell-side non-idealities
    parameter Boolean crossFlowEnds = false
      "Cross-flow zones at the shell inlet and outlet ports (shell fluid flows across the fibers there)" annotation (Dialog(tab="Shell side", group="Cross-flow end zones and thin disks"));
    parameter SI.Length endZoneLength = 0.5*d_sh "Length of each end zone (Oh et al. 2025: half the shell diameter); capped at L/2" annotation (Dialog(tab="Shell side", group="Cross-flow end zones and thin disks"));
    parameter Cor.CrossFlowTransfer crossModel = Cor.CrossFlowTransfer.YangCussler
      "Shell-side correlation in the end zones and in full cross flow" annotation (Dialog(tab="Shell side", group="Cross-flow end zones and thin disks"));
    parameter Real Sh_cross_user = 5 "Sherwood/Nusselt number if crossModel = UserConstant" annotation (Dialog(tab="Shell side", group="Cross-flow end zones and thin disks"));
    parameter Real shellTransferFactor = 1 "Empirical maldistribution factor on shell-side Sh and Nu (1 = none)" annotation (Dialog(tab="Shell side", group="Maldistribution"));
    parameter Real effectiveAreaFraction = 1 "Empirical fraction of the membrane area that is active (1 = all)" annotation (Dialog(tab="Shell side", group="Maldistribution"));
    parameter Integer nChannels = 1 "Calculated maldistribution: number of parallel shell channels (1 = uniform shell)" annotation (Dialog(tab="Shell side", group="Maldistribution"));
    parameter SI.Length wallGap = 0 "Clearance between the fiber bundle and the shell wall (bypass)" annotation (Dialog(tab="Shell side", group="Maldistribution"));
    parameter Real fibersPerCell = 1
      "Fibers per statistical cell: 1 = one Voronoi cell per fiber, no lateral mixing (Chen & Hlavacek 1994); <= 0 = from molecular lateral mixing" annotation (Dialog(tab="Shell side", group="Maldistribution"));
    parameter Real sigmaPhi_user = 0 "Relative std. dev. of local packing fraction; 0 = from hard-disk statistics" annotation (Dialog(tab="Shell side", group="Maldistribution"));
    parameter Integer nCross = 10 "Cells across the bundle when the module is solved in full cross flow" annotation (Dialog(tab="Numerics", group="Discretization"));
    final parameter Boolean fullCrossFlow = crossFlowEnds and 2*endZoneLength >= L
      "End zones meet (L <= d_sh with the default zone length): the module is a cross-flow device, solved on a 2-D grid";
    // derived
    final parameter Real n_f = if specifyFiberCount then n_f_user else Phi*d_sh^2/d_o^2;
    final parameter Real Phi_eff = n_f*d_o^2/d_sh^2;
    final parameter SI.Area A_o = n_f*Modelica.Constants.pi*d_o*L "Membrane area, outer";
    final parameter SI.Area Ac_lu = n_f*Modelica.Constants.pi*d_i^2/4;
    final parameter SI.Area Ac_sh = Modelica.Constants.pi*d_sh^2/4 - n_f*Modelica.Constants.pi*d_o^2/4;
    final parameter SI.Length dh_sh = 4*Ac_sh/(n_f*Modelica.Constants.pi*d_o + Modelica.Constants.pi*d_sh)
      "Shell hydraulic diameter (wetted perimeter incl. shell wall)";
    final parameter GasModuleData md = GasModuleData(d_o=d_o, d_i=d_i, n_f=n_f, L=L, Ac_lu=Ac_lu, Ac_sh=Ac_sh,
      dh_sh=dh_sh, Phi=Phi_eff, feedInLumen=feedInLumen, counterCurrent=counterCurrent, eos=eos,
      useFugacity=useFugacity, denseViscosity=denseViscosity, feedFilm=feedFilm, permeateFilm=permeateFilm,
      lumenModel=lumenModel, shellModel=shellModel, Sh_lumen_user=Sh_lumen_user, Sh_shell_user=Sh_shell_user,
      Sh_shell_min=Sh_shell_min, frictionModel=frictionModel, f_user=f_user, k_wall=k_wall, T_ref=T_ref, n=n,
      d_sh=d_sh, crossFlowEnds=crossFlowEnds, L_end=min(endZoneLength, L/2), crossModel=crossModel,
      Sh_cross_user=Sh_cross_user, shellFactor=shellTransferFactor, areaFactor=effectiveAreaFraction, dx_cross=0);
    final parameter Real Q[nS](each unit="mol/(m2.s.Pa)") = Q_GPU*HollowFiber.Constants.GPU;
    MultiGasInlet feedIn(nS=nS) annotation (Placement(transformation(extent={{-110,-10},{-90,10}})));
    MultiGasOutlet retentate(nS=nS) annotation (Placement(transformation(extent={{90,-10},{110,10}})));
    MultiGasInlet sweepIn(nS=nS) "Sweep inlet, or a ClosedEnd" annotation (Placement(transformation(extent={{90,-70},{110,-50}})));
    MultiGasOutlet permeate(nS=nS) annotation (Placement(transformation(extent={{-110,-70},{-90,-50}})));
    // results
    Real iterations;
    Real residual "Shooting residual (scaled)";
    Real stageCut "Permeate / feed molar flow";
    Real recovery[nS] "Fraction of each species fed that leaves in the permeate";
    Real y_perm[nS] "Permeate mole fractions";
    Real y_ret[nS] "Retentate mole fractions";
    Real massBalanceError "max |in - out| / feed";
    Real Re_feed_max;
    Real Re_perm_max;
    Real Z_feed_min "Lowest feed compressibility (1 = ideal gas)";
    Real Ma_max "Highest Mach number in the module";
    Boolean condensing "Condensation predicted somewhere";
    Cor.Regime feedRegime;
    Cor.Regime permRegime;
    Boolean shellCorrelationValid;
    Real energyBalanceError "|H_in - H_out| / (feed molar flow * R * 100 K)";
    Real crossFlowFraction "Fraction of the fiber length in cross-flow end zones";
    Real shellFlowFraction[nChannels] "Shell flow carried by each channel (channel 1 = wall annulus)";
    Real channelPhi[nChannels] "Local packing fraction of each channel (channel 1 = wall annulus)";
    Real sigmaPhi "Relative spread of local packing used";
    Cor.EntranceInfo lumenEntrance "Entrance lengths of the lumen stream (feed or permeate)";
  equation
    (retentate.T, retentate.p, retentate.n, permeate.T, permeate.p, permeate.n, iterations, residual,
      Re_feed_max, Re_perm_max, Z_feed_min, Ma_max, condensing, shellFlowFraction, channelPhi, sigmaPhi) =
      gasSolveChannels(feedIn.T, feedIn.p, feedIn.n, sweepIn.T, sweepIn.p, sweepIn.n, sp, kij, Q, Ea, md,
      nChannels, wallGap, fibersPerCell, sigmaPhi_user, fullCrossFlow, nCross);
    assert(crossFlowEnds or L > d_sh, "GasMembraneModule: L <= d_sh (disk-like module). The shell flow is mostly across the fibers; set crossFlowEnds = true to solve it as a cross-flow device.", AssertionLevel.warning);
    assert(nChannels == 1 or n_f > 50*nChannels, "GasMembraneModule: too few fibers for packing statistics over " + String(nChannels) + " channels.", AssertionLevel.warning);
    assert(not (fullCrossFlow and nChannels > 1), "GasMembraneModule: nChannels > 1 is ignored in full cross flow (the channel model describes axial shell flow).", AssertionLevel.warning);
    crossFlowFraction = if crossFlowEnds then 2*min(endZoneLength, L/2)/L else 0;
    energyBalanceError = abs(sum(feedIn.n)*M.gasEnthalpy(feedIn.T, feedIn.p, feedIn.n/sum(feedIn.n), sp, kij, eos)
      + (if sum(sweepIn.n) > 0 then sum(sweepIn.n)*M.gasEnthalpy(sweepIn.T, sweepIn.p, sweepIn.n/sum(sweepIn.n), sp, kij, eos) else 0)
      - sum(retentate.n)*M.gasEnthalpy(retentate.T, retentate.p, retentate.n/sum(retentate.n), sp, kij, eos)
      - sum(permeate.n)*M.gasEnthalpy(permeate.T, permeate.p, permeate.n/max(sum(permeate.n), 1e-300), sp, kij, eos))
      /(sum(feedIn.n)*HollowFiber.Constants.R*100);
    lumenEntrance = lumenEntranceInfo(if feedInLumen then feedIn.T else permeate.T, if feedInLumen then feedIn.p else permeate.p,
      if feedInLumen then feedIn.n else permeate.n, sp, kij, md);
    assert(not (lumenModel == Cor.LumenTransfer.FullyDeveloped and lumenEntrance.devFrac_mass > 0.3),
      "GasMembraneModule: lumen concentration profile is still developing over more than 30 % of the fiber, but lumenModel = FullyDeveloped underestimates transfer there. Use Auto.", AssertionLevel.warning);
    assert(not (lumenModel == Cor.LumenTransfer.Leveque and lumenEntrance.devFrac_mass < 0.1),
      "GasMembraneModule: lumen flow is fully developed over more than 90 % of the fiber, but lumenModel = Leveque (developing-flow) underestimates transfer there. Use Auto.", AssertionLevel.warning);
    stageCut = sum(permeate.n)/sum(feedIn.n);
    recovery = {permeate.n[i]/max(feedIn.n[i], 1e-30) for i in 1:nS};
    y_perm = permeate.n/max(sum(permeate.n), 1e-30);
    y_ret = retentate.n/sum(retentate.n);
    massBalanceError = max(abs(feedIn.n + sweepIn.n - retentate.n - permeate.n))/sum(feedIn.n);
    feedRegime = Cor.regimeOf(Re_feed_max);
    permRegime = Cor.regimeOf(Re_perm_max);
    shellCorrelationValid = Cor.shellValid(if feedInLumen then Re_perm_max else Re_feed_max, Phi_eff, shellModel);
    assert(energyBalanceError < 1e-4, "GasMembraneModule: energy balance does not close (" + String(energyBalanceError) + ").", AssertionLevel.warning);
    assert(not condensing, "GasMembraneModule: condensation predicted (vapour above saturation or liquid-like EOS root). Gas-phase model not valid there.", AssertionLevel.warning);
    assert(stageCut < 0.95, "GasMembraneModule: stage cut above 0.95; the feed is nearly exhausted and the retentate composition and temperature are ill-conditioned.", AssertionLevel.warning);
    assert(Ma_max < 0.3, "GasMembraneModule: Mach number above 0.3; incompressible-flow pressure-drop formula is inaccurate.", AssertionLevel.warning);
    assert(Z_feed_min > 0.3, "GasMembraneModule: feed is close to liquid-like density (Z < 0.3); Peng-Robinson accuracy is poor near the critical point.", AssertionLevel.warning);
    annotation (Icon(graphics={Rectangle(extent={{-66,-40},{-54,-48}}, lineColor={70,70,70}, fillColor={150,155,160}, fillPattern=FillPattern.Solid), Rectangle(extent={{54,-40},{66,-48}}, lineColor={70,70,70}, fillColor={150,155,160}, fillPattern=FillPattern.Solid), Line(points={{-60,-48},{-60,-60},{-100,-60}}, color={0,127,0}, thickness=0.5), Line(points={{60,-48},{60,-60},{100,-60}}, color={0,127,0}, thickness=0.5), Text(extent={{-80,-62},{80,-96}}, textString="gas", textColor={60,60,60})}), Documentation(info="<html>
<p>Steady, 1-D, discretized hollow fiber module for any gas or vapour mixture.</p>
<ul>
<li>Equation of state: Peng-Robinson (default) or ideal gas. Driving force: fugacity or partial pressure.</li>
<li>Flux of species i per segment: N_i = K_i (f_i,feed - f_i,perm) dA, with 1/K_i = 1/Q_i(T) + feed film + permeate film.</li>
<li>Energy: real-gas enthalpy flows on both sides, heat conduction through the wall, and partial molar enthalpy
carried by the permeating species (this gives Joule-Thomson cooling of the permeate automatically).</li>
<li>Pressure drop: Darcy-Weisbach with the selected friction model (Auto = Churchill, all regimes).</li>
<li>Counter-current flow is solved by Newton shooting on the permeate outlet state; co-current by a direct march.</li>
</ul></html>"));
  end GasMembraneModule;

  annotation (Documentation(info="<html><p>General gas modules. Use <code>ClosedEnd</code> for a permeate side
without sweep (its pressure sets the vacuum or permeate pressure at the closed end).</p></html>"));
end GasModules;
