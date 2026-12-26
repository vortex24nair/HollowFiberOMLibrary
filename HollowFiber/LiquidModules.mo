within HollowFiber;
package LiquidModules "Hollow fiber modules for liquids: direct contact membrane distillation and reverse osmosis"
  extends Modelica.Icons.Package;
  import SI = Modelica.Units.SI;
  import L = HollowFiber.Media.Liquid;
  import Cor = HollowFiber.Correlations;

  // ================================================================= connectors, sources, sinks
  connector LiquidInlet "Aqueous NaCl stream entering a component"
    input SI.AbsolutePressure p;
    input SI.Temperature T;
    input SI.MassFlowRate m "Total mass flow";
    input Real w_s "Salt mass fraction";
    annotation (Icon(graphics={Ellipse(extent={{-100,100},{100,-100}}, lineColor={0,0,255},
      fillColor={0,0,255}, fillPattern=FillPattern.Solid)}));
  end LiquidInlet;

  connector LiquidOutlet "Aqueous NaCl stream leaving a component"
    output SI.AbsolutePressure p;
    output SI.Temperature T;
    output SI.MassFlowRate m;
    output Real w_s;
    annotation (Icon(graphics={Ellipse(extent={{-100,100},{100,-100}}, lineColor={0,0,255},
      fillColor={255,255,255}, fillPattern=FillPattern.Solid)}));
  end LiquidOutlet;

  model LiquidSource "Water or NaCl solution at fixed conditions"
    extends HollowFiber.Icons.Source;
    parameter SI.AbsolutePressure p = 101325;
    parameter SI.Temperature T = 298.15;
    parameter Real w_s = 0 "Salt mass fraction";
    parameter Boolean useVolumeFlow = true;
    parameter SI.VolumeFlowRate V_flow = 1e-5 "Volume flow (if useVolumeFlow)";
    parameter SI.MassFlowRate m_flow = 0.01 "Mass flow (if not useVolumeFlow)";
    LiquidOutlet outlet annotation (Placement(transformation(extent={{90,-10},{110,10}})));
  equation
    outlet.p = p;
    outlet.T = T;
    outlet.w_s = w_s;
    outlet.m = if useVolumeFlow then V_flow*L.rhoSolution(T, w_s) else m_flow;
  end LiquidSource;

  model LiquidSink "Absorbs a liquid stream"
    extends HollowFiber.Icons.Sink;
    LiquidInlet inlet annotation (Placement(transformation(extent={{-110,-10},{-90,10}})));
    SI.VolumeFlowRate V_flow;
  equation
    V_flow = inlet.m/L.rhoSolution(inlet.T, inlet.w_s);
  end LiquidSink;

  // ================================================================= common geometry

  // ================================================================= common geometry
  partial model PartialFiberBundle "Fiber bundle geometry and shell-side options shared by the liquid modules"
    parameter Boolean specifyFiberCount = true annotation (Dialog(tab="General", group="Geometry"));
    parameter Real n_f_user = 19 "Number of fibers (if specifyFiberCount)" annotation (Dialog(tab="General", group="Geometry"));
    parameter SI.Length d_sh = 0.021 "Shell inner diameter" annotation (Dialog(tab="General", group="Geometry"));
    parameter Real Phi = 0.3 "Packing fraction (if not specifyFiberCount)" annotation (Dialog(tab="General", group="Geometry"));
    parameter SI.Length d_o = 2.7e-3 "Fiber outer diameter" annotation (Dialog(tab="General", group="Geometry"));
    parameter SI.Length d_i = 1.8e-3 "Fiber inner diameter" annotation (Dialog(tab="General", group="Geometry"));
    parameter SI.Length Lf = 0.51 "Active fiber length" annotation (Dialog(tab="General", group="Geometry"));
    parameter Boolean feedInLumen = true "Feed inside the fibers; false: feed on the shell side" annotation (Dialog(tab="General", group="Flow arrangement"));
    parameter Boolean counterCurrent = true annotation (Dialog(tab="General", group="Flow arrangement"));
    parameter Integer n = 40 "Segments along the fibers" annotation (Dialog(tab="Numerics", group="Discretization"));
    parameter Cor.LumenTransfer lumenModel = Cor.LumenTransfer.Auto annotation (Dialog(tab="Physics", group="Boundary layers (films)"));
    parameter Cor.ShellTransfer shellModel = Cor.ShellTransfer.Hylle annotation (Dialog(tab="Physics", group="Boundary layers (films)"));
    parameter Real Nu_lumen_user = 3.66 annotation (Dialog(tab="Physics", group="Boundary layers (films)"));
    parameter Real Nu_shell_user = 10 annotation (Dialog(tab="Physics", group="Boundary layers (films)"));
    parameter Cor.Friction frictionModel = Cor.Friction.Auto annotation (Dialog(tab="Physics", group="Pressure drop"));
    parameter Real f_user = 0.02 "Friction factor if frictionModel = UserConstant" annotation (Dialog(tab="Physics", group="Pressure drop"));
    // shell-side non-idealities
    parameter Boolean crossFlowEnds = false
      "Cross-flow zones at the shell inlet and outlet ports (shell fluid flows across the fibers there)" annotation (Dialog(tab="Shell side", group="Cross-flow end zones and thin disks"));
    parameter SI.Length endZoneLength = 0.5*d_sh "Length of each end zone; capped at Lf/2" annotation (Dialog(tab="Shell side", group="Cross-flow end zones and thin disks"));
    parameter Cor.CrossFlowTransfer crossModel = Cor.CrossFlowTransfer.YangCussler
      "Shell-side correlation in the end zones and in full cross flow" annotation (Dialog(tab="Shell side", group="Cross-flow end zones and thin disks"));
    parameter Real Nu_cross_user = 5 "Nusselt/Sherwood number if crossModel = UserConstant" annotation (Dialog(tab="Shell side", group="Cross-flow end zones and thin disks"));
    parameter Real shellTransferFactor = 1 "Empirical maldistribution factor on shell-side Sh and Nu (1 = none)" annotation (Dialog(tab="Shell side", group="Maldistribution"));
    parameter Real effectiveAreaFraction = 1 "Empirical fraction of the membrane area that is active (1 = all)" annotation (Dialog(tab="Shell side", group="Maldistribution"));
    parameter Integer nChannels = 1 "Calculated maldistribution: number of parallel shell channels (1 = uniform shell)" annotation (Dialog(tab="Shell side", group="Maldistribution"));
    parameter SI.Length wallGap = 0 "Clearance between the fiber bundle and the shell wall (bypass)" annotation (Dialog(tab="Shell side", group="Maldistribution"));
    parameter Real fibersPerCell = 1
      "Fibers per statistical cell: 1 = one Voronoi cell per fiber, no lateral mixing (Chen & Hlavacek 1994); <= 0 = from molecular lateral mixing" annotation (Dialog(tab="Shell side", group="Maldistribution"));
    parameter Real sigmaPhi_user = 0 "Relative std. dev. of local packing fraction; 0 = from hard-disk statistics" annotation (Dialog(tab="Shell side", group="Maldistribution"));
    parameter Integer nCross = 10 "Cells across the bundle when the module is solved in full cross flow" annotation (Dialog(tab="Numerics", group="Discretization"));
    final parameter Real n_f = if specifyFiberCount then n_f_user else Phi*d_sh^2/d_o^2;
    final parameter Real Phi_eff = n_f*d_o^2/d_sh^2;
    final parameter SI.Area Ac_lu = n_f*Modelica.Constants.pi*d_i^2/4;
    final parameter SI.Area Ac_sh = Modelica.Constants.pi*d_sh^2/4 - n_f*Modelica.Constants.pi*d_o^2/4;
    final parameter SI.Length dh_sh = 4*Ac_sh/(n_f*Modelica.Constants.pi*d_o + Modelica.Constants.pi*d_sh);
    final parameter SI.Area A_i = n_f*Modelica.Constants.pi*d_i*Lf "Inner membrane area";
    final parameter SI.Area A_o = n_f*Modelica.Constants.pi*d_o*Lf "Outer membrane area";
    final parameter SI.Area A_lm = n_f*Modelica.Constants.pi*(d_o - d_i)/log(d_o/d_i)*Lf "Log-mean membrane area";
    final parameter Boolean fullCrossFlow = crossFlowEnds and 2*endZoneLength >= Lf
      "End zones meet (Lf <= d_sh with the default zone length): solved as a cross-flow device on a 2-D grid";
    final parameter BundleData bd = BundleData(n_f=n_f, d_o=d_o, d_i=d_i, Lf=Lf, Ac_lu=Ac_lu, Ac_sh=Ac_sh, dh_sh=dh_sh,
      Phi=Phi_eff, feedInLumen=feedInLumen, counterCurrent=counterCurrent, n=n, lumenModel=lumenModel, shellModel=shellModel,
      Nu_lumen_user=Nu_lumen_user, Nu_shell_user=Nu_shell_user, frictionModel=frictionModel, f_user=f_user, d_sh=d_sh,
      crossFlowEnds=crossFlowEnds, L_end=min(endZoneLength, Lf/2), crossModel=crossModel, Nu_cross_user=Nu_cross_user,
      shellFactor=shellTransferFactor, areaFactor=effectiveAreaFraction, dx_cross=0);
    Real crossFlowFraction = if crossFlowEnds then 2*min(endZoneLength, Lf/2)/Lf else 0
      "Fraction of the fiber length in cross-flow end zones";
    Real shellFlowFraction[nChannels] "Shell flow carried by each channel (channel 1 = wall annulus)";
    Real channelPhi[nChannels] "Local packing fraction of each channel";
    Real sigmaPhi "Relative spread of local packing used";
    Cor.EntranceInfo lumenEntrance "Entrance lengths of the stream inside the fibers";
  equation
    assert(crossFlowEnds or Lf > d_sh, "Liquid module: Lf <= d_sh (disk-like module). The shell flow is mostly across the fibers; set crossFlowEnds = true to solve it as a cross-flow device.", AssertionLevel.warning);
    assert(nChannels == 1 or n_f > 50*nChannels, "Liquid module: too few fibers for packing statistics over " + String(nChannels) + " channels.", AssertionLevel.warning);
    assert(not (fullCrossFlow and nChannels > 1), "Liquid module: nChannels > 1 is ignored in full cross flow (the channel model describes axial shell flow).", AssertionLevel.warning);
    assert(not (lumenModel == Cor.LumenTransfer.FullyDeveloped and lumenEntrance.devFrac_heat > 0.3),
      "Liquid module: the lumen temperature/concentration profile is still developing over more than 30 % of the fiber, but lumenModel = FullyDeveloped underestimates transfer there. Use Auto.", AssertionLevel.warning);
    assert(not (lumenModel == Cor.LumenTransfer.Leveque and lumenEntrance.devFrac_heat < 0.1),
      "Liquid module: the lumen flow is thermally developed over more than 90 % of the fiber, but lumenModel = Leveque (developing flow) overestimates the late part. Use Auto.", AssertionLevel.warning);
  end PartialFiberBundle;

  record BundleData
    extends Modelica.Icons.Record;
    Real n_f; SI.Length d_o; SI.Length d_i; SI.Length Lf; SI.Area Ac_lu; SI.Area Ac_sh; SI.Length dh_sh; Real Phi;
    Boolean feedInLumen; Boolean counterCurrent; Integer n;
    Cor.LumenTransfer lumenModel; Cor.ShellTransfer shellModel; Real Nu_lumen_user; Real Nu_shell_user;
    Cor.Friction frictionModel;
    Real f_user;
    SI.Length d_sh;
    Boolean crossFlowEnds;
    SI.Length L_end;
    Cor.CrossFlowTransfer crossModel;
    Real Nu_cross_user;
    Real shellFactor;
    Real areaFactor;
    Real dx_cross "2-D cross-flow cell: shell flow path per cell (0 = axial module)";
  end BundleData;

  function isEnd "true if segment j lies in a cross-flow end zone"
    extends Modelica.Icons.Function;
    input Integer j;
    input BundleData bd;
    output Boolean e;
  protected
    Real z;
  algorithm
    z := (j - 0.5)*bd.Lf/bd.n;
    e := bd.crossFlowEnds and (z < bd.L_end or z > bd.Lf - bd.L_end);
  end isEnd;

  function channelBundle "Bundle data of one parallel shell channel"
    extends Modelica.Icons.Function;
    input BundleData bd;
    input Cor.ChannelLayout ch;
    output BundleData b;
  algorithm
    b := BundleData(n_f=ch.n_f, d_o=bd.d_o, d_i=bd.d_i, Lf=bd.Lf, Ac_lu=ch.n_f*Modelica.Constants.pi*bd.d_i^2/4, Ac_sh=ch.Ac,
      dh_sh=ch.dh, Phi=ch.Phi, feedInLumen=bd.feedInLumen, counterCurrent=bd.counterCurrent, n=bd.n, lumenModel=bd.lumenModel,
      shellModel=bd.shellModel, Nu_lumen_user=bd.Nu_lumen_user, Nu_shell_user=bd.Nu_shell_user, frictionModel=bd.frictionModel,
      f_user=bd.f_user, d_sh=sqrt(4*ch.A/Modelica.Constants.pi), crossFlowEnds=bd.crossFlowEnds, L_end=bd.L_end,
      crossModel=bd.crossModel, Nu_cross_user=bd.Nu_cross_user, shellFactor=bd.shellFactor, areaFactor=bd.areaFactor,
      dx_cross=bd.dx_cross);
  end channelBundle;

  function cellBundle "Bundle data of one cell of the 2-D cross-flow grid (one column of fibers, one row of shell flow)"
    extends Modelica.Icons.Function;
    input BundleData bd;
    input Integer nx;
    output BundleData b;
  algorithm
    b := BundleData(n_f=bd.n_f/nx, d_o=bd.d_o, d_i=bd.d_i, Lf=bd.Lf, Ac_lu=bd.Ac_lu/nx, Ac_sh=bd.Ac_sh, dh_sh=bd.dh_sh,
      Phi=bd.Phi, feedInLumen=bd.feedInLumen, counterCurrent=false, n=bd.n, lumenModel=bd.lumenModel,
      shellModel=bd.shellModel, Nu_lumen_user=bd.Nu_lumen_user, Nu_shell_user=bd.Nu_shell_user, frictionModel=bd.frictionModel,
      f_user=bd.f_user, d_sh=bd.d_sh, crossFlowEnds=true, L_end=bd.Lf/bd.n,
      crossModel=(if bd.crossModel == Cor.CrossFlowTransfer.SameAsAxial then Cor.CrossFlowTransfer.YangCussler else bd.crossModel),
      Nu_cross_user=bd.Nu_cross_user, shellFactor=bd.shellFactor, areaFactor=bd.areaFactor,
      dx_cross=Modelica.Constants.pi*bd.d_sh/4/nx);
  end cellBundle;

  function liquidSide "Heat and salt film coefficients and friction of one side"
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    input Real w_s;
    input SI.MassFlowRate m;
    input BundleData bd;
    input Boolean isLumen;
    input Boolean inEnd = false "Segment in a cross-flow end zone (or a 2-D cross-flow cell)";
    output Real h(unit="W/(m2.K)");
    output Real k(unit="m/s") "Salt mass transfer coefficient";
    output Real dpdz(unit="Pa/m") "Pressure gradient along this side's flow path";
    output Real Re;
  protected
    Real rho; Real mu; Real lam; Real cp; Real dh; Real Ac; Real G; Real Pr; Real Sc; Real Nu; Real Sh; Real f; Real dL;
    Boolean cross; Real uc; Real fac; Real D; Real Tc = min(max(T, 274), 372) "property temperature, kept in the fit range";
  algorithm
    rho := L.rhoSolution(Tc, w_s);
    mu := L.muSolution(Tc, w_s);
    lam := L.lamWater(Tc);
    cp := L.cpSolution(Tc, w_s);
    D := L.D_NaCl(Tc);
    dh := if isLumen then bd.d_i else bd.dh_sh;
    Ac := if isLumen then bd.Ac_lu else bd.Ac_sh;
    G := m/Ac;
    Re := G*dh/mu;
    Pr := mu*cp/lam;
    Sc := mu/(rho*D);
    dL := dh/bd.Lf;
    cross := (not isLumen) and inEnd and bd.crossModel <> Cor.CrossFlowTransfer.SameAsAxial;
    fac := if isLumen then 1 else bd.shellFactor;
    if isLumen then
      Nu := Cor.lumenNumber(Re, Pr, dL, bd.lumenModel, bd.Nu_lumen_user);
      Sh := Cor.lumenNumber(Re, Sc, dL, bd.lumenModel, bd.Nu_lumen_user);
      h := Nu*lam/dh;
      k := Sh*D/dh;
    elseif cross then
      // flow across the fibers through the frontal area d_sh x (end-zone length, or Lf when the zones meet)
      uc := m/rho/max(bd.d_sh*(if bd.dx_cross > 0 then bd.L_end elseif 2*bd.L_end >= bd.Lf*(1 - 1e-9) then bd.Lf
        else bd.L_end), 1e-12);
      Re := rho*uc*bd.d_o/mu;
      Nu := Cor.crossNumber(Re, Pr, bd.crossModel, bd.Nu_cross_user, 0.5, bd.Phi);
      Sh := Cor.crossNumber(Re, Sc, bd.crossModel, bd.Nu_cross_user, 0.5, bd.Phi);
      h := fac*Nu*lam/bd.d_o;
      k := fac*Sh*D/bd.d_o;
    else
      Nu := Cor.shellNumber(Re, Pr, bd.Phi, dL, bd.shellModel, bd.Nu_shell_user, 0.5);
      Sh := Cor.shellNumber(Re, Sc, bd.Phi, dL, bd.shellModel, bd.Nu_shell_user, 0.5);
      h := fac*Nu*lam/dh;
      k := fac*Sh*D/dh;
    end if;
    if cross and bd.dx_cross > 0 then
      dpdz := Cor.ergunGradient(uc, 1 - bd.Phi, bd.d_o, rho, mu);
    else
      f := Cor.frictionFactor(Re, bd.frictionModel, bd.f_user);
      dpdz := f/dh*G^2/(2*rho);
    end if;
  end liquidSide;

  function hLiquid "Specific enthalpy of the solution relative to 0 degC (integral of cp, 3-point Gauss)"
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    input Real w;
    output Real h(unit="J/kg");
  protected
    Real a = 273.15; Real m; Real r;
  algorithm
    m := 0.5*(T + a);
    r := 0.5*(T - a);
    h := r*(5/9*L.cpSolution(m - r*sqrt(0.6), w) + 8/9*L.cpSolution(m, w) + 5/9*L.cpSolution(m + r*sqrt(0.6), w));
  end hLiquid;

  function TLiquid "Temperature from specific enthalpy (Newton)"
    extends Modelica.Icons.Function;
    input Real h(unit="J/kg");
    input Real w;
    input SI.Temperature Tguess;
    output SI.Temperature T;
  algorithm
    T := Tguess;
    for it in 1:20 loop
      T := T - (hLiquid(T, w) - h)/L.cpSolution(T, w);
    end for;
  end TLiquid;

  function lumenEntranceInfo "Entrance-length diagnostics of the liquid inside the fibers"
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    input Real w;
    input SI.MassFlowRate m;
    input BundleData bd;
    output Cor.EntranceInfo e;
  protected
    Real mu; Real rho;
  algorithm
    mu := L.muSolution(T, w);
    rho := L.rhoSolution(T, w);
    e := Cor.entranceInfo(m/bd.Ac_lu*bd.d_i/mu, mu/(rho*L.D_NaCl(T)), mu*L.cpSolution(T, w)/L.lamWater(T), bd.d_i, bd.Lf);
  end lumenEntranceInfo;

  function shellSplit "Shell flow fractions of the parallel channels (equal pressure gradient)"
    extends Modelica.Icons.Function;
    input Cor.ChannelLayout ch[:];
    input SI.Temperature T;
    input Real w;
    input SI.MassFlowRate m;
    input BundleData bd;
    output Real frac[size(ch, 1)];
  protected
    Real rho;
  algorithm
    rho := L.rhoSolution(T, w);
    frac := Cor.flowSplit(ch.Ac, ch.dh, m/rho, rho, L.muSolution(T, w), bd.frictionModel, bd.f_user);
  end shellSplit;

  // ================================================================= DCMD
  type Tortuosity = enumeration(
      MackieMeares "tau = (2 - eps)^2 / eps",
      Hylle2 "tau = eps / (1 - (1 - eps)^(1/3))  (best in Hylle et al. 2023)",
      InverseSqrt "tau = 1/sqrt(eps)",
      Inverse "tau = 1/eps",
      UserConstant "tau = user value")
    "Pore tortuosity model";

  type MembraneConductivity = enumeration(
      Parallel "k_m = (1 - eps) k_polymer + eps k_air  (best in Hylle et al. 2023)",
      Series "1/k_m = (1 - eps)/k_polymer + eps/k_air",
      UserConstant "k_m = user value")
    "Effective membrane thermal conductivity model";

  record MDData
    extends Modelica.Icons.Record;
    Real eps_p; SI.Length r_pore; Real tau; SI.Length delta; SI.ThermalConductivity k_m; SI.AbsolutePressure p_pore;
    Boolean feedCP "Salt concentration polarization on the feed side";
    Real C_factor "Multiplier on the membrane distillation coefficient";
  end MDData;

  function dcmdLocal "Local DCMD solution: membrane surface temperatures, flux and heat (per unit log-mean area)"
    extends Modelica.Icons.Function;
    input SI.Temperature Tf;
    input Real wf;
    input SI.Temperature Tp;
    input Real hf "Feed film coefficient";
    input Real hp "Permeate film coefficient";
    input Real kf "Feed salt mass transfer coefficient";
    input Real af "Feed-side area / log-mean area";
    input Real ap "Permeate-side area / log-mean area";
    input MDData d;
    output Real J(unit="kg/(m2.s)") "Vapour flux on the log-mean area";
    output Real q(unit="W/m2") "Total heat flux on the log-mean area";
    output SI.Temperature Tfm;
    output SI.Temperature Tpm;
    output Real C(unit="kg/(m2.s.Pa)");
  protected
    Real x[2]; Real r[2]; Real rt[2]; Real Jm[2, 2]; Real xt[2]; Real hh; Real Jx; Real qx; Real Cx; Real wfm;
  algorithm
    x := {Tf - 0.3*(Tf - Tp), Tp + 0.3*(Tf - Tp)};
    for it in 1:40 loop
      (r, Jx, qx, Cx, wfm) := dcmdResidual(x, Tf, wf, Tp, hf, hp, kf, af, ap, d);
      if max(abs(r)) < 1e-9 then
        break;
      end if;
      for k in 1:2 loop
        xt := x;
        hh := 1e-6;
        xt[k] := x[k] + hh;
        (rt, Jx, qx, Cx, wfm) := dcmdResidual(xt, Tf, wf, Tp, hf, hp, kf, af, ap, d);
        Jm[:, k] := (rt - r)/hh;
      end for;
      x := x - Modelica.Math.Matrices.solve(Jm, r);
      x := {min(max(x[1], Tp), Tf), min(max(x[2], Tp), Tf)};
    end for;
    (r, J, q, C, wfm) := dcmdResidual(x, Tf, wf, Tp, hf, hp, kf, af, ap, d);
    Tfm := x[1];
    Tpm := x[2];
  end dcmdLocal;

  function dcmdResidual "Heat balances at both membrane surfaces (scaled by the film conductances)"
    extends Modelica.Icons.Function;
    input Real x[2] "{T_fm, T_pm}";
    input SI.Temperature Tf;
    input Real wf;
    input SI.Temperature Tp;
    input Real hf;
    input Real hp;
    input Real kf;
    input Real af;
    input Real ap;
    input MDData d;
    output Real r[2];
    output Real J;
    output Real q;
    output Real C;
    output Real wfm;
  protected
    Real Tm; Real CK; Real CM; Real pvf; Real pvp; Real pa1; Real pa2; Real pal; Real Dp; constant Real Mw = 0.018015;
  algorithm
    Tm := 0.5*(x[1] + x[2]);
    CK := 2/3*d.eps_p*d.r_pore/(d.tau*d.delta)*sqrt(8*Mw/(Modelica.Constants.pi*HollowFiber.Constants.R*Tm));
    pvp := HollowFiber.Functions.psat(x[2]);
    // first estimate of flux for the polarized wall concentration
    wfm := wf;
    for k in 1:3 loop
      pvf := L.waterActivity(wfm)*HollowFiber.Functions.psat(x[1]);
      pa1 := max(d.p_pore - pvf, 1);
      pa2 := max(d.p_pore - pvp, 1);
      pal := if abs(pa1 - pa2) < 1e-6 then pa1 else (pa1 - pa2)/log(pa1/pa2);
      Dp := 1.895e-5*Tm^2.072 "p*D_va in Pa m2/s";
      CM := d.eps_p/(d.tau*d.delta)*Dp/pal*Mw/(HollowFiber.Constants.R*Tm);
      C := d.C_factor/(1/CK + 1/CM);
      J := C*(pvf - pvp);
      wfm := if d.feedCP then min(wf*exp(J/(L.rhoSolution(x[1], wf)*kf)), 0.25) else wf;
    end for;
    q := J*L.hfg(Tm) + d.k_m/d.delta*(x[1] - x[2]);
    r[1] := (hf*af*(Tf - x[1]) - q)/(hf*af);
    r[2] := (hp*ap*(x[2] - Tp) - q)/(hp*ap);
  end dcmdResidual;

  function dcmdRate "Local vapour flux and enthalpy flux (per unit log-mean area) between the two bulk streams"
    extends Modelica.Icons.Function;
    input SI.Temperature Tf; input Real wf; input SI.MassFlowRate mf;
    input SI.Temperature Tp; input SI.MassFlowRate mp;
    input BundleData bd; input MDData d; input Boolean inEnd;
    output Real J(unit="kg/(m2.s)");
    output Real E(unit="W/m2") "Enthalpy flux: latent + conduction + sensible enthalpy of the vapour";
    output Real qlat(unit="W/m2");
    output Real tpc;
    output Real q(unit="W/m2") "Heat flux (latent + conduction)";
    output Real Ref; output Real Rep;
  protected
    Real af; Real ap; Real hf; Real kf; Real gf; Real hp; Real kp; Real gp; Real Tfm; Real Tpm; Real C;
  algorithm
    af := (if bd.feedInLumen then bd.d_i else bd.d_o)/((bd.d_o - bd.d_i)/log(bd.d_o/bd.d_i));
    ap := (if bd.feedInLumen then bd.d_o else bd.d_i)/((bd.d_o - bd.d_i)/log(bd.d_o/bd.d_i));
    (hf, kf, gf, Ref) := liquidSide(Tf, wf, mf, bd, bd.feedInLumen, inEnd);
    (hp, kp, gp, Rep) := liquidSide(Tp, 0, max(mp, 1e-9), bd, not bd.feedInLumen, inEnd);
    (J, q, Tfm, Tpm, C) := dcmdLocal(Tf, wf, Tp, hf, hp, kf, af, ap, d);
    E := q + J*hLiquid(Tfm, 0);
    qlat := J*L.hfg(0.5*(Tfm + Tpm));
    tpc := (Tfm - Tpm)/max(Tf - Tp, 1e-6);
  end dcmdRate;

  function dcmdCell "Heat and vapour transfer over one area element: Heun (2nd order) sub-steps, epsilon-NTU safety cap"
    extends Modelica.Icons.Function;
    input SI.Temperature Tf; input SI.MassFlowRate mf; input Real ms "Salt flow, feed";
    input SI.Temperature Tp; input SI.MassFlowRate mp;
    input BundleData bd; input MDData d;
    input Real dAlm "Log-mean membrane area of the element";
    input Real sgn "+1: permeate flows with the feed; -1: against (state given at the feed-inlet side)";
    input Boolean inEnd;
    output SI.Temperature TfOut; output SI.MassFlowRate mfOut; output SI.Temperature TpOut; output SI.MassFlowRate mpOut;
    output Real Jseg(unit="kg/s"); output Real Eseg(unit="W") "Enthalpy moved from feed to permeate";
    output Real Qlat(unit="W"); output Real TPCsum; output Real Ref; output Real Rep;
  protected
    Real Hf; Real Hp; Integer m; Real dA; Real J0; Real E0; Real ql0; Real t0; Real q0; Real J1; Real E1; Real ql1; Real t1; Real q1;
    Real Hf1; Real Hp1; Real mf1; Real mp1; Real Tf1; Real Tp1; Real Cf; Real Cp; Real Cmin; Real Cr; Real NTU; Real eps; Real lim;
    Real Jm; Real Em; Real a; Real b;
  algorithm
    TfOut := Tf; mfOut := mf; TpOut := Tp; mpOut := mp;
    Hf := mf*hLiquid(Tf, ms/mf);
    Hp := mp*hLiquid(Tp, 0);
    Jseg := 0; Eseg := 0; Qlat := 0; TPCsum := 0;
    (J0, E0, ql0, t0, q0, Ref, Rep) := dcmdRate(Tf, ms/mf, mf, Tp, mp, bd, d, inEnd);
    Cmin := min(mf*L.cpSolution(Tf, ms/mf), max(mp, 1e-9)*L.cpWater(Tp));
    // sub-steps from the element NTU: Heun is accurate to ~NTU^2/12 per step
    m := integer(min(max(ceil(q0*dAlm/max(abs(Tf - Tp), 1e-6)/max(Cmin, 1e-12)/0.1), 1), 400));
    dA := dAlm/m;
    for s in 1:m loop
      if s > 1 then
        (J0, E0, ql0, t0, q0, a, b) := dcmdRate(TfOut, ms/mfOut, mfOut, TpOut, mpOut, bd, d, inEnd);
      end if;
      // predictor (explicit Euler)
      Hf1 := Hf - E0*dA; mf1 := mfOut - J0*dA; Hp1 := Hp + sgn*E0*dA; mp1 := mpOut + sgn*J0*dA;
      Tf1 := TLiquid(Hf1/mf1, ms/mf1, TfOut);
      Tp1 := TLiquid(Hp1/max(mp1, 1e-9), 0, TpOut);
      (J1, E1, ql1, t1, q1, a, b) := dcmdRate(Tf1, ms/mf1, mf1, Tp1, mp1, bd, d, inEnd);
      // corrector: trapezoidal mean of the rates; if the predictor crossed the temperatures (unresolved element),
      // fall back to the epsilon-NTU-capped start rate
      if (Tf1 - Tp1)*(TfOut - TpOut) > 0 then
        Jm := 0.5*(J0 + J1); Em := 0.5*(E0 + E1);
        Qlat := Qlat + 0.5*(ql0 + ql1)*dA; TPCsum := TPCsum + 0.5*(t0 + t1)/m;
      else
        Cf := mfOut*L.cpSolution(TfOut, ms/mfOut);
        Cp := max(mpOut, 1e-12)*L.cpWater(TpOut);
        Cmin := min(Cf, Cp);
        Cr := Cmin/max(Cf, Cp);
        NTU := q0*dA/max(abs(TfOut - TpOut), 1e-9)/Cmin;
        eps := (1 - exp(-NTU*(1 + Cr)))/(1 + Cr);
        lim := if q0*dA > 0 then min(1, eps*Cmin*abs(TfOut - TpOut)/(q0*dA)) else 1;
        Jm := lim*J0; Em := lim*E0;
        Qlat := Qlat + lim*ql0*dA; TPCsum := TPCsum + t0/m;
      end if;
      Hf := Hf - Em*dA;
      mfOut := mfOut - Jm*dA;
      Hp := Hp + sgn*Em*dA;
      mpOut := mpOut + sgn*Jm*dA;
      TfOut := TLiquid(Hf/mfOut, ms/mfOut, TfOut);
      TpOut := TLiquid(Hp/max(mpOut, 1e-9), 0, TpOut);
      Jseg := Jseg + Jm*dA;
      Eseg := Eseg + Em*dA;
    end for;
  end dcmdCell;

  function dcmdMarch "March DCMD from the feed inlet"
    extends Modelica.Icons.Function;
    input SI.Temperature Tf0;
    input SI.AbsolutePressure pf0;
    input SI.MassFlowRate mf0;
    input Real wf0;
    input SI.Temperature Tp0 "Permeate at the feed-inlet end";
    input SI.AbsolutePressure pp0;
    input SI.MassFlowRate mp0;
    input BundleData bd;
    input MDData d;
    output SI.Temperature TfN;
    output SI.AbsolutePressure pfN;
    output SI.MassFlowRate mfN;
    output Real wfN;
    output SI.Temperature TpN;
    output SI.AbsolutePressure ppN;
    output SI.MassFlowRate mpN;
    output Real Jtot(unit="kg/s");
    output Real Qtot(unit="W");
    output Real Qlat(unit="W");
    output Real TPC "Mean temperature polarization coefficient";
    output Real Re_f_max;
    output Real Re_p_max;
  protected
    Real Tf; Real pf; Real mf; Real ms; Real Tp; Real pp; Real mp; Real hf; Real kf; Real gf; Real Ref; Real hp; Real kp; Real gp; Real Rep;
    Real dAlm; Real dz; Real sgn; Real Jj; Real Ej; Real Qj; Real Tj; Boolean e;
  algorithm
    sgn := if bd.counterCurrent then -1 else 1;
    dz := bd.Lf/bd.n;
    dAlm := bd.areaFactor*bd.n_f*Modelica.Constants.pi*(bd.d_o - bd.d_i)/log(bd.d_o/bd.d_i)*dz;
    Tf := Tf0; pf := pf0; mf := mf0; ms := mf0*wf0;
    Tp := Tp0; pp := pp0; mp := mp0;
    Jtot := 0; Qtot := 0; Qlat := 0; TPC := 0; Re_f_max := 0; Re_p_max := 0;
    for j in 1:bd.n loop
      e := isEnd(j, bd);
      (hf, kf, gf, Ref) := liquidSide(Tf, ms/mf, mf, bd, bd.feedInLumen, e);
      (hp, kp, gp, Rep) := liquidSide(Tp, 0, max(mp, 1e-9), bd, not bd.feedInLumen, e);
      (Tf, mf, Tp, mp, Jj, Ej, Qj, Tj, Ref, Rep) := dcmdCell(Tf, mf, ms, Tp, mp, bd, d, dAlm, sgn, e);
      Jtot := Jtot + Jj;
      Qtot := Qtot + Ej;
      Qlat := Qlat + Qj;
      TPC := TPC + Tj/bd.n;
      pf := pf - gf*dz;
      pp := pp - sgn*gp*dz;
      Re_f_max := max(Re_f_max, Ref);
      Re_p_max := max(Re_p_max, Rep);
    end for;
    TfN := Tf; pfN := pf; mfN := mf; wfN := ms/mf; TpN := Tp; ppN := pp; mpN := mp;
  end dcmdMarch;

  function dcmdCross "DCMD module in full cross flow: 2-D grid, shell stream across the bundle, lumen stream along the fibers"
    extends Modelica.Icons.Function;
    input SI.Temperature Tf0; input SI.AbsolutePressure pf0; input SI.MassFlowRate mf0; input Real wf0;
    input SI.Temperature Tpi; input SI.AbsolutePressure ppi; input SI.MassFlowRate mpi;
    input BundleData bd; input MDData d; input Integer nx;
    output SI.Temperature TfN; output SI.AbsolutePressure pfN; output SI.MassFlowRate mfN; output Real wfN;
    output SI.Temperature Tpo; output SI.AbsolutePressure ppo; output SI.MassFlowRate mpo;
    output Real Jtot; output Real Qtot; output Real Qlat; output Real TPC; output Real Re_f_max; output Real Re_p_max;
  protected
    Integer nz = bd.n; BundleData bc;
    Real Tsh[bd.n]; Real msh[bd.n]; Real ssh[bd.n]; Real psh[bd.n];
    Real Tlu[nx]; Real mlu[nx]; Real slu[nx]; Real plu[nx];
    Real Tf; Real mf; Real sf; Real Tp; Real mp; Real Jj; Real Ej; Real Qj; Real Tj; Real Ref; Real Rep; Real dAlm;
    Real hf; Real kf; Real gf; Real hp; Real kp; Real gp; Real Hs; Real M; Real S; Real pw;
  algorithm
    bc := cellBundle(bd, nx);
    dAlm := bd.areaFactor*bd.n_f/nx*Modelica.Constants.pi*(bd.d_o - bd.d_i)/log(bd.d_o/bd.d_i)*bd.Lf/nz;
    for j in 1:nz loop
      if bd.feedInLumen then
        Tsh[j] := Tpi; msh[j] := mpi/nz; ssh[j] := 0; psh[j] := ppi;
      else
        Tsh[j] := Tf0; msh[j] := mf0/nz; ssh[j] := mf0*wf0/nz; psh[j] := pf0;
      end if;
    end for;
    for i in 1:nx loop
      if bd.feedInLumen then
        Tlu[i] := Tf0; mlu[i] := mf0/nx; slu[i] := mf0*wf0/nx; plu[i] := pf0;
      else
        Tlu[i] := Tpi; mlu[i] := mpi/nx; slu[i] := 0; plu[i] := ppi;
      end if;
    end for;
    Jtot := 0; Qtot := 0; Qlat := 0; TPC := 0; Re_f_max := 0; Re_p_max := 0;
    for i in 1:nx loop
      for j in 1:nz loop
        if bd.feedInLumen then
          Tf := Tlu[i]; mf := mlu[i]; sf := slu[i]; Tp := Tsh[j]; mp := msh[j];
        else
          Tf := Tsh[j]; mf := msh[j]; sf := ssh[j]; Tp := Tlu[i]; mp := mlu[i];
        end if;
        (hf, kf, gf, Ref) := liquidSide(Tf, sf/mf, mf, bc, bd.feedInLumen, true);
        (hp, kp, gp, Rep) := liquidSide(Tp, 0, max(mp, 1e-9), bc, not bd.feedInLumen, true);
        (Tf, mf, Tp, mp, Jj, Ej, Qj, Tj, Ref, Rep) := dcmdCell(Tf, mf, sf, Tp, mp, bc, d, dAlm, 1, true);
        if bd.feedInLumen then
          Tlu[i] := Tf; mlu[i] := mf; plu[i] := plu[i] - gf*bd.Lf/nz;
          Tsh[j] := Tp; msh[j] := mp; psh[j] := psh[j] - gp*bc.dx_cross;
        else
          Tsh[j] := Tf; msh[j] := mf; psh[j] := psh[j] - gf*bc.dx_cross;
          Tlu[i] := Tp; mlu[i] := mp; plu[i] := plu[i] - gp*bd.Lf/nz;
        end if;
        Jtot := Jtot + Jj; Qtot := Qtot + Ej; Qlat := Qlat + Qj; TPC := TPC + Tj/(nx*nz);
        Re_f_max := max(Re_f_max, Ref); Re_p_max := max(Re_p_max, Rep);
      end for;
    end for;
    // mix outlets: mass, salt, enthalpy; pressure flow-weighted
    M := 0; S := 0; Hs := 0; pw := 0;
    for j in 1:nz loop
      M := M + msh[j]; S := S + ssh[j]; Hs := Hs + msh[j]*hLiquid(Tsh[j], ssh[j]/max(msh[j], 1e-300)); pw := pw + psh[j]*msh[j];
    end for;
    if bd.feedInLumen then
      mpo := M; Tpo := TLiquid(Hs/M, 0, Tpi); ppo := pw/M;
    else
      mfN := M; wfN := S/M; TfN := TLiquid(Hs/M, S/M, Tf0); pfN := pw/M;
    end if;
    M := 0; S := 0; Hs := 0; pw := 0;
    for i in 1:nx loop
      M := M + mlu[i]; S := S + slu[i]; Hs := Hs + mlu[i]*hLiquid(Tlu[i], slu[i]/max(mlu[i], 1e-300)); pw := pw + plu[i]*mlu[i];
    end for;
    if bd.feedInLumen then
      mfN := M; wfN := S/M; TfN := TLiquid(Hs/M, S/M, Tf0); pfN := pw/M;
    else
      mpo := M; Tpo := TLiquid(Hs/M, 0, Tpi); ppo := pw/M;
    end if;
  end dcmdCross;

  function dcmdSolve "Co-current: direct march. Counter-current: Newton shooting on the permeate outlet T and flow"
    extends Modelica.Icons.Function;
    input SI.Temperature Tf0; input SI.AbsolutePressure pf0; input SI.MassFlowRate mf0; input Real wf0;
    input SI.Temperature Tpi "Permeate inlet"; input SI.AbsolutePressure ppi; input SI.MassFlowRate mpi;
    input BundleData bd; input MDData d;
    input Boolean fullCross = false;
    input Integer nx = 10;
    output SI.Temperature TfN; output SI.AbsolutePressure pfN; output SI.MassFlowRate mfN; output Real wfN;
    output SI.Temperature Tpo; output SI.AbsolutePressure ppo; output SI.MassFlowRate mpo;
    output Real Jtot; output Real Qtot; output Real Qlat; output Real TPC; output Real Re_f_max; output Real Re_p_max;
    output Real iterations;
  protected
    Real x[2]; Real xt[2]; Real r[2]; Real rt[2]; Real Jm[2, 2]; Real TpN; Real ppN; Real mpN; Real a[10]; Integer it;
    Real dx[2]; Real lam; Real nr; Real nrt;
  algorithm
    if fullCross then
      (TfN, pfN, mfN, wfN, Tpo, ppo, mpo, Jtot, Qtot, Qlat, TPC, Re_f_max, Re_p_max) :=
        dcmdCross(Tf0, pf0, mf0, wf0, Tpi, ppi, mpi, bd, d, nx);
      iterations := 0;
    elseif not bd.counterCurrent then
      (TfN, pfN, mfN, wfN, Tpo, ppo, mpo, Jtot, Qtot, Qlat, TPC, Re_f_max, Re_p_max) :=
        dcmdMarch(Tf0, pf0, mf0, wf0, Tpi, ppi, mpi, bd, d);
      iterations := 0;
    else
      // unknowns: permeate outlet temperature and flow (at the feed-inlet end); damped Newton
      x := {Tpi + 0.5*(Tf0 - Tpi), mpi};
      it := 0;
      (a[1], a[2], a[3], a[4], TpN, ppN, mpN, a[5], a[6], a[7], a[8], a[9], a[10]) :=
        dcmdMarch(Tf0, pf0, mf0, wf0, x[1], ppi, x[2], bd, d);
      r := {(TpN - Tpi)/10, (mpN - mpi)/max(mpi, 1e-9)};
      for k in 1:40 loop
        nr := max(abs(r));
        if nr < 1e-10 then
          break;
        end if;
        for c in 1:2 loop
          xt := x;
          xt[c] := x[c] + (if c == 1 then 1e-5 else 1e-7*max(mpi, 1e-9));
          (a[1], a[2], a[3], a[4], TpN, ppN, mpN, a[5], a[6], a[7], a[8], a[9], a[10]) :=
            dcmdMarch(Tf0, pf0, mf0, wf0, xt[1], ppi, xt[2], bd, d);
          rt := {(TpN - Tpi)/10, (mpN - mpi)/max(mpi, 1e-9)};
          Jm[:, c] := (rt - r)/(xt[c] - x[c]);
        end for;
        dx := -Modelica.Math.Matrices.solve(Jm, r);
        lam := 1;
        for ls in 1:12 loop
          xt := x + lam*dx;
          xt := {min(max(xt[1], min(Tpi, Tf0) - 1), max(Tpi, Tf0) + 1), max(xt[2], 0.5*mpi)};
          (a[1], a[2], a[3], a[4], TpN, ppN, mpN, a[5], a[6], a[7], a[8], a[9], a[10]) :=
            dcmdMarch(Tf0, pf0, mf0, wf0, xt[1], ppi, xt[2], bd, d);
          rt := {(TpN - Tpi)/10, (mpN - mpi)/max(mpi, 1e-9)};
          nrt := max(abs(rt));
          if nrt < nr then
            break;
          end if;
          lam := lam/2;
        end for;
        x := xt;
        r := rt;
        it := it + 1;
      end for;
      (TfN, pfN, mfN, wfN, TpN, ppN, mpN, Jtot, Qtot, Qlat, TPC, Re_f_max, Re_p_max) :=
        dcmdMarch(Tf0, pf0, mf0, wf0, x[1], ppi, x[2], bd, d);
      Tpo := x[1];
      ppo := 2*ppi - ppN "the march started from the inlet pressure; shift by the permeate pressure drop";
      mpo := x[2];
      iterations := it;
    end if;
  end dcmdSolve;

  function dcmdChannels "DCMD module as parallel shell channels (calculated maldistribution); outlets mixed"
    extends Modelica.Icons.Function;
    input SI.Temperature Tf0; input SI.AbsolutePressure pf0; input SI.MassFlowRate mf0; input Real wf0;
    input SI.Temperature Tpi; input SI.AbsolutePressure ppi; input SI.MassFlowRate mpi;
    input BundleData bd; input MDData d; input Integer nCh; input Real wallGap; input Real fibersPerCell; input Real sigma_user;
    input Boolean fullCross; input Integer nx;
    output SI.Temperature TfN; output SI.AbsolutePressure pfN; output SI.MassFlowRate mfN; output Real wfN;
    output SI.Temperature Tpo; output SI.AbsolutePressure ppo; output SI.MassFlowRate mpo;
    output Real Jtot; output Real Qtot; output Real Qlat; output Real TPC; output Real Re_f_max; output Real Re_p_max;
    output Real iterations; output Real shellFrac[nCh]; output Real chPhi[nCh]; output Real sigma;
  protected
    Cor.ChannelLayout ch[nCh]; Real lumFrac[nCh]; Real ff; Real fp; BundleData b;
    Real a[16]; Real Hf; Real Hp; Real Sf; Real pfw; Real ppw; Real fpc; Real TS; Real wS; Real mS; Real rho;
  algorithm
    // mixing scale from the shell stream: heat governs DCMD, so the larger of thermal and salt diffusivity
    TS := if bd.feedInLumen then Tpi else Tf0;
    wS := if bd.feedInLumen then 0 else wf0;
    mS := if bd.feedInLumen then mpi else mf0;
    rho := L.rhoSolution(TS, wS);
    fpc := if fibersPerCell > 0 then fibersPerCell else Cor.mixingCellFibers(max(L.lamWater(TS)/(rho*L.cpSolution(TS, wS)),
      L.D_NaCl(TS)), mS/rho/bd.Ac_sh, bd.Lf, bd.Phi, bd.d_o);
    (ch, sigma) := Cor.channelLayout(bd.n_f, bd.d_o, bd.d_sh, nCh, wallGap, fpc, sigma_user);
    chPhi := ch.Phi;
    if nCh == 1 or fullCross then
      (TfN, pfN, mfN, wfN, Tpo, ppo, mpo, Jtot, Qtot, Qlat, TPC, Re_f_max, Re_p_max, iterations) :=
        dcmdSolve(Tf0, pf0, mf0, wf0, Tpi, ppi, mpi, bd, d, fullCross, nx);
      shellFrac := fill(1/nCh, nCh);
    else
      shellFrac := if bd.feedInLumen then shellSplit(ch, Tpi, 0, mpi, bd) else shellSplit(ch, Tf0, wf0, mf0, bd);
      lumFrac := ch.n_f/sum(ch.n_f);
      mfN := 0; mpo := 0; Hf := 0; Hp := 0; Sf := 0; pfw := 0; ppw := 0;
      Jtot := 0; Qtot := 0; Qlat := 0; TPC := 0; Re_f_max := 0; Re_p_max := 0; iterations := 0;
      for k in 1:nCh loop
        ff := if bd.feedInLumen then lumFrac[k] else shellFrac[k];
        fp := if bd.feedInLumen then shellFrac[k] else lumFrac[k];
        b := channelBundle(bd, ch[k]);
        (a[1], a[2], a[3], a[4], a[5], a[6], a[7], a[8], a[9], a[10], a[11], a[12], a[13], a[14]) :=
          dcmdSolve(Tf0, pf0, ff*mf0, wf0, Tpi, ppi, fp*mpi, b, d, false, nx);
        mfN := mfN + a[3]; Sf := Sf + a[3]*a[4]; Hf := Hf + a[3]*hLiquid(a[1], a[4]); pfw := pfw + a[2]*a[3];
        mpo := mpo + a[7]; Hp := Hp + a[7]*hLiquid(a[5], 0); ppw := ppw + a[6]*a[7];
        Jtot := Jtot + a[8]; Qtot := Qtot + a[9]; Qlat := Qlat + a[10]; TPC := TPC + a[11]*a[8];
        Re_f_max := max(Re_f_max, a[12]); Re_p_max := max(Re_p_max, a[13]); iterations := max(iterations, a[14]);
      end for;
      wfN := Sf/mfN; TfN := TLiquid(Hf/mfN, wfN, Tf0); pfN := pfw/mfN;
      Tpo := TLiquid(Hp/mpo, 0, Tpi); ppo := ppw/mpo;
      TPC := TPC/max(Jtot, 1e-300);
    end if;
  end dcmdChannels;

  model DCMDModule "Direct contact membrane distillation hollow fiber module (non-isothermal, temperature polarization)"
    extends HollowFiber.Icons.Module;
    extends PartialFiberBundle;
    parameter Real eps_p = 0.73 "Membrane porosity" annotation (Dialog(tab="General", group="Membrane"));
    parameter SI.Length d_pore = 0.2e-6 "Mean pore diameter" annotation (Dialog(tab="General", group="Membrane"));
    parameter Tortuosity tortuosityModel = Tortuosity.Hylle2 annotation (Dialog(tab="General", group="Membrane"));
    parameter Real tau_user = 2 annotation (Dialog(tab="General", group="Membrane"));
    parameter MembraneConductivity conductivityModel = MembraneConductivity.Parallel annotation (Dialog(tab="General", group="Membrane"));
    parameter SI.ThermalConductivity k_polymer = 0.17 "Polymer conductivity (polypropylene ~0.1-0.22)" annotation (Dialog(tab="General", group="Membrane"));
    parameter SI.ThermalConductivity k_air = 0.027 annotation (Dialog(tab="General", group="Membrane"));
    parameter SI.ThermalConductivity k_m_user = 0.05 annotation (Dialog(tab="General", group="Membrane"));
    parameter SI.AbsolutePressure p_pore = 101325 "Total pressure in the pores (air + vapour)" annotation (Dialog(tab="General", group="Membrane"));
    parameter Boolean feedCP = true "Salt concentration polarization on the feed side" annotation (Dialog(tab="Physics", group="Polarization and permeability"));
    parameter Real C_factor = 1 "Calibration multiplier on the MD coefficient (1 = pure prediction)" annotation (Dialog(tab="General", group="Membrane"));
    final parameter SI.Length delta = (d_o - d_i)/2;
    final parameter Real tau = if tortuosityModel == Tortuosity.MackieMeares then (2 - eps_p)^2/eps_p
      elseif tortuosityModel == Tortuosity.Hylle2 then eps_p/(1 - (1 - eps_p)^(1/3))
      elseif tortuosityModel == Tortuosity.InverseSqrt then 1/sqrt(eps_p)
      elseif tortuosityModel == Tortuosity.Inverse then 1/eps_p else tau_user;
    final parameter SI.ThermalConductivity k_m = if conductivityModel == MembraneConductivity.Parallel then (1 - eps_p)*k_polymer + eps_p*k_air
      elseif conductivityModel == MembraneConductivity.Series then 1/((1 - eps_p)/k_polymer + eps_p/k_air) else k_m_user;
    final parameter MDData md = MDData(eps_p=eps_p, r_pore=d_pore/2, tau=tau, delta=delta, k_m=k_m, p_pore=p_pore,
      feedCP=feedCP, C_factor=C_factor);
    LiquidInlet feedIn annotation (Placement(transformation(extent={{-110,-10},{-90,10}})));
    LiquidOutlet feedOut annotation (Placement(transformation(extent={{90,-10},{110,10}})));
    LiquidInlet permIn annotation (Placement(transformation(extent={{90,-70},{110,-50}})));
    LiquidOutlet permOut annotation (Placement(transformation(extent={{-110,-70},{-90,-50}})));
    Real J_total(unit="kg/s") "Distillate production";
    Real flux_inner(unit="kg/(m2.h)") "Flux on the inner area";
    Real flux_outer(unit="kg/(m2.h)") "Flux on the outer area";
    Real flux_lm(unit="kg/(m2.h)") "Flux on the log-mean area";
    Real thermalEfficiency "Latent heat / total heat through the membrane";
    Real TPC "Temperature polarization coefficient (module mean)";
    Real Re_feed_max;
    Real Re_perm_max;
    Real iterations;
    Cor.Regime feedRegime;
    Cor.Regime permRegime;
    Real massBalanceError "|water in - water out| / feed";
    Real energyBalanceError "|H_in - H_out| / heat moved through the membrane";
  protected
    Real Qtot; Real Qlat;
  equation
    (feedOut.T, feedOut.p, feedOut.m, feedOut.w_s, permOut.T, permOut.p, permOut.m, J_total, Qtot, Qlat, TPC,
      Re_feed_max, Re_perm_max, iterations, shellFlowFraction, channelPhi, sigmaPhi) =
      dcmdChannels(feedIn.T, feedIn.p, feedIn.m, feedIn.w_s, permIn.T, permIn.p, permIn.m, bd, md,
      nChannels, wallGap, fibersPerCell, sigmaPhi_user, fullCrossFlow, nCross);
    permOut.w_s = 0;
    lumenEntrance = if feedInLumen then lumenEntranceInfo(feedIn.T, feedIn.w_s, feedIn.m, bd) else lumenEntranceInfo(permIn.T, 0, permIn.m, bd);
    flux_inner = J_total/A_i*3600;
    flux_outer = J_total/A_o*3600;
    flux_lm = J_total/A_lm*3600;
    thermalEfficiency = Qlat/max(Qtot, 1e-12);
    feedRegime = Cor.regimeOf(Re_feed_max);
    permRegime = Cor.regimeOf(Re_perm_max);
    massBalanceError = abs(feedIn.m + permIn.m - feedOut.m - permOut.m)/feedIn.m;
    energyBalanceError = abs(feedIn.m*hLiquid(feedIn.T, feedIn.w_s) + permIn.m*hLiquid(permIn.T, 0)
      - feedOut.m*hLiquid(feedOut.T, feedOut.w_s) - permOut.m*hLiquid(permOut.T, 0))/max(Qtot, 1e-12);
    assert(fullCrossFlow or Cor.shellValid(if feedInLumen then Re_perm_max else Re_feed_max, Phi_eff, shellModel),
      "DCMDModule: shell correlation used outside its published range.", AssertionLevel.warning);
    assert(energyBalanceError < 1e-4, "DCMDModule: energy balance does not close.", AssertionLevel.warning);
    annotation (Icon(graphics={Rectangle(extent={{-66,-40},{-54,-48}}, lineColor={70,70,70}, fillColor={150,155,160}, fillPattern=FillPattern.Solid), Rectangle(extent={{54,-40},{66,-48}}, lineColor={70,70,70}, fillColor={150,155,160}, fillPattern=FillPattern.Solid), Line(points={{-60,-48},{-60,-60},{-100,-60}}, color={0,0,255}, thickness=0.5), Line(points={{60,-48},{60,-60},{100,-60}}, color={0,0,255}, thickness=0.5), Text(extent={{-80,-62},{80,-96}}, textString="DCMD", textColor={60,60,60})}));

  end DCMDModule;

  // ================================================================= reverse osmosis
  record ROData
    extends Modelica.Icons.Record;
    Real A(unit="m/(s.Pa)") "Water permeability";
    Real B(unit="m/s") "Salt permeability";
    Boolean CP "Concentration polarization";
    Real k_user(unit="m/s") "Mass transfer coefficient (used if > 0)";
    Boolean activeOutside "Active layer on the outer surface (shell feed)";
    Boolean permeateCoCurrent "Bore open end at the feed-outlet end";
    SI.AbsolutePressure p_perm_out "Permeate pressure at the open bore end";
    Boolean boreDrop "Hagen-Poiseuille pressure build-up in the bores";
  end ROData;

  function roLocal "Local water and salt flux with film-theory concentration polarization"
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    input Real wb "Bulk salt mass fraction";
    input SI.Pressure dP "Hydraulic pressure difference";
    input Real wp_side "Salt mass fraction already in the permeate (for the osmotic back-pressure)";
    input Real k;
    input ROData d;
    output Real Jw(unit="m/s");
    output Real Js(unit="kg/(m2.s)");
    output Real cm(unit="kg/m3") "Wall concentration";
    output Real cpl(unit="kg/m3") "Local permeate concentration";
  protected
    Real cb; Real rho; Real lo; Real hi; Real f; Real J; Real pim; Real pip;
  algorithm
    rho := L.rhoSolution(T, wb);
    cb := wb*rho;
    // bisection on Jw: Jw = A (dP - pi(cm) + pi(cp)); cp = B cm/(Jw + B); cm = cp + (cb - cp) exp(Jw/k)
    lo := 0;
    hi := max(d.A*dP, 1e-12);
    for it in 1:80 loop
      J := 0.5*(lo + hi);
      if d.CP then
        // solve cm and cp together: cm = cp + (cb - cp) e, cp = B cm/(J + B)
        cm := cb*exp(J/k)/(1 + (d.B/(J + d.B))*(exp(J/k) - 1));
      else
        cm := cb;
      end if;
      cpl := d.B*cm/(J + d.B);
      pim := L.osmoticPressure(T, cm/rho);
      pip := L.osmoticPressure(T, cpl/1000);
      f := d.A*(dP - pim + pip) - J;
      if f > 0 then
        lo := J;
      else
        hi := J;
      end if;
    end for;
    Jw := max(0.5*(lo + hi), 0);
    Js := d.B*(cm - cpl);
  end roLocal;

  function roRadial "Radial-flow hollow fiber RO bundle (Toyobo type, Sekino 1995): feed flows outward from the core"
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    input SI.AbsolutePressure pf0;
    input SI.MassFlowRate mf0;
    input Real wf0;
    input Real N "Number of fibers";
    input SI.Length d_o;
    input SI.Length d_i;
    input SI.Length D_I "Core (distributor) diameter";
    input SI.Length D_O "Bundle outer diameter";
    input SI.Length L_A "Bundle height";
    input SI.Length L_S "Fiber length in the tube sheet";
    input SI.Area S "Total membrane area (outer)";
    input Integer n "Radial segments";
    input ROData d;
    input Integer kModel "1: Sekino Sh = 0.048 Re^0.6 Sc^1/3 (Re on d_o and interstitial velocity); 2: user k";
    input Boolean tempCorrection "Scale A and B by mu(25 degC)/mu(T)";
    output SI.AbsolutePressure pfN;
    output SI.MassFlowRate mfN;
    output Real wfN;
    output Real Qp(unit="m3/s");
    output Real msp(unit="kg/s");
    output Real CPin;
    output Real CPout;
    output Real Re_max;
  protected
    Real eps; Real lf; Real rA; Real rB; Real r; Real dr; Real frac; Real dA; Real pf; Real mf; Real ms;
    Real rho; Real mu; Real D; Real Vs; Real Re; Real Sc; Real k; Real a; Real K; Real Rs; Real eta; Real Aeff;
    Real Jw; Real Js; Real cm; Real cpl; Real tc; Real dpf; Real muw;
  algorithm
    eps := 1 - N*d_o^2/(D_O^2 - D_I^2);
    lf := S/(N*Modelica.Constants.pi*d_o) "Effective (wound) fiber length";
    muw := L.muWater(T);
    tc := if tempCorrection then L.muWater(298.15)/muw else 1;
    // bore hydraulics (Hermans/Orofino, Sekino Eqs. 5-8) with tube-sheet resistance
    a := sqrt(128*muw*d_o*d.A*tc/d_i^4);
    K := Modelica.Constants.pi*d_o*d.A*tc*Modelica.Math.tanh(a*lf)/a;
    Rs := 128*muw*L_S/(Modelica.Constants.pi*d_i^4);
    eta := if d.boreDrop then Modelica.Math.tanh(a*lf)/(a*lf)/(1 + K*Rs) else 1;
    Aeff := d.A*tc*eta;
    pf := pf0; mf := mf0; ms := mf0*wf0;
    Qp := 0; msp := 0; CPin := 1; CPout := 1; Re_max := 0;
    dr := (D_O - D_I)/2/n;
    for j in 1:n loop
      rA := D_I/2 + (j - 1)*dr;
      rB := rA + dr;
      r := 0.5*(rA + rB);
      frac := (rB^2 - rA^2)/((D_O/2)^2 - (D_I/2)^2);
      dA := S*frac;
      rho := L.rhoSolution(T, ms/mf);
      mu := L.muSolution(T, ms/mf);
      D := L.D_NaCl(T);
      Vs := mf/rho/(2*Modelica.Constants.pi*r*L_A) "Superficial radial velocity";
      Re := d_o*(Vs/eps)*rho/mu;
      Sc := mu/(rho*D);
      k := if kModel == 2 then d.k_user else 0.048*Re^0.6*Sc^(1/3)*D/d_o;
      (Jw, Js, cm, cpl) := roLocal(T, ms/mf, pf - d.p_perm_out, 0, k,
        ROData(A=Aeff, B=d.B*tc, CP=d.CP, k_user=d.k_user, activeOutside=true, permeateCoCurrent=true,
          p_perm_out=d.p_perm_out, boreDrop=false));
      if j == 1 then
        CPin := cm/(rho*ms/mf);
      end if;
      CPout := cm/(rho*ms/mf);
      Qp := Qp + Jw*dA;
      msp := msp + Js*dA;
      mf := mf - Jw*dA*1000 - Js*dA;
      ms := ms - Js*dA;
      // Ergun pressure drop over the ring, particle size taken as the fiber diameter
      dpf := (150*(1 - eps)^2/eps^3*mu*Vs/d_o^2 + 1.75*(1 - eps)/eps^3*rho*Vs^2/d_o)*dr;
      pf := pf - dpf;
      Re_max := max(Re_max, Re);
    end for;
    pfN := pf; mfN := mf; wfN := ms/mf;
  end roRadial;

  function roMarch "March RO from the feed inlet"
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    input SI.AbsolutePressure pf0;
    input SI.MassFlowRate mf0;
    input Real wf0;
    input SI.AbsolutePressure pb0 "Permeate pressure at the feed-inlet end";
    input SI.VolumeFlowRate Qb0 "Permeate flow at the feed-inlet end (total)";
    input Real msb0(unit="kg/s") "Salt flow in the permeate at the feed-inlet end";
    input BundleData bd;
    input ROData d;
    output SI.AbsolutePressure pfN;
    output SI.MassFlowRate mfN;
    output Real wfN;
    output SI.AbsolutePressure pbN;
    output SI.VolumeFlowRate QbN;
    output Real msbN;
    output Real Qp_total(unit="m3/s");
    output Real ms_perm(unit="kg/s");
    output Real CPin;
    output Real CPout;
    output Real Re_f_max;
  protected
    Real pf; Real mf; Real ms; Real pb; Real Qb; Real msb; Real h; Real k; Real g; Real Re; Real dA; Real dz;
    Real Jw; Real Js; Real cm; Real cpl; Real mu_p; Real sgn; Real rho; Boolean e; Real hp; Real kp; Real gp; Real Rep;
  algorithm
    sgn := if d.permeateCoCurrent then 1 else -1;
    dz := bd.Lf/bd.n;
    dA := bd.areaFactor*bd.n_f*Modelica.Constants.pi*(if bd.feedInLumen then bd.d_i else bd.d_o)*dz;
    pf := pf0; mf := mf0; ms := mf0*wf0; pb := pb0; Qb := Qb0; msb := msb0;
    Qp_total := 0; ms_perm := 0; Re_f_max := 0; CPin := 1; CPout := 1;
    for j in 1:bd.n loop
      e := isEnd(j, bd);
      (h, k, g, Re) := liquidSide(T, ms/mf, mf, bd, bd.feedInLumen, e);
      if d.k_user > 0 then
        k := d.k_user;
      end if;
      (Jw, Js, cm, cpl) := roLocal(T, ms/mf, pf - pb, 0, k, d);
      rho := L.rhoSolution(T, ms/mf);
      if j == 1 then
        CPin := cm/(rho*ms/mf);
      end if;
      CPout := cm/(rho*ms/mf);
      Qp_total := Qp_total + Jw*dA;
      ms_perm := ms_perm + Js*dA;
      mf := mf - Jw*dA*1000 - Js*dA;
      ms := ms - Js*dA;
      pf := pf - g*dz;
      Qb := Qb + sgn*Jw*dA;
      msb := msb + sgn*Js*dA;
      // permeate pressure changes toward its exit
      if d.boreDrop then
        if bd.feedInLumen then
          // permeate on the shell side: Darcy-Weisbach with the shell correlation
          (hp, kp, gp, Rep) := liquidSide(T, 0, max(abs(Qb), 1e-15)*1000, bd, false, e);
          pb := pb - sgn*gp*dz;
        else
          // permeate in the bores: laminar Hagen-Poiseuille per fiber
          mu_p := L.muWater(T);
          pb := pb - sgn*128*mu_p*(max(Qb, 0)/bd.n_f)/(Modelica.Constants.pi*bd.d_i^4)*dz;
        end if;
      end if;
      Re_f_max := max(Re_f_max, Re);
    end for;
    pfN := pf; mfN := mf; wfN := ms/mf; pbN := pb; QbN := Qb; msbN := msb;
  end roMarch;

  function roCross "Shell-feed RO module in full cross flow: feed crosses the bundle, bore build-up by Hermans/Orofino"
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    input SI.AbsolutePressure pf0;
    input SI.MassFlowRate mf0;
    input Real wf0;
    input BundleData bd;
    input ROData d;
    input Integer nx;
    input SI.Length L_S "Fiber length inside the tube sheet";
    output SI.AbsolutePressure pfN;
    output SI.MassFlowRate mfN;
    output Real wfN;
    output Real Qp(unit="m3/s");
    output Real msp(unit="kg/s");
    output Real CPin;
    output Real CPout;
    output Real Re_max;
  protected
    BundleData bc; Real a; Real K; Real Rs; Real eta; Real muw; Real pf; Real mf; Real ms; Real h; Real k; Real g; Real Re;
    Real Jw; Real Js; Real cm; Real cpl; Real rho; Real dA;
  algorithm
    bc := cellBundle(bd, nx);
    // feed state is uniform along the fibers in cross flow, so the bore efficiency is analytic (Sekino 1995, Eqs. 5-8)
    muw := L.muWater(T);
    a := sqrt(128*muw*bd.d_o*d.A/bd.d_i^4);
    K := Modelica.Constants.pi*bd.d_o*d.A*Modelica.Math.tanh(a*bd.Lf)/a;
    Rs := 128*muw*L_S/(Modelica.Constants.pi*bd.d_i^4);
    eta := if d.boreDrop then Modelica.Math.tanh(a*bd.Lf)/(a*bd.Lf)/(1 + K*Rs) else 1;
    dA := bd.areaFactor*bd.n_f/nx*Modelica.Constants.pi*bd.d_o*bd.Lf;
    pf := pf0; mf := mf0; ms := mf0*wf0;
    Qp := 0; msp := 0; CPin := 1; CPout := 1; Re_max := 0;
    for i in 1:nx loop
      // whole feed crosses column i through d_sh x Lf: use a cell row of height Lf
      (h, k, g, Re) := liquidSide(T, ms/mf, mf, BundleData(n_f=bc.n_f, d_o=bc.d_o, d_i=bc.d_i, Lf=bc.Lf, Ac_lu=bc.Ac_lu,
        Ac_sh=bc.Ac_sh, dh_sh=bc.dh_sh, Phi=bc.Phi, feedInLumen=false, counterCurrent=false, n=1, lumenModel=bc.lumenModel,
        shellModel=bc.shellModel, Nu_lumen_user=bc.Nu_lumen_user, Nu_shell_user=bc.Nu_shell_user, frictionModel=bc.frictionModel,
        f_user=bc.f_user, d_sh=bc.d_sh, crossFlowEnds=true, L_end=bc.Lf, crossModel=bc.crossModel, Nu_cross_user=bc.Nu_cross_user,
        shellFactor=bc.shellFactor, areaFactor=bc.areaFactor, dx_cross=bc.dx_cross), false, true);
      if d.k_user > 0 then
        k := d.k_user;
      end if;
      (Jw, Js, cm, cpl) := roLocal(T, ms/mf, pf - d.p_perm_out, 0, k,
        ROData(A=d.A*eta, B=d.B, CP=d.CP, k_user=d.k_user, activeOutside=true, permeateCoCurrent=true,
          p_perm_out=d.p_perm_out, boreDrop=false));
      rho := L.rhoSolution(T, ms/mf);
      if i == 1 then
        CPin := cm/(rho*ms/mf);
      end if;
      CPout := cm/(rho*ms/mf);
      Qp := Qp + Jw*dA;
      msp := msp + Js*dA;
      mf := mf - Jw*dA*1000 - Js*dA;
      ms := ms - Js*dA;
      pf := pf - g*bc.dx_cross;
      Re_max := max(Re_max, Re);
    end for;
    pfN := pf; mfN := mf; wfN := ms/mf;
  end roCross;

  function roSolve "Shoot on the closed-end permeate pressure (co-current) or the total permeate flow (counter-current)"
    extends Modelica.Icons.Function;
    input SI.Temperature T; input SI.AbsolutePressure pf0; input SI.MassFlowRate mf0; input Real wf0;
    input BundleData bd; input ROData d;
    output SI.AbsolutePressure pfN; output SI.MassFlowRate mfN; output Real wfN;
    output Real Qp(unit="m3/s"); output Real msp(unit="kg/s"); output Real CPin; output Real CPout; output Real Re_f_max;
    output SI.AbsolutePressure p_bore_closed;
  protected
    Real x; Real xt; Real r; Real rt; Real a[6]; Real pbN; Real QbN; Real msbN; Real lo; Real hi;
  algorithm
    if not d.boreDrop then
      (pfN, mfN, wfN, pbN, QbN, msbN, Qp, msp, CPin, CPout, Re_f_max) := roMarch(T, pf0, mf0, wf0, d.p_perm_out, 0, 0, bd, d);
      p_bore_closed := d.p_perm_out;
    elseif d.permeateCoCurrent then
      // unknown: permeate pressure at the closed (feed-inlet) end; secant, safeguarded by a bracket
      lo := d.p_perm_out;
      hi := pf0;
      x := d.p_perm_out + 1e4;
      for it in 1:60 loop
        (a[1], a[2], a[3], pbN, QbN, msbN, a[4], a[5], a[6], CPout, Re_f_max) := roMarch(T, pf0, mf0, wf0, x, 0, 0, bd, d);
        r := pbN - d.p_perm_out;
        if abs(r) < 1e-3 then
          break;
        end if;
        if r > 0 then
          hi := min(hi, x);
        else
          lo := max(lo, x);
        end if;
        xt := x + 10;
        (a[1], a[2], a[3], pbN, QbN, msbN, a[4], a[5], a[6], CPout, Re_f_max) := roMarch(T, pf0, mf0, wf0, xt, 0, 0, bd, d);
        rt := pbN - d.p_perm_out;
        x := if abs(rt - r) > 1e-12 then x - r*(xt - x)/(rt - r) else 0.5*(lo + hi);
        if x <= lo or x >= hi then
          x := 0.5*(lo + hi);
        end if;
      end for;
      (pfN, mfN, wfN, pbN, QbN, msbN, Qp, msp, CPin, CPout, Re_f_max) := roMarch(T, pf0, mf0, wf0, x, 0, 0, bd, d);
      p_bore_closed := x;
    else
      // unknown: total permeate flow leaving at the feed-inlet end (permeate closed at the far end)
      (a[1], a[2], a[3], pbN, QbN, msbN, x, a[4], a[5], a[6], Re_f_max) := roMarch(T, pf0, mf0, wf0, d.p_perm_out, 0, 0, bd,
        ROData(A=d.A, B=d.B, CP=d.CP, k_user=d.k_user, activeOutside=d.activeOutside, permeateCoCurrent=true,
          p_perm_out=d.p_perm_out, boreDrop=false));
      for it in 1:40 loop
        (a[1], a[2], a[3], pbN, QbN, msbN, a[4], a[5], a[6], CPout, Re_f_max) := roMarch(T, pf0, mf0, wf0, d.p_perm_out, x, 0, bd, d);
        r := QbN/max(x, 1e-15);
        if abs(r) < 1e-9 then
          break;
        end if;
        xt := x*(1 + 1e-6);
        (a[1], a[2], a[3], pbN, QbN, msbN, a[4], a[5], a[6], CPout, Re_f_max) := roMarch(T, pf0, mf0, wf0, d.p_perm_out, xt, 0, bd, d);
        rt := QbN/max(x, 1e-15);
        x := max(x - r*(xt - x)/(rt - r), 1e-15);
      end for;
      (pfN, mfN, wfN, pbN, QbN, msbN, Qp, msp, CPin, CPout, Re_f_max) := roMarch(T, pf0, mf0, wf0, d.p_perm_out, x, 0, bd, d);
      p_bore_closed := pbN;
    end if;
  end roSolve;

  function roChannels "RO module as parallel shell channels (shell feed); full cross flow; or the plain axial module"
    extends Modelica.Icons.Function;
    input SI.Temperature T; input SI.AbsolutePressure pf0; input SI.MassFlowRate mf0; input Real wf0;
    input BundleData bd; input ROData d; input Integer nCh; input Real wallGap; input Real fibersPerCell; input Real sigma_user;
    input Boolean fullCross; input Integer nx; input SI.Length L_S;
    output SI.AbsolutePressure pfN; output SI.MassFlowRate mfN; output Real wfN;
    output Real Qp(unit="m3/s"); output Real msp(unit="kg/s"); output Real CPin; output Real CPout; output Real Re_f_max;
    output SI.AbsolutePressure p_bore_closed;
    output Real shellFrac[nCh]; output Real chPhi[nCh]; output Real sigma;
  protected
    Cor.ChannelLayout ch[nCh]; Real ff; Real a[9]; Real S; Real pw; Real fpc;
  algorithm
    fpc := if fibersPerCell > 0 then fibersPerCell else Cor.mixingCellFibers(L.D_NaCl(T),
      mf0/L.rhoSolution(T, wf0)/bd.Ac_sh, bd.Lf, bd.Phi, bd.d_o);
    (ch, sigma) := Cor.channelLayout(bd.n_f, bd.d_o, bd.d_sh, nCh, wallGap, fpc, sigma_user);
    chPhi := ch.Phi;
    if fullCross and not bd.feedInLumen then
      (pfN, mfN, wfN, Qp, msp, CPin, CPout, Re_f_max) := roCross(T, pf0, mf0, wf0, bd, d, nx, L_S);
      p_bore_closed := 0;
      shellFrac := fill(1/nCh, nCh);
    elseif nCh == 1 or fullCross or bd.feedInLumen then
      // (feed in the lumen: fibers are fed in parallel from the header, shell channels only carry permeate)
      (pfN, mfN, wfN, Qp, msp, CPin, CPout, Re_f_max, p_bore_closed) := roSolve(T, pf0, mf0, wf0, bd, d);
      shellFrac := fill(1/nCh, nCh);
    else
      shellFrac := shellSplit(ch, T, wf0, mf0, bd);
      mfN := 0; S := 0; pw := 0; Qp := 0; msp := 0; CPin := 1; CPout := 1; Re_f_max := 0; p_bore_closed := 0;
      for k in 1:nCh loop
        (a[1], a[2], a[3], a[4], a[5], a[6], a[7], a[8], a[9]) := roSolve(T, pf0, shellFrac[k]*mf0, wf0, channelBundle(bd, ch[k]), d);
        mfN := mfN + a[2]; S := S + a[2]*a[3]; pw := pw + a[1]*a[2];
        Qp := Qp + a[4]; msp := msp + a[5];
        CPin := max(CPin, a[6]); CPout := max(CPout, a[7]); Re_f_max := max(Re_f_max, a[8]);
        p_bore_closed := max(p_bore_closed, a[9]);
      end for;
      wfN := S/mfN; pfN := pw/mfN;
    end if;
  end roChannels;

  model ROModule "Hollow fiber reverse osmosis module (solution-diffusion, concentration polarization, permeate pressure build-up)"
    extends HollowFiber.Icons.Module;
    extends PartialFiberBundle(feedInLumen=false, specifyFiberCount=true, n_f_user=598000, d_sh=0.19, d_o=163e-6,
      d_i=70e-6, Lf=0.99, shellModel=Cor.ShellTransfer.PrasadSirkar, n=40);
    parameter Real A_w(unit="m/(s.Pa)") = 2.89e-13 "Water permeability (Sekino 1995, Table 3, HR8355: 2.89e-10 kg/(m2 s Pa))" annotation (Dialog(tab="General", group="Membrane"));
    parameter Real B_s(unit="m/s") = 8.12e-10 "Salt permeability (Sekino 1995, Table 3, HR8355)" annotation (Dialog(tab="General", group="Membrane"));
    parameter Boolean radialFlow = false "Toyobo-type radial outward shell flow (Sekino 1995) instead of axial (shell feed only)" annotation (Dialog(tab="General", group="Flow arrangement"));
    parameter SI.Length D_core = 0.04 "Radial mode: core diameter D_I" annotation (Dialog(tab="Radial-flow module (Sekino)", group="Radial-flow geometry"));
    parameter SI.Length L_bundle = 0.99 "Radial mode: bundle height L_A" annotation (Dialog(tab="Radial-flow module (Sekino)", group="Radial-flow geometry"));
    parameter SI.Length L_tubesheet = 0.07 "Fiber length inside the tube sheet (radial and full cross-flow modes)" annotation (Dialog(tab="Radial-flow module (Sekino)", group="Radial-flow geometry"));
    parameter SI.Area S_total = 361 "Radial mode: total membrane area (wound fibers are longer than L_A)" annotation (Dialog(tab="Radial-flow module (Sekino)", group="Radial-flow geometry"));
    parameter Integer kModel = 1 "Radial mode: 1 = Sekino Sh correlation, 2 = k_user" annotation (Dialog(tab="Radial-flow module (Sekino)", group="Radial-flow geometry"));
    parameter Boolean tempCorrection = true "Scale A and B with mu(25 degC)/mu(T) (assumption; not in Sekino 1995)" annotation (Dialog(tab="Physics", group="Polarization and permeability"));
    parameter Boolean concentrationPolarization = true annotation (Dialog(tab="Physics", group="Polarization and permeability"));
    parameter Real k_user(unit="m/s") = 0 "Override mass transfer coefficient (0 = use correlation)" annotation (Dialog(tab="Physics", group="Polarization and permeability"));
    parameter Boolean permeateCoCurrent = false "false: permeate leaves at the feed-inlet end" annotation (Dialog(tab="General", group="Flow arrangement"));
    parameter SI.AbsolutePressure p_perm_out = 101325 annotation (Dialog(tab="General", group="Reverse osmosis options"));
    parameter Boolean boreDrop = true "Include the permeate pressure build-up (bores: Hagen-Poiseuille; shell: Darcy-Weisbach)" annotation (Dialog(tab="General", group="Reverse osmosis options"));
    final parameter ROData rd = ROData(A=A_w, B=B_s, CP=concentrationPolarization, k_user=k_user,
      activeOutside=not feedInLumen, permeateCoCurrent=permeateCoCurrent, p_perm_out=p_perm_out, boreDrop=boreDrop);
    LiquidInlet feedIn annotation (Placement(transformation(extent={{-110,-10},{-90,10}})));
    LiquidOutlet brine annotation (Placement(transformation(extent={{90,-10},{110,10}})));
    LiquidOutlet permeate annotation (Placement(transformation(extent={{-10,-110},{10,-90}})));
    Real Q_perm(unit="m3/s");
    Real recovery "Permeate volume / feed volume";
    Real rejection "1 - c_perm/c_feed";
    Real CP_inlet "Concentration polarization modulus at the feed inlet";
    Real CP_outlet;
    Real Re_feed_max;
    SI.AbsolutePressure p_bore_closed "Permeate pressure at the closed end";
    SI.PressureDifference dp_feed;
    Cor.Regime feedRegime;
    Real massBalanceError "|in - out| / feed (water and salt, worst)";
  protected
    Real msp;
  equation
    assert(not (radialFlow and feedInLumen), "ROModule: radialFlow describes a shell-feed bundle; set feedInLumen = false.");
    if radialFlow then
      (brine.p, brine.m, brine.w_s, Q_perm, msp, CP_inlet, CP_outlet, Re_feed_max) =
        roRadial(feedIn.T, feedIn.p, feedIn.m, feedIn.w_s, n_f, d_o, d_i, D_core, d_sh, L_bundle, L_tubesheet,
          S_total, n, rd, kModel, tempCorrection);
      p_bore_closed = 0;
      shellFlowFraction = fill(1/nChannels, nChannels);
      channelPhi = fill(Phi_eff, nChannels);
      sigmaPhi = 0;
    else
      (brine.p, brine.m, brine.w_s, Q_perm, msp, CP_inlet, CP_outlet, Re_feed_max, p_bore_closed, shellFlowFraction,
        channelPhi, sigmaPhi) = roChannels(feedIn.T, feedIn.p, feedIn.m, feedIn.w_s, bd, rd, nChannels, wallGap,
        fibersPerCell, sigmaPhi_user, fullCrossFlow, nCross, L_tubesheet);
    end if;
    lumenEntrance = if feedInLumen then lumenEntranceInfo(feedIn.T, feedIn.w_s, feedIn.m, bd)
      else lumenEntranceInfo(feedIn.T, 0, Q_perm*1000, bd);
    brine.T = feedIn.T;
    permeate.T = feedIn.T;
    permeate.p = p_perm_out;
    permeate.m = Q_perm*1000 + msp;
    permeate.w_s = msp/permeate.m;
    recovery = Q_perm/(feedIn.m/L.rhoSolution(feedIn.T, feedIn.w_s));
    rejection = 1 - permeate.w_s/feedIn.w_s;
    dp_feed = feedIn.p - brine.p;
    feedRegime = Cor.regimeOf(Re_feed_max);
    massBalanceError = max(abs(feedIn.m - brine.m - permeate.m), abs(feedIn.m*feedIn.w_s - brine.m*brine.w_s - msp))/feedIn.m;
    assert(CP_outlet < 1.5, "ROModule: concentration polarization modulus above 1.5; scaling risk and film theory less reliable.", AssertionLevel.warning);
    annotation (Icon(graphics={Rectangle(extent={{-6,-40},{6,-48}}, lineColor={70,70,70}, fillColor={150,155,160}, fillPattern=FillPattern.Solid), Line(points={{0,-48},{0,-100}}, color={0,0,255}, thickness=0.5), Text(extent={{-80,-62},{80,-96}}, textString="RO", textColor={60,60,60})}));

  end ROModule;

  annotation (Documentation(info="<html><p>Liquid-side modules. Liquid properties come from IAPWS fits (Media.Liquid);
Peng-Robinson is deliberately not used for liquids.</p></html>"));
end LiquidModules;
