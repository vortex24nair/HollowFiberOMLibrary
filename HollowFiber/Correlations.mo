within HollowFiber;
package Correlations "Friction and heat/mass transfer correlations with automatic regime switching"
  extends Modelica.Icons.Package;

  type Friction = enumeration(
      Auto "Churchill (1977): laminar, transitional and turbulent in one smooth expression",
      Laminar "f = 64/Re (Hagen-Poiseuille)",
      Blasius "f = 0.316 Re^-0.25 (smooth turbulent, 4e3 < Re < 1e5)",
      UserConstant "f = user value")
    "Darcy friction factor model";

  type LumenTransfer = enumeration(
      Auto "Laminar (VDI combined developing/fully developed) below Re 2300, Gnielinski above 1e4, blended between",
      Leveque "Sh = 1.62 Gz^1/3 only (Oh et al. 2025, Eq. 38; developing flow, high Gz)",
      FullyDeveloped "Sh = 3.66 (fully developed laminar, constant wall concentration)",
      Gnielinski "Gnielinski turbulent correlation (2300 < Re < 5e6)",
      UserConstant "Sh = user value")
    "Tube-side (lumen) Sherwood/Nusselt correlation";

  type ShellTransfer = enumeration(
      Costello "Sh = (0.53 - 0.58 Phi) Re^0.53 Sc^0.33 (Costello et al. 1993; Phi 0.04-0.4, Re 21-324)",
      PrasadSirkar "Sh = 5.85 (1 - Phi)(dh/L) Re^0.6 Sc^0.33 (Prasad & Sirkar 1988; Re < 500)",
      Hylle "Nu = 0.13 Re^0.64 Pr^0.38 (Hylle et al. 2023, best fit for hollow-fiber DCMD shells)",
      UserConstant "Sh = user value")
    "Shell-side Sherwood/Nusselt correlation";

  type Regime = enumeration(
      Laminar "Re < 2300",
      Transitional "2300 <= Re < 1e4",
      Turbulent "Re >= 1e4")
    "Flow regime";

  function regimeOf "Flow regime from Reynolds number"
    extends Modelica.Icons.Function;
    input Real Re;
    output Regime r;
  algorithm
    r := if Re < 2300 then Regime.Laminar elseif Re < 1e4 then Regime.Transitional else Regime.Turbulent;
  end regimeOf;

  function frictionFactor "Darcy friction factor"
    extends Modelica.Icons.Function;
    input Real Re;
    input Friction corr = Friction.Auto;
    input Real f_user = 0.02;
    input Real relRough = 0 "Relative roughness (Churchill only)";
    output Real f;
  protected
    Real A;
    Real B;
    Real Rex;
  algorithm
    Rex := max(Re, 1e-6);
    if corr == Friction.Laminar then
      f := 64/Rex;
    elseif corr == Friction.Blasius then
      f := 0.316*Rex^(-0.25);
    elseif corr == Friction.UserConstant then
      f := f_user;
    else
      A := (2.457*log(1/((7/Rex)^0.9 + 0.27*relRough)))^16;
      B := (37530/Rex)^16;
      f := 8*((8/Rex)^12 + (A + B)^(-1.5))^(1/12);
    end if;
  end frictionFactor;

  function gnielinski "Gnielinski correlation with Petukhov friction factor and Hausen length correction"
    extends Modelica.Icons.Function;
    input Real Re;
    input Real Pr "Pr (heat) or Sc (mass)";
    input Real dL "d/L";
    output Real Nu;
  protected
    Real f;
  algorithm
    f := (0.790*log(Re) - 1.64)^(-2);
    Nu := (f/8)*(Re - 1000)*Pr/(1 + 12.7*sqrt(f/8)*(Pr^(2/3) - 1))*(1 + dL^(2/3));
  end gnielinski;

  function laminarTube "VDI Heat Atlas: combined developing + fully developed laminar flow, constant wall value"
    extends Modelica.Icons.Function;
    input Real Re;
    input Real Pr;
    input Real dL "d/L";
    output Real Nu;
  protected
    Real Gz;
  algorithm
    Gz := max(Re*Pr*dL, 1e-12);
    Nu := (3.66^3 + 0.7^3 + (1.615*Gz^(1/3) - 0.7)^3)^(1/3);
  end laminarTube;

  function lumenNumber "Lumen Sherwood or Nusselt number"
    extends Modelica.Icons.Function;
    input Real Re;
    input Real Pr "Pr for heat, Sc for mass";
    input Real dL "d_i/L";
    input LumenTransfer corr = LumenTransfer.Auto;
    input Real user = 3.66;
    output Real Nu;
  protected
    Real gam;
  algorithm
    if corr == LumenTransfer.Leveque then
      Nu := 1.62*max(Re*Pr*dL, 1e-12)^(1/3);
    elseif corr == LumenTransfer.FullyDeveloped then
      Nu := 3.66;
    elseif corr == LumenTransfer.Gnielinski then
      Nu := gnielinski(max(Re, 2300), Pr, dL);
    elseif corr == LumenTransfer.UserConstant then
      Nu := user;
    else
      if Re < 2300 then
        Nu := laminarTube(Re, Pr, dL);
      elseif Re < 1e4 then
        gam := (Re - 2300)/(1e4 - 2300);
        Nu := (1 - gam)*laminarTube(2300, Pr, dL) + gam*gnielinski(1e4, Pr, dL);
      else
        Nu := gnielinski(Re, Pr, dL);
      end if;
    end if;
  end lumenNumber;

  function shellNumber "Shell-side Sherwood or Nusselt number (floored at 'minimum')"
    extends Modelica.Icons.Function;
    input Real Re;
    input Real Pr "Pr for heat, Sc for mass";
    input Real Phi "Packing fraction";
    input Real dhL "Shell hydraulic diameter / fiber length";
    input ShellTransfer corr = ShellTransfer.Costello;
    input Real user = 3.0;
    input Real minimum = 0.5 "Floor that keeps a stagnant shell finite (not from a source; overridable)";
    output Real Nu;
  algorithm
    if corr == ShellTransfer.PrasadSirkar then
      Nu := 5.85*(1 - Phi)*dhL*max(Re, 0)^0.6*Pr^0.33;
    elseif corr == ShellTransfer.Hylle then
      Nu := 0.13*max(Re, 0)^0.64*Pr^0.38;
    elseif corr == ShellTransfer.UserConstant then
      Nu := user;
    else
      Nu := (0.53 - 0.58*Phi)*max(Re, 0)^0.53*Pr^0.33;
    end if;
    Nu := max(Nu, minimum);
  end shellNumber;

  function shellValid "true if the shell correlation is inside its published range"
    extends Modelica.Icons.Function;
    input Real Re;
    input Real Phi;
    input ShellTransfer corr;
    output Boolean ok;
  algorithm
    if corr == ShellTransfer.Costello then
      ok := Phi >= 0.04 and Phi <= 0.4 and Re >= 21 and Re <= 324;
    elseif corr == ShellTransfer.PrasadSirkar then
      ok := Phi >= 0.04 and Phi <= 0.4 and Re <= 500;
    elseif corr == ShellTransfer.Hylle then
      ok := Re >= 100 and Re <= 2000;
    else
      ok := true;
    end if;
  end shellValid;

  type CrossFlowTransfer = enumeration(
      YangCussler "Sh = 1.38 Re^0.34 Sc^0.33 (Yang & Cussler 1986, flow perpendicular to hollow fibers)",
      Zukauskas "Nu = C Re^m Pr^0.36, in-line tube banks (Zukauskas 1972): C, m = 0.9, 0.4 (Re < 100); 0.52, 0.5 (< 1000); 0.27, 0.63 (above)",
      Sekino "Sh = 0.048 Re^0.6 Sc^(1/3), Re on d_o and the interstitial velocity (Sekino 1995, radial-flow RO bundle)",
      SameAsAxial "Use the axial shell correlation in the end zones too",
      UserConstant "Sh = user value")
    "Shell-side correlation for the cross-flow end zones (Re on the fiber outer diameter and the frontal velocity)";

  function crossNumber "Sherwood or Nusselt number for flow across the fiber bundle"
    extends Modelica.Icons.Function;
    input Real Re "On d_o and the frontal (superficial) velocity";
    input Real Pr "Pr for heat, Sc for mass";
    input CrossFlowTransfer corr = CrossFlowTransfer.YangCussler;
    input Real user = 5;
    input Real minimum = 0.5;
    input Real Phi = 0.5 "Packing fraction (Sekino: interstitial velocity)";
    output Real Nu;
  protected
    Real R;
  algorithm
    R := max(Re, 0);
    if corr == CrossFlowTransfer.Sekino then
      Nu := 0.048*(R/(1 - Phi))^0.6*Pr^(1/3);
    elseif corr == CrossFlowTransfer.YangCussler then
      Nu := 1.38*R^0.34*Pr^0.33;
    elseif corr == CrossFlowTransfer.Zukauskas then
      Nu := if R < 100 then 0.9*R^0.4*Pr^0.36 elseif R < 1000 then 0.52*R^0.5*Pr^0.36 else 0.27*R^0.63*Pr^0.36;
    else
      Nu := user;
    end if;
    Nu := max(Nu, minimum);
  end crossNumber;

  function ergunGradient "Pressure gradient of flow across a fiber bed (Ergun, particle size = fiber diameter)"
    extends Modelica.Icons.Function;
    input Real Vs "Superficial (frontal) velocity, m/s";
    input Real eps "Bed porosity = 1 - packing fraction";
    input Real d "Fiber outer diameter";
    input Real rho;
    input Real mu;
    output Real g "Pa/m along the flow";
  algorithm
    g := 150*(1 - eps)^2/eps^3*mu*Vs/d^2 + 1.75*(1 - eps)/eps^3*rho*Vs^2/d;
  end ergunGradient;

  function mixingCellFibers "Fibers per statistical cell from lateral (transverse) mixing along the module"
    extends Modelica.Icons.Function;
    input Real D_T "Transverse diffusivity, m2/s (molecular: species diffusivity or thermal diffusivity)";
    input Real u "Mean shell-side axial velocity, m/s";
    input Real L "Fiber length, m";
    input Real Phi;
    input Real d_o;
    output Real N "Fibers inside a disk of diameter 2 l, l = sqrt(D_T L / u); at least 1";
  protected
    Real l;
  algorithm
    l := sqrt(D_T*L/max(u, 1e-9));
    N := max(1, Phi*(2*l)^2/d_o^2);
  end mixingCellFibers;

  function inverseNormal "Standard normal quantile (Acklam's rational approximation, |error| < 1.2e-9)"
    extends Modelica.Icons.Function;
    input Real p "Probability, 0 < p < 1";
    output Real z;
  protected
    constant Real a[6] = {-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02, 1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00};
    constant Real b[5] = {-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02, 6.680131188771972e+01, -1.328068155288572e+01};
    constant Real c[6] = {-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00, -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00};
    constant Real d[4] = {7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00, 3.754408661907416e+00};
    Real q; Real r;
  algorithm
    if p < 0.02425 then
      q := sqrt(-2*log(p));
      z := (((((c[1]*q + c[2])*q + c[3])*q + c[4])*q + c[5])*q + c[6])/((((d[1]*q + d[2])*q + d[3])*q + d[4])*q + 1);
    elseif p <= 1 - 0.02425 then
      q := p - 0.5;
      r := q*q;
      z := (((((a[1]*r + a[2])*r + a[3])*r + a[4])*r + a[5])*r + a[6])*q/(((((b[1]*r + b[2])*r + b[3])*r + b[4])*r + b[5])*r + 1);
    else
      q := sqrt(-2*log(1 - p));
      z := -(((((c[1]*q + c[2])*q + c[3])*q + c[4])*q + c[5])*q + c[6])/((((d[1]*q + d[2])*q + d[3])*q + d[4])*q + 1);
    end if;
  end inverseNormal;

  record ChannelLayout "Parallel shell channels for maldistribution"
    extends Modelica.Icons.Record;
    Real n_f "Fibers in the channel";
    Real Phi "Local packing fraction";
    Real A "Channel cross-section (fibers + fluid), m2";
    Real Ac "Free (fluid) flow area, m2";
    Real dh "Hydraulic diameter, m";
  end ChannelLayout;

  function channelLayout "Split the shell into a wall-bypass annulus and bulk channels with random-packing statistics"
    extends Modelica.Icons.Function;
    input Real n_f "Total fibers";
    input Real d_o;
    input Real d_sh;
    input Integer nCh "Number of channels (1 = uniform, no maldistribution)";
    input Real wallGap "Clearance between the bundle and the shell, m";
    input Real fibersPerCell "Fibers per statistical cell (1 = Voronoi cell of one fiber)";
    input Real sigma_user "Relative std. dev. of local packing; <= 0: from hard-disk statistics";
    output ChannelLayout ch[nCh];
    output Real sigma_rel "Relative standard deviation used";
  protected
    Real Ash; Real Af; Real Phi0; Real tw; Real Aw; Real Phiw; Real nfw; Real Ab; Real Phib; Real nfb; Real S0;
    Real Phik[max(nCh - 1, 1)]; Real meanPhi; Integer nb;
  algorithm
    Ash := Modelica.Constants.pi*d_sh^2/4;
    Af := Modelica.Constants.pi*d_o^2/4;
    Phi0 := n_f*Af/Ash;
    if nCh <= 1 then
      ch[1] := ChannelLayout(n_f=n_f, Phi=Phi0, A=Ash, Ac=Ash - n_f*Af,
        dh=4*(Ash - n_f*Af)/(n_f*Modelica.Constants.pi*d_o + Modelica.Constants.pi*d_sh));
      sigma_rel := 0;
    else
      // channel 1: wall annulus. Fiber centres cannot come closer than d_o/2 to the bundle edge, so the outer
      // d_o/2 layer holds fibers at half the bulk density; any clearance gap is empty.
      tw := wallGap + d_o/2;
      Aw := Ash - Modelica.Constants.pi*(d_sh - 2*tw)^2/4;
      Ab := Ash - Aw;
      // bulk density follows from conserving the fiber count: n_f Af = Phib Ab + 0.5 Phib (layer of d_o/2)
      Phib := n_f*Af/(Ab + 0.5*(Modelica.Constants.pi*(d_sh - 2*wallGap)^2/4 - Modelica.Constants.pi*(d_sh - 2*tw)^2/4));
      Phiw := 0.5*Phib*(Modelica.Constants.pi*(d_sh - 2*wallGap)^2/4 - Modelica.Constants.pi*(d_sh - 2*tw)^2/4)/Aw;
      nfw := Phiw*Aw/Af;
      ch[1] := ChannelLayout(n_f=nfw, Phi=Phiw, A=Aw, Ac=Aw*(1 - Phiw),
        dh=4*Aw*(1 - Phiw)/(nfw*Modelica.Constants.pi*d_o + Modelica.Constants.pi*d_sh));
      // bulk channels: equal areas, packing from the quantiles of a normal distribution whose spread follows the
      // 2-D hard-disk structure factor S(0) = (1 - Phi)^3/(1 + Phi) (scaled-particle theory)
      nb := nCh - 1;
      S0 := (1 - Phib)^3/(1 + Phib);
      sigma_rel := if sigma_user > 0 then sigma_user else sqrt(S0/max(fibersPerCell, 1e-3));
      for k in 1:nb loop
        Phik[k] := min(max(Phib*(1 + sigma_rel*(if nb == 1 then 0 else Correlations.inverseNormal((k - 0.5)/nb))), 0.02), 0.85);
      end for;
      meanPhi := sum(Phik)/nb;
      for k in 1:nb loop
        Phik[k] := Phik[k]*Phib/meanPhi "keep the bulk fiber count exact after clipping";
        nfb := Phik[k]*(Ab/nb)/Af;
        ch[k + 1] := ChannelLayout(n_f=nfb, Phi=Phik[k], A=Ab/nb, Ac=Ab/nb*(1 - Phik[k]),
          dh=d_o*(1 - Phik[k])/Phik[k]);
      end for;
    end if;
  end channelLayout;

  function channelSigma "Relative spread of local packing used by channelLayout"
    extends Modelica.Icons.Function;
    input Real n_f; input Real d_o; input Real d_sh; input Integer nCh; input Real wallGap; input Real fibersPerCell; input Real sigma_user;
    output Real sigma_rel;
  protected
    ChannelLayout ch[nCh];
  algorithm
    (ch, sigma_rel) := channelLayout(n_f, d_o, d_sh, nCh, wallGap, fibersPerCell, sigma_user);
  end channelSigma;

  function flowSplit "Split a shell flow over parallel channels so that every channel has the same pressure gradient"
    extends Modelica.Icons.Function;
    input Real Ac[:] "Free flow areas";
    input Real dh[size(Ac, 1)] "Hydraulic diameters";
    input Real V "Total volume flow, m3/s";
    input Real rho;
    input Real mu;
    input Friction corr;
    input Real f_user;
    output Real frac[size(Ac, 1)] "Volume-flow fraction of each channel";
  protected
    Integer n = size(Ac, 1); Real lo; Real hi; Real g; Real Vs; Real u[size(Ac, 1)];
  algorithm
    if n == 1 then
      frac := {1};
    else
      // laminar guess for the bracket, then bisection on the common pressure gradient (log scale)
      lo := 1e-12;
      hi := 1e12;
      for it in 1:200 loop
        g := sqrt(lo*hi);
        for k in 1:n loop
          u[k] := channelVelocity(g, dh[k], rho, mu, corr, f_user);
        end for;
        Vs := u*Ac;
        if Vs > V then
          hi := g;
        else
          lo := g;
        end if;
        if hi/lo < 1 + 1e-12 then
          break;
        end if;
      end for;
      frac := {u[k]*Ac[k]/max(Vs, 1e-300) for k in 1:n};
    end if;
  end flowSplit;

  function channelVelocity "Mean velocity that gives a pressure gradient g in a channel of hydraulic diameter dh"
    extends Modelica.Icons.Function;
    input Real g "Pa/m";
    input Real dh;
    input Real rho;
    input Real mu;
    input Friction corr;
    input Real f_user;
    output Real u;
  protected
    Real lo; Real hi; Real gm;
  algorithm
    lo := 0;
    hi := sqrt(2*g*dh/(rho*1e-6)) + g*dh^2/(32*mu) + 1;
    for it in 1:200 loop
      u := 0.5*(lo + hi);
      gm := frictionFactor(rho*u*dh/mu, corr, f_user)/dh*rho*u^2/2;
      if gm > g then
        hi := u;
      else
        lo := u;
      end if;
    end for;
  end channelVelocity;

  record EntranceInfo "Entrance-length diagnostics of the lumen stream"
    extends Modelica.Icons.Record;
    Real Re;
    Real Gz_mass "Re Sc d/L";
    Real Gz_heat "Re Pr d/L";
    Real devFrac_velocity "Hydrodynamic entrance length / fiber length (0.05 Re d / L), capped at 1";
    Real devFrac_mass "Concentration entrance length / fiber length (0.05 Re Sc d / L), capped at 1";
    Real devFrac_heat "Thermal entrance length / fiber length (0.05 Re Pr d / L), capped at 1";
  end EntranceInfo;

  function entranceInfo "Laminar entrance lengths relative to the fiber length"
    extends Modelica.Icons.Function;
    input Real Re;
    input Real Sc;
    input Real Pr;
    input Real d;
    input Real L;
    output EntranceInfo e;
  algorithm
    e := EntranceInfo(Re=Re, Gz_mass=Re*Sc*d/L, Gz_heat=Re*Pr*d/L,
      devFrac_velocity=min(1, 0.05*Re*d/L), devFrac_mass=min(1, 0.05*Re*Sc*d/L), devFrac_heat=min(1, 0.05*Re*Pr*d/L));
  end entranceInfo;

  annotation (Documentation(info="<html><p>All correlations are selectable per module. <code>Auto</code> switches
laminar / transitional / turbulent from the local Reynolds number. Modules report the regime and issue warnings
(not errors) when a correlation is used outside its published range.</p></html>"));
end Correlations;
