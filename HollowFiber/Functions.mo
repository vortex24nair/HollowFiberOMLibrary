within HollowFiber;
package Functions "Property functions, effectiveness relations and compressor work"
  extends Modelica.Icons.FunctionsPackage;
  import SI = Modelica.Units.SI;
  import C = HollowFiber.Constants;

  function psat "Saturation pressure of water (ASHRAE Hyland-Wexler; over ice below 0 degC). Not from the paper."
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    output SI.AbsolutePressure p;
  algorithm
    if T >= 273.15 then
      p := exp(-5.8002206e3/T + 1.3914993 - 4.8640239e-2*T + 4.1764768e-5*T^2
               - 1.4452093e-8*T^3 + 6.5459673*log(T));
    else
      p := exp(-5.6745359e3/T + 6.3925247 - 9.6778430e-3*T + 6.2215701e-7*T^2
               + 2.0747825e-9*T^3 - 9.4840240e-13*T^4 + 4.1635019*log(T));
    end if;
  end psat;

  function Tsat "Saturation temperature of water at pressure p (Newton iteration on psat)"
    extends Modelica.Icons.Function;
    input SI.AbsolutePressure p;
    output SI.Temperature T;
  protected
    Real f;
    Real dfdT;
    Integer iter;
  algorithm
    T := 300;
    iter := 0;
    f := 1;
    while abs(f) > 1e-10 and iter < 50 loop
      f := log(psat(T)) - log(p);
      dfdT := (log(psat(T + 0.01)) - log(psat(T - 0.01)))/0.02;
      T := T - f/dfdT;
      iter := iter + 1;
    end while;
  end Tsat;

  function Dva "Binary diffusion coefficient of water vapour in air (Marrero and Mason). Not from the paper."
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    input SI.AbsolutePressure p;
    output SI.DiffusionCoefficient D;
  algorithm
    D := 1.87e-10*T^2.072/(p/101325);
  end Dva;

  function mu_mix "Viscosity of an air/water-vapour mixture (mole-fraction weighted). Not from the paper."
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    input Real y_a "Mole fraction of dry air";
    output SI.DynamicViscosity mu;
  protected
    SI.DynamicViscosity mu_a;
    SI.DynamicViscosity mu_v;
  algorithm
    mu_a := 1.716e-5*(T/273.15)^1.5*(273.15 + 110.4)/(T + 110.4);
    mu_v := 8.02e-6 + 4.0e-8*(T - 273.15);
    mu := y_a*mu_a + (1 - y_a)*mu_v;
  end mu_mix;

  function lambda_mix "Thermal conductivity of an air/water-vapour mixture (mole-fraction weighted). Not from the paper."
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    input Real y_a "Mole fraction of dry air";
    output SI.ThermalConductivity lambda;
  algorithm
    lambda := y_a*(0.0241 + 7.6e-5*(T - 273.15)) + (1 - y_a)*(0.0171 + 8.0e-5*(T - 273.15));
  end lambda_mix;

  function h_ha "Enthalpy of humid air per kg dry air (ideal-gas psychrometrics, 0 degC reference)"
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    input Real w "Humidity ratio, kg_v/kg_a";
    output SI.SpecificEnthalpy h;
  algorithm
    h := C.cp_a*(T - 273.15) + w*(2501e3 + C.cp_v*(T - 273.15));
  end h_ha;

  function eps_counter "Counter-flow effectiveness, Eq. (56)"
    extends Modelica.Icons.Function;
    input Real NTU;
    input Real CR "Capacity ratio Cmin/Cmax";
    output Real eps;
  protected
    Real e;
  algorithm
    if abs(1 - CR) < 1e-6 then
      eps := NTU/(1 + NTU);
    else
      e := exp(-NTU*(1 - CR));
      eps := (1 - e)/(1 - CR*e);
    end if;
  end eps_counter;

  function eps_cross "Cross-flow effectiveness with the shell side mixed, Eq. (55)"
    extends Modelica.Icons.Function;
    input Real NTU;
    input Real CR "Capacity ratio Cmin/Cmax";
    input Boolean shellIsMin "true if the shell-side stream has Cmin";
    output Real eps;
  algorithm
    if shellIsMin then
      eps := 1 - exp(-(1/CR)*(1 - exp(-NTU*CR)));
    else
      eps := (1/CR)*(1 - exp(-CR*(1 - exp(-NTU))));
    end if;
  end eps_cross;

  function transferRate "epsilon*Cmin for one exchange (Eqs. 49-59): multiply by the inlet driving force"
    extends Modelica.Icons.Function;
    input Real UA "Overall coefficient times area";
    input Real C_lu "Lumen-side capacity";
    input Real C_sh "Shell-side capacity";
    input Boolean crossFlow "true: Eq. (55); false: Eq. (56)";
    output Real epsCmin;
  protected
    Real Cmin;
    Real Cmax;
    Real eps;
  algorithm
    Cmin := min(C_lu, C_sh);
    Cmax := max(C_lu, C_sh);
    if crossFlow then
      eps := eps_cross(UA/Cmin, Cmin/Cmax, C_sh <= C_lu);
    else
      eps := eps_counter(UA/Cmin, Cmin/Cmax);
    end if;
    epsCmin := eps*Cmin;
  end transferRate;

  function logMean "Log-mean of two differences, protected against a = b"
    extends Modelica.Icons.Function;
    input Real a;
    input Real b;
    output Real lm;
  algorithm
    if abs(a - b) <= 1e-9*max(abs(a), abs(b)) then
      lm := 0.5*(a + b);
    else
      lm := (a - b)/log(a/b);
    end if;
  end logMean;

  function P_porous "Porous support layer permeability, Eqs. (29)-(31), in mol/(m.s.Pa)"
    extends Modelica.Icons.Function;
    input SI.Temperature T;
    input Real y_other "Mole fraction of the OTHER species (y_a for vapour, y_v for air)";
    input Real R_s(unit="J/(kg.K)") "Specific gas constant of the permeating species";
    input SI.AbsolutePressure p "Total pressure in the pores (for molecular diffusion)";
    input SI.Length d_p "Pore size";
    input Real eps_p "Porosity";
    input Real tau_p "Tortuosity";
    output Real P(unit="mol/(m.s.Pa)");
  protected
    SI.DiffusionCoefficient D_K;
    SI.DiffusionCoefficient D_M;
  algorithm
    D_K := eps_p/tau_p*d_p/3*sqrt(8*R_s*T/Modelica.Constants.pi);
    D_M := eps_p/tau_p*Dva(T, p);
    // Eq. (29) with the universal gas constant so that P is molar (consistent with Eq. 42)
    P := 1/(C.R*T*(y_other/D_K + 1/D_M));
  end P_porous;

  function mixGas "Gas constant and heat capacity ratio of a vapour/air mixture, Eqs. (68)-(69)"
    extends Modelica.Icons.Function;
    input SI.MassFlowRate m_v;
    input SI.MassFlowRate m_a;
    output Real R_va(unit="J/(kg.K)");
    output Real gamma;
  protected
    Real n_v;
    Real n_a;
  algorithm
    n_v := m_v/C.M_v;
    n_a := m_a/C.M_a;
    R_va := (n_v + n_a)*C.R/(m_v + m_a);
    gamma := (n_a*C.gamma_a + n_v*C.gamma_v)/(n_a + n_v);
  end mixGas;

  function isentropicWork "Specific isentropic compression work of an ideal gas, Eq. (71)"
    extends Modelica.Icons.Function;
    input Real R_va(unit="J/(kg.K)");
    input Real gamma;
    input SI.Temperature T_suc;
    input Real r_p "Pressure ratio";
    output SI.SpecificEnergy w;
  algorithm
    w := gamma/(gamma - 1)*R_va*T_suc*(r_p^((gamma - 1)/gamma) - 1);
  end isentropicWork;

  function vacuumPumpPower "Multi-stage fixed volume-ratio vacuum pump, Eqs. (67)-(72)"
    extends Modelica.Icons.Function;
    input SI.MassFlowRate m_v;
    input SI.MassFlowRate m_a;
    input SI.AbsolutePressure p_suc;
    input SI.AbsolutePressure p_dis;
    input SI.Temperature T_suc "Suction temperature of every stage (intercooled)";
    input Integer nStages;
    input Real r_V "Built-in volume ratio";
    input Real eta_rel "Relative efficiency eta_is/eta_ad";
    output SI.Power W;
    output Real r_p_stage;
    output Real eta_is_last "Isentropic efficiency of the last stage";
  protected
    Real R_va;
    Real gamma;
    SI.AbsolutePressure ps;
    SI.AbsolutePressure pd;
    SI.AbsolutePressure p_ad;
    SI.SpecificVolume v_ad;
    SI.SpecificEnergy w_is;
    SI.SpecificEnergy w_ad;
    Real eta_ad;
  algorithm
    (R_va, gamma) := mixGas(m_v, m_a);
    r_p_stage := (p_dis/p_suc)^(1/nStages);
    W := 0;
    ps := p_suc;
    eta_is_last := 0;
    for k in 1:nStages loop
      pd := r_p_stage*ps;
      w_is := isentropicWork(R_va, gamma, T_suc, r_p_stage);
      w_ad := isentropicWork(R_va, gamma, T_suc, r_V^gamma);
      p_ad := r_V^gamma*ps;
      v_ad := R_va*T_suc/(ps*r_V);
      eta_ad := w_is/(w_ad + v_ad*(pd - p_ad));
      eta_is_last := eta_rel*eta_ad;
      W := W + (m_v + m_a)*w_is/eta_is_last;
      ps := pd;
    end for;
  end vacuumPumpPower;

  function rmSegment "One segment of the discretized rejection module (Sec. 3.3.3 and 3.3.5)"
    extends Modelica.Icons.Function;
    // inlet states of the segment (lumen and shell inlet sides)
    input SI.Temperature T_l;
    input SI.AbsolutePressure p_l;
    input SI.MassFlowRate m_v_l;
    input SI.MassFlowRate m_a_l;
    input SI.Temperature T_s;
    input SI.AbsolutePressure p_s;
    input SI.MassFlowRate m_v_s;
    input SI.MassFlowRate m_a_s;
    // geometry
    input SI.Length d_o;
    input SI.Length d_i;
    input SI.Length d_m;
    input SI.Length dh_sh;
    input SI.Area Ac_lu;
    input SI.Area Ac_sh;
    input SI.Length L_f;
    input Real Phi;
    input SI.Area A_seg;
    input SI.Length dz;
    input Real SumK_seg;
    input SI.ThermalConductivity lambda_m;
    // membrane
    input Real P_dv(unit="mol/(m.s.Pa)");
    input Real alpha;
    input SI.Length d_p;
    input Real eps_p;
    input Real tau_p;
    input Boolean crossFlow;
    input Boolean limitSh = false "true: lumen Sh and Nu not below the fully developed value 3.66";
    output SI.MassFlowRate dm_v "Vapour transferred lumen -> shell";
    output SI.MassFlowRate dm_a "Air transferred shell -> lumen";
    output SI.HeatFlowRate dQ "Sensible heat lumen -> shell";
    output SI.PressureDifference dp_l "Lumen pressure drop over the segment";
    output SI.PressureDifference dp_s "Shell pressure drop over the segment";
    output Real U_mv(unit="kg/(m2.s.Pa)");
  protected
    Real n_l; Real n_s; Real ya_l; Real ya_s;
    SI.AbsolutePressure pv_l; SI.AbsolutePressure pa_l;
    SI.AbsolutePressure pv_s; SI.AbsolutePressure pa_s;
    SI.Density rho_l; SI.Density rho_s;
    SI.DynamicViscosity mu_l; SI.DynamicViscosity mu_s;
    Real G_l; Real G_s; Real Re_l; Real Re_s;
    SI.DiffusionCoefficient D_l; SI.DiffusionCoefficient D_s;
    Real Sc_l; Real Sc_s; Real Pr_l; Real Pr_s;
    Real cp_l; Real cp_s; Real lam_l; Real lam_s;
    Real k_l; Real k_s; Real h_l; Real h_s; Real cc;
    Real P_pv; Real P_pa; Real U_ma; Real U_h;
    Real Cv_l; Real Cv_s; Real Ca_l; Real Ca_s; Real Ch_l; Real Ch_s;
  algorithm
    // composition and partial pressures (ideal gas mixture)
    n_l := m_v_l/C.M_v + m_a_l/C.M_a;
    n_s := m_v_s/C.M_v + m_a_s/C.M_a;
    ya_l := (m_a_l/C.M_a)/n_l;
    ya_s := (m_a_s/C.M_a)/n_s;
    pv_l := p_l*(1 - ya_l);  pa_l := p_l*ya_l;
    pv_s := p_s*(1 - ya_s);  pa_s := p_s*ya_s;
    rho_l := p_l*(m_v_l + m_a_l)/(n_l*C.R*T_l);
    rho_s := p_s*(m_v_s + m_a_s)/(n_s*C.R*T_s);
    mu_l := mu_mix(T_l, ya_l);
    mu_s := mu_mix(T_s, ya_s);
    // Eq. (34)-(36)
    G_l := (m_v_l + m_a_l)/Ac_lu;
    G_s := (m_v_s + m_a_s)/Ac_sh;
    Re_l := G_l*d_i/mu_l;
    Re_s := G_s*dh_sh/mu_s;
    D_l := Dva(T_l, p_l);
    D_s := Dva(T_s, p_s);
    Sc_l := mu_l/(rho_l*D_l);
    Sc_s := mu_s/(rho_s*D_s);
    cp_l := (m_a_l*C.cp_a + m_v_l*C.cp_v)/(m_a_l + m_v_l);
    cp_s := (m_a_s*C.cp_a + m_v_s*C.cp_v)/(m_a_s + m_v_s);
    lam_l := lambda_mix(T_l, ya_l);
    lam_s := lambda_mix(T_s, ya_s);
    Pr_l := mu_l*cp_l/lam_l;
    Pr_s := mu_s*cp_s/lam_s;
    // lumen: Leveque, Eq. (38); heat via Chilton-Colburn analogy
    k_l := max(1.62*(d_i/L_f*Re_l*Sc_l)^(1/3), if limitSh then 3.66 else 0)*D_l/d_i;
    h_l := max(1.62*(d_i/L_f*Re_l*Pr_l)^(1/3), if limitSh then 3.66 else 0)*lam_l/d_i;
    // shell: Costello et al., Eq. (37); heat via Chilton-Colburn analogy
    cc := (0.53 - 0.58*Phi)*Re_s^0.53;
    k_s := cc*Sc_s^0.33*D_s/dh_sh;
    h_s := cc*Pr_s^0.33*lam_s/dh_sh;
    // porous layer sits on the shell side (d_m = d_o - 2 t_p), Eqs. (29)-(31)
    P_pv := P_porous(T_s, ya_s, C.R_v, p_s, d_p, eps_p, tau_p);
    P_pa := P_porous(T_s, 1 - ya_s, C.R_a, p_s, d_p, eps_p, tau_p);
    // Eq. (41)-(43)
    U_mv := 1/(C.R_v*T_l/k_l*d_o/d_i + log(d_m/d_i)*d_o/(2*P_dv*C.M_v)
               + log(d_o/d_m)*d_o/(2*P_pv*C.M_v) + C.R_v*T_s/k_s);
    U_ma := 1/(C.R_a*T_l/k_l*d_o/d_i + log(d_m/d_i)*d_o/(2*(P_dv/alpha)*C.M_a)
               + log(d_o/d_m)*d_o/(2*P_pa*C.M_a) + C.R_a*T_s/k_s);
    U_h := 1/(1/h_l*d_o/d_i + log(d_o/d_i)*d_o/(2*lambda_m) + 1/h_s);
    // capacities, Eqs. (44)-(48). m_a*k_w/p_a == M_v*n/p and m_v/(k_w*p_v) == M_a*n/p (same algebra,
    // but stays finite when one species vanishes)
    Cv_l := C.M_v*n_l/p_l;  Cv_s := C.M_v*n_s/p_s;
    Ca_l := C.M_a*n_l/p_l;  Ca_s := C.M_a*n_s/p_s;
    Ch_l := (m_v_l + m_a_l)*cp_l;  Ch_s := (m_v_s + m_a_s)*cp_s;
    // Eqs. (57)-(59) with the inlet driving forces of this segment
    dm_v := transferRate(U_mv*A_seg, Cv_l, Cv_s, crossFlow)*(pv_l - pv_s);
    dm_a := transferRate(U_ma*A_seg, Ca_l, Ca_s, crossFlow)*(pa_s - pa_l);
    dQ := transferRate(U_h*A_seg, Ch_l, Ch_s, crossFlow)*(T_l - T_s);
    // Eq. (61), laminar f = 64/Re, entrance/exit losses spread over the segments
    dp_l := 0.5*G_l^2/rho_l*(64/Re_l*dz/d_i + SumK_seg);
    dp_s := 0.5*G_s^2/rho_s*(64/Re_s*dz/dh_sh + SumK_seg);
  end rmSegment;

  record GasState "State of a moist-gas stream"
    extends Modelica.Icons.Record;
    SI.Temperature T;
    SI.AbsolutePressure p;
    SI.MassFlowRate m_v;
    SI.MassFlowRate m_a;
  end GasState;

  record ModuleData "Geometry and membrane data passed to the rejection-module functions"
    extends Modelica.Icons.Record;
    SI.Length d_sh;
    SI.Length d_o;
    SI.Length d_i;
    SI.Length d_m;
    SI.Length dh_sh;
    SI.Area Ac_lu;
    SI.Area Ac_sh;
    SI.Length L_f;
    Real Phi;
    SI.Area A_o;
    Real SumK;
    SI.ThermalConductivity lambda_m;
    Real P_dv(unit="mol/(m.s.Pa)");
    Real alpha;
    SI.Length d_p;
    Real eps_p;
    Real tau_p;
    Boolean limitSh;
  end ModuleData;

  function rmMarch "Fig. 5(b): march from the lumen inlet with a guessed shell OUTLET state"
    extends Modelica.Icons.Function;
    input GasState lumenIn;
    input GasState shellOutGuess;
    input ModuleData md;
    input Integer n "Number of segments";
    output GasState shellInCalc "Back-calculated shell inlet";
    output GasState lumenOut;
    output SI.AbsolutePressure p_v_l[n + 1] "Lumen vapour partial pressure profile";
    output SI.AbsolutePressure p_v_s[n + 1] "Shell vapour partial pressure profile";
    output SI.Temperature T_l[n + 1] "Lumen temperature profile";
    output SI.Temperature T_s[n + 1] "Shell temperature profile";
  protected
    SI.Temperature Tl; SI.AbsolutePressure pl; SI.MassFlowRate mvl; SI.MassFlowRate mal;
    SI.Temperature Ts; SI.AbsolutePressure ps; SI.MassFlowRate mvs; SI.MassFlowRate mas;
    SI.MassFlowRate dmv; SI.MassFlowRate dma; SI.HeatFlowRate dQ;
    SI.PressureDifference dpl; SI.PressureDifference dps; Real Umv;
    Real Chl; Real Chs;
    Boolean cross;
  algorithm
    Tl := lumenIn.T; pl := lumenIn.p; mvl := lumenIn.m_v; mal := lumenIn.m_a;
    Ts := shellOutGuess.T; ps := shellOutGuess.p; mvs := shellOutGuess.m_v; mas := shellOutGuess.m_a;
    p_v_l[1] := pl*(mvl/C.M_v)/(mvl/C.M_v + mal/C.M_a);
    p_v_s[1] := ps*(mvs/C.M_v)/(mvs/C.M_v + mas/C.M_a);
    T_l[1] := Tl;
    T_s[1] := Ts;
    for i in 1:n loop
      cross := (i - 1) < 0.5*md.d_sh/md.L_f*n or (i - 1) >= (md.L_f - 0.5*md.d_sh)/md.L_f*n;
      (dmv, dma, dQ, dpl, dps, Umv) := rmSegment(Tl, pl, mvl, mal, Ts, ps, mvs, mas,
        md.d_o, md.d_i, md.d_m, md.dh_sh, md.Ac_lu, md.Ac_sh, md.L_f, md.Phi, md.A_o/n, md.L_f/n,
        md.SumK/n, md.lambda_m, md.P_dv, md.alpha, md.d_p, md.eps_p, md.tau_p, cross, md.limitSh);
      Chl := (mvl + mal)*(mal*C.cp_a + mvl*C.cp_v)/(mal + mvl);
      Chs := (mvs + mas)*(mas*C.cp_a + mvs*C.cp_v)/(mas + mvs);
      // lumen moves downstream; the shell moves UPSTREAM (it flows the other way)
      Tl := Tl - dQ/Chl;  pl := pl - dpl;  mvl := max(mvl - dmv, 1e-12);  mal := mal + dma;
      Ts := Ts - dQ/Chs;  ps := ps + dps;  mvs := max(mvs - dmv, 1e-12);  mas := mas + dma;
      p_v_l[i + 1] := pl*(mvl/C.M_v)/(mvl/C.M_v + mal/C.M_a);
      p_v_s[i + 1] := ps*(mvs/C.M_v)/(mvs/C.M_v + mas/C.M_a);
      T_l[i + 1] := Tl;
      T_s[i + 1] := Ts;
    end for;
    shellInCalc := GasState(T=Ts, p=ps, m_v=mvs, m_a=mas);
    lumenOut := GasState(T=Tl, p=pl, m_v=mvl, m_a=mal);
  end rmMarch;

  function rmShooting "Newton iteration on the guessed shell-outlet state until the shell inlet matches (Fig. 5b)"
    extends Modelica.Icons.Function;
    input GasState lumenIn;
    input GasState shellIn;
    input ModuleData md;
    input Integer n;
    input Real tol = 1e-10 "Convergence tolerance on scaled residuals (paper: 0.1 % relative)";
    input Integer maxIter = 30;
    output GasState lumenOut;
    output GasState shellOut;
    output Real iterations;
    output SI.AbsolutePressure p_v_l[n + 1];
    output SI.AbsolutePressure p_v_s[n + 1];
    output SI.Temperature T_l[n + 1];
    output SI.Temperature T_s[n + 1];
  protected
    Real x[4];
    Real xp[4];
    Real r[4];
    Real rp[4];
    Real J[4, 4];
    Real target[4];
    Real scale[4];
    GasState sIn;
    Integer it;
    Boolean done;
  algorithm
    target := {shellIn.T, shellIn.p, shellIn.m_v, shellIn.m_a};
    scale := {1, 1e3, max(shellIn.m_v, 1e-6), shellIn.m_a};
    x := {shellIn.T, shellIn.p - 500, shellIn.m_v + 0.9*lumenIn.m_v, shellIn.m_a};
    it := 0;
    done := false;
    while not done and it < maxIter loop
      (sIn, lumenOut) := rmMarch(lumenIn, GasState(T=x[1], p=x[2], m_v=x[3], m_a=x[4]), md, n);
      r := ({sIn.T, sIn.p, sIn.m_v, sIn.m_a} - target) ./ scale;
      if max(abs(r)) < tol then
        done := true;
      else
        for k in 1:4 loop
          xp := x;
          xp[k] := x[k] + 1e-6*scale[k];
          (sIn, lumenOut) := rmMarch(lumenIn, GasState(T=xp[1], p=xp[2], m_v=xp[3], m_a=xp[4]), md, n);
          rp := ({sIn.T, sIn.p, sIn.m_v, sIn.m_a} - target) ./ scale;
          for m in 1:4 loop
            J[m, k] := (rp[m] - r[m])/(1e-6*scale[k]);
          end for;
        end for;
        x := x - Modelica.Math.Matrices.solve(J, r);
        it := it + 1;
      end if;
    end while;
    assert(done, "rmShooting: rejection module did not converge; check inputs or increase maxIter");
    (sIn, lumenOut, p_v_l, p_v_s, T_l, T_s) := rmMarch(lumenIn, GasState(T=x[1], p=x[2], m_v=x[3], m_a=x[4]), md, n);
    shellOut := GasState(T=x[1], p=x[2], m_v=x[3], m_a=x[4]);
    iterations := it;
  end rmShooting;

  annotation (Documentation(info="<html><p>Functions marked <i>Not from the paper</i> supply fluid properties that
the paper does not specify. Everything else implements a numbered equation of Oh et al. (2025).</p></html>"));
end Functions;
