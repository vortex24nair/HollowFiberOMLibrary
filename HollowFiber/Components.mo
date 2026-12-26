within HollowFiber;
package Components "Dryer, membrane modules, compressors and auxiliaries"
  extends Modelica.Icons.Package;
  import SI = Modelica.Units.SI;
  import C = HollowFiber.Constants;
  import F = HollowFiber.Functions;

  model ProcessAirSource "Dryer inlet air (state 1) defined by temperature, dew point and volume flow"
    extends HollowFiber.Icons.Source;
    parameter SI.Temperature T = 333.15 "Dryer inlet temperature (Table 2: 60 degC)";
    parameter SI.Temperature T_dp = 288.15 "Dryer inlet dew point (Table 2: 15 degC)";
    parameter SI.VolumeFlowRate V_flow = 11.3/60 "Dryer inlet volume flow (Table 2: 11.3 m3/min)";
    parameter SI.AbsolutePressure p = 101325 "Total pressure";
    Interfaces.GasOutlet outlet annotation (Placement(transformation(extent={{90,-10},{110,10}})));
    Modelica.Blocks.Interfaces.RealOutput w "Humidity ratio of this air, kg_v/kg_a"
      annotation (Placement(transformation(extent={{90,-60},{110,-40}})));
    SI.AbsolutePressure p_v "Vapour partial pressure";
  equation
    p_v = F.psat(T_dp);
    w = C.k_w*p_v/(p - p_v);
    outlet.p = p;
    outlet.T = T;
    outlet.m_a = V_flow*(p - p_v)/(C.R_a*T) "dry-air density times volume flow";
    outlet.m_v = outlet.m_a*w;
    

  end ProcessAirSource;

  model AmbientAirSource "Ambient air for the rejection-module shell side (state 8)"
    extends HollowFiber.Icons.Source;
    parameter SI.Temperature T = 293.15 "Ambient temperature (Table 2: 20 degC)";
    parameter Real phi = 0.5 "Ambient relative humidity (Table 2: 50 %)";
    parameter SI.AbsolutePressure p = 101325 "Ambient pressure";
    parameter SI.MassFlowRate m_a = 0.30
      "Dry-air flow to the RM shell side. In the paper this equals the evaporator air flow of Eq. (17); here it is an input";
    final parameter SI.AbsolutePressure p_v = phi*F.psat(T) "Ambient vapour partial pressure";
    Interfaces.GasOutlet outlet annotation (Placement(transformation(extent={{90,-10},{110,10}})));
  equation
    outlet.p = p;
    outlet.T = T;
    outlet.m_a = m_a;
    outlet.m_v = m_a*C.k_w*p_v/(p - p_v);
    

  end AmbientAirSource;

  model GasSink "Absorbs a gas stream and reports its state"
    extends HollowFiber.Icons.Sink;
    Interfaces.GasInlet inlet annotation (Placement(transformation(extent={{-110,-10},{-90,10}})));
    Real w "Humidity ratio of the absorbed stream";
    SI.AbsolutePressure p_v "Vapour partial pressure of the absorbed stream";
  equation
    w = inlet.m_v/inlet.m_a;
    p_v = inlet.p*(inlet.m_v/C.M_v)/(inlet.m_v/C.M_v + inlet.m_a/C.M_a);

  end GasSink;

  model Dryer "Isenthalpic dryer with drying effectiveness, Eqs. (1)-(4)"
    extends HollowFiber.Icons.Dryer;
    parameter Real eps_dry = 0.3 "Drying effectiveness (Table 2)";
    parameter SI.PressureDifference dp_dry = 200 "Dryer pressure drop (Table 2: 0.2 kPa)";
    parameter Boolean useAdiabaticSaturation = true
      "true: p_v,sat at the adiabatic-saturation state on the same enthalpy line; false: at the dryer outlet temperature (literal reading of Eq. 1)";
    Interfaces.GasInlet inlet annotation (Placement(transformation(extent={{-110,-10},{-90,10}})));
    Interfaces.GasOutlet outlet annotation (Placement(transformation(extent={{90,-10},{110,10}})));
    Real w_1 "Inlet humidity ratio";
    Real w_2 "Outlet humidity ratio";
    SI.AbsolutePressure p_v1 "Inlet vapour partial pressure";
    SI.AbsolutePressure p_v2 "Outlet vapour partial pressure";
    SI.AbsolutePressure p_vsat "Maximum vapour partial pressure in Eq. (1)";
    SI.AbsolutePressure p_2 "Outlet total pressure, Eq. (2)";
    SI.SpecificEnthalpy h_1 "Inlet enthalpy per kg dry air";
    SI.Temperature T_2(start=310) "Outlet temperature, Eq. (4)";
    SI.Temperature T_as(start=300) "Adiabatic-saturation temperature (or T_2)";
    SI.MassFlowRate m_evap "Water evaporated from the product";
  equation
    w_1 = inlet.m_v/inlet.m_a;
    p_v1 = inlet.p*w_1/(C.k_w + w_1);
    h_1 = F.h_ha(inlet.T, w_1);
    p_2 = inlet.p - dp_dry;
    if useAdiabaticSaturation then
      F.h_ha(T_as, C.k_w*F.psat(T_as)/(p_2 - F.psat(T_as))) = h_1;
    else
      T_as = T_2;
    end if;
    p_vsat = F.psat(T_as);
    eps_dry = (p_v2 - p_v1)/(p_vsat - p_v1) "Eq. (1)";
    w_2 = C.k_w*p_v2/(p_2 - p_v2) "Eq. (3)";
    F.h_ha(T_2, w_2) = h_1 "Eq. (4): isenthalpic, h_2 = h_1";
    m_evap = inlet.m_a*(w_2 - w_1);
    outlet.p = p_2;
    outlet.T = T_2;
    outlet.m_a = inlet.m_a;
    outlet.m_v = inlet.m_a*w_2;

  end Dryer;

  partial model PartialFiberModule "Hollow fiber geometry (Eqs. 20-28) and membrane properties (Eqs. 32-33)"
    parameter SI.Length d_sh = 0.4 "Shell diameter";
    parameter Real r_Ld = 2 "Length-to-diameter ratio L_f/d_sh, Eq. (26)";
    parameter Real Phi = 0.8 "Packing fraction, Eq. (20)";
    parameter SI.Length d_o = 1.5e-3 "Fiber outer diameter";
    parameter Real r_td = 0.1 "Porous-wall thickness-to-diameter ratio t_p/d_o, Eq. (27)";
    parameter SI.Length t_d = 1.5e-6 "Dense layer thickness";
    parameter Real P_dv_Barrer = 1e5 "Dense layer H2O permeability, Barrer";
    parameter Real alpha = 1e5 "H2O/N2 selectivity, Eq. (33)";
    parameter SI.Length d_p = 0.2e-6 "Porous layer pore size";
    parameter Real eps_p = 0.5 "Porous layer porosity";
    parameter Real tau_p = 3 "Porous layer tortuosity";
    parameter Real SumK = 1.5 "Entrance + exit loss coefficient (not given in the paper)";
    parameter Boolean limitSh = false
      "false: Leveque Eq. (38) as in the paper; true: lumen Sh/Nu not below 3.66 (fully developed laminar flow, low Graetz numbers)";
    parameter Real eta_fan = 0.75 "Fan efficiency (Table 2)";
    parameter Real eta_mot = 0.90 "Motor efficiency (Table 2)";
    // geometry, Eqs. (20)-(28)
    final parameter Real n_f = Phi*d_sh^2/d_o^2 "Number of fibers, Eq. (20)";
    final parameter SI.Length t_p = r_td*d_o "Porous layer thickness, Eq. (27)";
    final parameter SI.Length d_m = d_o - 2*t_p "Dense/porous interface diameter";
    final parameter SI.Length d_i = d_m - 2*t_d "Fiber inner diameter (dense layer on the inside)";
    final parameter SI.Length L_f = r_Ld*d_sh "Fiber length, Eq. (26)";
    final parameter SI.Area Ac_sh = (1 - Phi)*Modelica.Constants.pi*d_sh^2/4 "Shell flow area, Eq. (21)";
    final parameter SI.Area Ac_lu = n_f*Modelica.Constants.pi*d_i^2/4 "Lumen flow area, Eq. (22)";
    final parameter SI.Length d_c = d_o*Phi^(-0.5) "Happel free-surface diameter, Eq. (23)";
    final parameter SI.Length dh_sh = d_c - d_o "Shell hydraulic diameter, Eq. (24)";
    final parameter SI.Length dh_lu = d_i "Lumen hydraulic diameter, Eq. (25)";
    final parameter SI.Area A_o = n_f*Modelica.Constants.pi*d_o*L_f "Membrane area (outer), Eq. (28)";
    final parameter Real P_dv(unit="mol/(m.s.Pa)") = P_dv_Barrer*C.Barrer "Eq. (32), SI";
    final parameter Real P_da(unit="mol/(m.s.Pa)") = P_dv/alpha "Eq. (33)";
  end PartialFiberModule;

  model DehumidificationModule "DM: feed air in the lumen, vacuum on the shell side (Sec. 3.3.4, Eqs. 60-65)"
    extends HollowFiber.Icons.Module;
    extends PartialFiberModule(r_Ld=2, Phi=0.8);
    Interfaces.GasInlet inlet "Dryer outlet air, state 2" annotation (Placement(transformation(extent={{-110,-10},{-90,10}})));
    Interfaces.GasOutlet outlet "Dehumidified air, state 3'" annotation (Placement(transformation(extent={{90,-10},{110,10}})));
    Interfaces.GasOutlet permeate "Permeate (vacuum) side, state 4" annotation (Placement(transformation(extent={{-10,-110},{10,-90}})));
    Modelica.Blocks.Interfaces.RealInput w_set "Target outlet humidity ratio (= dryer inlet humidity ratio)"
      annotation (Placement(transformation(extent={{-20,-20},{20,20}}, rotation=-90, origin={0,110})));
    SI.Temperature T "Module temperature (isothermal)";
    Real w_2 "Feed humidity ratio";
    SI.AbsolutePressure p_v2 "Feed vapour partial pressure";
    SI.AbsolutePressure p_a2 "Feed air partial pressure";
    SI.AbsolutePressure p_3 "Lumen outlet total pressure";
    SI.AbsolutePressure p_v3(start=1700) "Lumen outlet vapour partial pressure, Eq. (62)";
    SI.AbsolutePressure p_a3 "Lumen outlet air partial pressure";
    SI.AbsolutePressure p_v4(start=1650) "Permeate vapour partial pressure, Eq. (63)";
    SI.AbsolutePressure p_a4(start=100, min=0) "Permeate air partial pressure, Eq. (64)";
    SI.AbsolutePressure p_4 "Permeate (vacuum) total pressure";
    SI.MassFlowRate m_v4 "Permeated vapour, Eq. (60)";
    SI.MassFlowRate m_a4 "Permeated air, Eq. (64)";
    SI.Density rho "Feed density";
    SI.DynamicViscosity mu "Feed viscosity";
    Real G(unit="kg/(m2.s)") "Lumen mass flux";
    Real Re "Lumen Reynolds number, Eq. (34)";
    SI.PressureDifference dp "Lumen pressure drop, Eq. (61)";
    SI.DiffusionCoefficient D "Vapour-air diffusivity in the feed";
    Real Sc "Schmidt number, Eq. (36)";
    Real Gz "Graetz number";
    Real Sh "Lumen Sherwood number, Eq. (38)";
    Real k_lu(unit="m/s") "Lumen mass transfer coefficient, Eq. (40)";
    Real P_pv(unit="mol/(m.s.Pa)") "Porous layer vapour permeability, Eq. (29)";
    Real P_pa(unit="mol/(m.s.Pa)") "Porous layer air permeability, Eq. (29)";
    Real U_mv(unit="kg/(m2.s.Pa)") "Overall vapour coefficient, Eq. (42)";
    Real U_ma(unit="kg/(m2.s.Pa)") "Overall air coefficient, Eq. (43)";
    Real X "U_mv*A_o*(p_v2-p_v3)/m_v4 = ln((p_v2-p_v4)/(p_v3-p_v4))";
    Real NTU_v "Vapour NTU, Eq. (53)";
    Real eps_v "Latent effectiveness (p_v2-p_v3)/(p_v2-p_v4)";
    Real permeance_GPU "Overall vapour permeance incl. lumen boundary layer, GPU";
    Real w_3real "Outlet humidity ratio with air loss, Eq. (65)";
    Real selectivity_actual "m_v4/m_a4 on a molar basis";
    SI.VolumeFlowRate V_flow "Feed volume flow";
    SI.Power W_fan "Fan power for the lumen pressure drop, Eq. (80)";
  equation
    T = inlet.T;
    w_2 = inlet.m_v/inlet.m_a;
    p_v2 = inlet.p*w_2/(C.k_w + w_2);
    p_a2 = inlet.p - p_v2;
    // hydraulics, Eqs. (34), (61)
    rho = p_a2/(C.R_a*T) + p_v2/(C.R_v*T);
    mu = F.mu_mix(T, p_a2/inlet.p);
    G = (inlet.m_a + inlet.m_v)/Ac_lu;
    Re = G*dh_lu/mu;
    dp = 0.5*G^2/rho*(64/Re*L_f/dh_lu + SumK);
    p_3 = inlet.p - dp;
    // required removal, Eqs. (60) and (62)
    m_v4 = inlet.m_a*(w_2 - w_set);
    m_v4 = inlet.m_a*(C.k_w/p_a2 + C.k_w/(p_3 - p_v3))/2*(p_v2 - p_v3);
    p_a3 = p_3 - p_v3;
    // lumen convective coefficient, Eqs. (36), (38), (40); shell side neglected (vacuum, Sec. 3.3.4)
    D = F.Dva(T, inlet.p);
    Sc = mu/(rho*D);
    Gz = dh_lu/L_f*Re*Sc;
    Sh = if limitSh then max(1.62*Gz^(1/3), 3.66) else 1.62*Gz^(1/3);
    k_lu = Sh*D/dh_lu;
    // porous layer on the vacuum side, Eqs. (29)-(31)
    P_pv = F.P_porous(T, p_a4/p_4, C.R_v, p_4, d_p, eps_p, tau_p);
    P_pa = F.P_porous(T, p_v4/p_4, C.R_a, p_4, d_p, eps_p, tau_p);
    // overall coefficients, Eqs. (42)-(43) without the shell term
    U_mv = 1/(C.R_v*T/k_lu*d_o/d_i + log(d_m/d_i)*d_o/(2*P_dv*C.M_v) + log(d_o/d_m)*d_o/(2*P_pv*C.M_v));
    U_ma = 1/(C.R_a*T/k_lu*d_o/d_i + log(d_m/d_i)*d_o/(2*P_da*C.M_a) + log(d_o/d_m)*d_o/(2*P_pa*C.M_a));
    // Eq. (63) solved explicitly for p_v4
    X = U_mv*A_o*(p_v2 - p_v3)/m_v4;
    p_v4 = (p_v2 - p_v3*exp(X))/(1 - exp(X));
    // Eq. (64): air permeation sets the air partial pressure on the vacuum side
    m_a4 = U_ma*A_o*F.logMean(p_a2 - p_a4, p_a3 - p_a4);
    m_v4*p_a4 = C.k_w*p_v4*m_a4;
    p_4 = p_v4 + p_a4;
    // diagnostics
    NTU_v = U_mv*A_o/(inlet.m_a*C.k_w/p_a2);
    eps_v = (p_v2 - p_v3)/(p_v2 - p_v4);
    permeance_GPU = U_mv/C.M_v/C.GPU;
    w_3real = (inlet.m_v - m_v4)/(inlet.m_a - m_a4) "Eq. (65)";
    selectivity_actual = (m_v4/C.M_v)/(m_a4/C.M_a);
    V_flow = (inlet.m_a + inlet.m_v)/rho;
    W_fan = V_flow*dp/(eta_fan*eta_mot) "Eq. (80)";
    // ports
    outlet.p = p_3;
    outlet.T = T;
    outlet.m_a = inlet.m_a - m_a4;
    outlet.m_v = inlet.m_v - m_v4;
    permeate.p = p_4;
    permeate.T = T;
    permeate.m_a = m_a4;
    permeate.m_v = m_v4;
    annotation (Icon(graphics={Rectangle(extent={{-6,-40},{6,-48}}, lineColor={70,70,70}, fillColor={150,155,160}, fillPattern=FillPattern.Solid), Line(points={{0,-48},{0,-100}}, color={0,127,255}, thickness=0.5)}));

  end DehumidificationModule;

  model WaterVaporCompressor "WVC between DM and RM, Eqs. (67)-(69), (75)-(76)"
    extends HollowFiber.Icons.Compressor;
    parameter SI.AbsolutePressure p_v_amb = 1169 "Vapour partial pressure at the RM shell inlet (ambient, state 8)";
    parameter SI.PressureDifference dp_v_RM = 3000 "Target RM inlet vapour partial pressure difference (Table 2: 3 kPa)";
    parameter Real eta_is = 0.7 "Isentropic efficiency (constant, Sec. 3.4)";
    parameter SI.TemperatureDifference dT_SH = 5 "Discharge superheat, Eq. (75)";
    Interfaces.GasInlet inlet "State 4" annotation (Placement(transformation(extent={{-110,-10},{-90,10}})));
    Interfaces.GasOutlet outlet "State 5" annotation (Placement(transformation(extent={{90,-10},{110,10}})));
    Modelica.Blocks.Interfaces.RealOutput T_sat_dis(unit="K") "Saturation temperature at the discharge vapour pressure"
      annotation (Placement(transformation(extent={{-10,-10},{10,10}}, rotation=90, origin={0,110})));
    SI.AbsolutePressure p_v_suc "Suction vapour partial pressure (p_v,vac)";
    SI.AbsolutePressure p_v_dis "Discharge vapour partial pressure";
    Real r_p "Pressure ratio, Eq. (76)";
    Real R_va(unit="J/(kg.K)") "Mixture gas constant, Eq. (68)";
    Real gamma "Mixture heat capacity ratio, Eq. (69)";
    SI.Power W "Power, Eq. (67)";
    SI.Temperature T_dis_adiabatic "Adiabatic discharge temperature, Eq. (74) (diagnostic only)";
  equation
    p_v_suc = inlet.p*(inlet.m_v/C.M_v)/(inlet.m_v/C.M_v + inlet.m_a/C.M_a);
    r_p = (p_v_amb + dp_v_RM)/p_v_suc;
    p_v_dis = r_p*p_v_suc;
    (R_va, gamma) = F.mixGas(inlet.m_v, inlet.m_a);
    W = (inlet.m_v + inlet.m_a)/eta_is*F.isentropicWork(R_va, gamma, inlet.T, r_p);
    T_dis_adiabatic = inlet.T + W/((inlet.m_v + inlet.m_a)*gamma/(gamma - 1)*R_va);
    T_sat_dis = F.Tsat(p_v_dis);
    outlet.p = r_p*inlet.p;
    outlet.T = T_sat_dis + dT_SH;
    outlet.m_a = inlet.m_a;
    outlet.m_v = inlet.m_v;

  end WaterVaporCompressor;

  model VacuumPump "Two-stage screw vacuum pump discharging to ambient, Eqs. (67)-(75)"
    extends HollowFiber.Icons.Pump;
    parameter SI.AbsolutePressure p_dis = 101325 "Discharge (ambient) pressure";
    parameter Integer nStages = 2 "Number of stages, equal pressure ratio per stage";
    parameter Real r_V = 2 "Built-in volume ratio (Table 2)";
    parameter Real eta_rel = 0.7 "Relative efficiency eta_is/eta_ad (Table 2 footnote)";
    parameter SI.TemperatureDifference dT_SH = 5 "Discharge superheat, Eq. (75)";
    Interfaces.GasInlet inlet annotation (Placement(transformation(extent={{-110,-10},{-90,10}})));
    SI.Power W "Power";
    Real r_p_stage "Pressure ratio per stage";
    Real eta_is "Isentropic efficiency (last stage)";
    SI.Temperature T_dis "Discharge temperature, Eq. (75)";
  equation
    (W, r_p_stage, eta_is) = F.vacuumPumpPower(inlet.m_v, inlet.m_a, inlet.p, p_dis, inlet.T, nStages, r_V, eta_rel);
    T_dis = F.Tsat(max(p_dis*(inlet.m_v/C.M_v)/(inlet.m_v/C.M_v + inlet.m_a/C.M_a), 1)) + dT_SH;

  end VacuumPump;

  model AuxiliaryHeaterHRV "HRV pre-heat plus on/off electric auxiliary heater, Eqs. (77)-(80)"
    extends HollowFiber.Icons.Heater;
    parameter Real eps_HRV = 0.8 "HRV effectiveness (Table 2)";
    parameter SI.PressureDifference dp_HRV = 250 "HRV pressure drop per pass (Table 2)";
    parameter Real eta_fan = 0.75 "Fan efficiency";
    parameter Real eta_mot = 0.90 "Motor efficiency";
    Interfaces.GasInlet inlet "Ambient air, state 8" annotation (Placement(transformation(extent={{-110,-10},{-90,10}})));
    Interfaces.GasOutlet outlet "Heated air to the RM shell, state 10" annotation (Placement(transformation(extent={{90,-10},{110,10}})));
    Modelica.Blocks.Interfaces.RealInput T_sat_dis(unit="K") "Saturation temperature at the WVC discharge"
      annotation (Placement(transformation(extent={{-20,-20},{20,20}}, rotation=90, origin={0,-110})));
    Boolean heaterOn "Eq. (77) switch";
    SI.Temperature T_9 "After the HRV, Eq. (78)";
    SI.Temperature T_10 "After the heater";
    SI.Power W_AH "Heater power, Eq. (77)";
    SI.Power W_fan "Fan power for two HRV passes, Eq. (80)";
    Real w "Humidity ratio (unchanged)";
  equation
    w = inlet.m_v/inlet.m_a;
    heaterOn = inlet.T < T_sat_dis;
    T_10 = if heaterOn then T_sat_dis else inlet.T;
    // paper: T_11 ~ T_10 because the RM shell stream barely changes (Fig. A3)
    T_9 = inlet.T + eps_HRV*(T_10 - inlet.T) "Eqs. (78)-(79)";
    W_AH = if heaterOn then inlet.m_a*(F.h_ha(T_10, w) - F.h_ha(T_9, w)) else 0;
    W_fan = (inlet.m_a + inlet.m_v)*C.R_a*inlet.T/inlet.p*2*dp_HRV/(eta_fan*eta_mot);
    outlet.p = inlet.p - dp_HRV;
    outlet.T = T_10;
    outlet.m_a = inlet.m_a;
    outlet.m_v = inlet.m_v;

  end AuxiliaryHeaterHRV;

  model RejectionModule "RM: vapour-rich gas in the lumen, ambient air in the shell, discretized quasi-counter flow (Sec. 3.3.5)"
    extends HollowFiber.Icons.Module;
    extends PartialFiberModule(r_Ld=3, Phi=0.2);
    parameter Integer n = 20 "Number of segments (the paper uses 200; 20 is within 0.1 %)";
    parameter SI.ThermalConductivity lambda_m = 0.2 "Membrane thermal conductivity (Table 2)";
    final parameter F.ModuleData md = F.ModuleData(d_sh=d_sh, d_o=d_o, d_i=d_i, d_m=d_m, dh_sh=dh_sh,
      Ac_lu=Ac_lu, Ac_sh=Ac_sh, L_f=L_f, Phi=Phi, A_o=A_o, SumK=SumK, lambda_m=lambda_m,
      P_dv=P_dv, alpha=alpha, d_p=d_p, eps_p=eps_p, tau_p=tau_p, limitSh=limitSh);
    Interfaces.GasInlet lumenIn "From the WVC, state 5" annotation (Placement(transformation(extent={{-110,-10},{-90,10}})));
    Interfaces.GasOutlet lumenOut "To the vacuum pump, state 6" annotation (Placement(transformation(extent={{90,-10},{110,10}})));
    Interfaces.GasInlet shellIn "Heated ambient air, state 10" annotation (Placement(transformation(extent={{90,50},{110,70}})));
    Interfaces.GasOutlet shellOut "Exhaust, state 11" annotation (Placement(transformation(extent={{-110,50},{-90,70}})));
    F.GasState lOut "Lumen outlet state";
    F.GasState sOut "Shell outlet state";
    Real iterations "Newton iterations used by the shooting method";
    SI.AbsolutePressure p_v_l[n + 1] "Lumen vapour partial pressure, node 1 = lumen inlet";
    SI.AbsolutePressure p_v_s[n + 1] "Shell vapour partial pressure (node n+1 = shell inlet)";
    SI.Temperature T_l[n + 1] "Lumen temperature profile";
    SI.Temperature T_s[n + 1] "Shell temperature profile";
    Real r_vb "Vapour balance ratio, Eq. (66)";
    SI.MassFlowRate m_a_in "Air that leaked into the lumen from the shell";
    SI.PressureDifference dp_shell "Total shell-side pressure drop";
    SI.PressureDifference dp_lumen "Total lumen-side pressure drop";
    SI.Power W_fan "Shell-side fan power, Eq. (80)";
  equation
    (lOut, sOut, iterations, p_v_l, p_v_s, T_l, T_s) = F.rmShooting(
      F.GasState(T=lumenIn.T, p=lumenIn.p, m_v=lumenIn.m_v, m_a=lumenIn.m_a),
      F.GasState(T=shellIn.T, p=shellIn.p, m_v=shellIn.m_v, m_a=shellIn.m_a), md, n);
    r_vb = (lumenIn.m_v - lOut.m_v)/lumenIn.m_v "Eq. (66); m_v5 = m_v4 because the WVC passes all flow";
    m_a_in = lOut.m_a - lumenIn.m_a;
    dp_shell = shellIn.p - sOut.p;
    dp_lumen = lumenIn.p - lOut.p;
    W_fan = (shellIn.m_a + shellIn.m_v)*C.R_a*shellIn.T/shellIn.p*dp_shell/(eta_fan*eta_mot);
    lumenOut.p = lOut.p;  lumenOut.T = lOut.T;  lumenOut.m_v = lOut.m_v;  lumenOut.m_a = lOut.m_a;
    shellOut.p = sOut.p;  shellOut.T = sOut.T;  shellOut.m_v = sOut.m_v;  shellOut.m_a = sOut.m_a;
    annotation (Icon(graphics={Rectangle(extent={{-66,48},{-54,40}}, lineColor={70,70,70}, fillColor={150,155,160}, fillPattern=FillPattern.Solid), Rectangle(extent={{54,48},{66,40}}, lineColor={70,70,70}, fillColor={150,155,160}, fillPattern=FillPattern.Solid), Line(points={{-60,48},{-60,60},{-100,60}}, color={0,127,255}, thickness=0.5), Line(points={{60,48},{60,60},{100,60}}, color={0,127,255}, thickness=0.5)}), Documentation(info="<html><p>Solved with the paper's own procedure (Fig. 5b): guess the shell outlet,
march along the lumen through n segments (cross-flow effectiveness in the end regions, counter-flow in the middle),
and correct the guess with Newton's method until the back-calculated shell inlet matches the real one.</p></html>"));
  end RejectionModule;

  annotation (Documentation(info="<html><p>Component models. Each equation carries the number of the equation it
implements in Oh et al. (2025).</p></html>"));
end Components;
