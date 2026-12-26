within HollowFiber;
package Examples "Ready-to-simulate systems (StopTime = 1 s; all results are steady)"
  extends Modelica.Icons.ExamplesPackage;
  import SI = Modelica.Units.SI;

  model DMHP_Nominal "Dual-module humidity pump at the nominal conditions of Table 2 (Fig. 3b)"
    extends Modelica.Icons.Example;
    parameter SI.Temperature T_amb = 293.15 "Ambient temperature";
    parameter Real phi_amb = 0.5 "Ambient relative humidity";
    parameter SI.Power W_HP = 0
      "Heat pump compressor power (not modelled in this library). Enter it from your own heat pump model to get Eq. (83)";
    Components.ProcessAirSource air(T=333.15, T_dp=288.15, V_flow=11.3/60) annotation (Placement(transformation(extent={{-100,50},{-80,70}})));
    Components.Dryer dryer(eps_dry=0.3, dp_dry=200) annotation (Placement(transformation(extent={{-60,50},{-40,70}})));
    Components.DehumidificationModule DM(d_sh=0.4, r_Ld=2, Phi=0.8, P_dv_Barrer=1e5, alpha=1e5) annotation (Placement(transformation(extent={{-15,45},{15,75}})));
    Components.GasSink supply "Dry air back to the heat pump condenser (state 3')" annotation (Placement(transformation(extent={{40,50},{60,70}})));
    Components.WaterVaporCompressor WVC(p_v_amb=amb.p_v, dp_v_RM=3000) annotation (Placement(transformation(extent={{-30,-10},{-10,10}})));
    Components.RejectionModule RM(d_sh=0.4, r_Ld=3, Phi=0.2, P_dv_Barrer=1e5, alpha=1e5, n=20) annotation (Placement(transformation(extent={{15,-15},{45,15}})));
    Components.VacuumPump VP annotation (Placement(transformation(extent={{65,-10},{85,10}})));
    Components.AmbientAirSource amb(T=T_amb, phi=phi_amb, m_a=0.30) annotation (Placement(transformation(extent={{-30,-60},{-10,-40}})));
    Components.AuxiliaryHeaterHRV AH annotation (Placement(transformation(extent={{10,-60},{30,-40}})));
    Components.GasSink exhaust "RM shell exhaust (state 11)" annotation (Placement(transformation(extent={{65,28},{85,48}})));
    // system results
    SI.MassFlowRate m_removed "Water removed from the process air (= water evaporated in the dryer)";
    SI.Power W_DMHP "WVC + VP + auxiliary heater + membrane-side fans";
    Real SMER_DMHP(unit="kg/(kW.h)") "Water removed per kWh of DMHP power only (excludes heat pump)";
    Real SMER(unit="kg/(kW.h)") "Eq. (83) with the heat pump power you supply in W_HP";
  equation
    connect(air.outlet, dryer.inlet) annotation (Line(points={{-80,60},{-60,60}}, color={0,127,255}, thickness=0.5));
    connect(dryer.outlet, DM.inlet) annotation (Line(points={{-40,60},{-15,60}}, color={0,127,255}, thickness=0.5));
    connect(air.w, DM.w_set) annotation (Line(points={{-80,55},{-76,55},{-76,44},{-106,44},{-106,86},{0,86},{0,76.5}}, color={0,0,127}, thickness=0.5));
    connect(DM.outlet, supply.inlet) annotation (Line(points={{15,60},{40,60}}, color={0,127,255}, thickness=0.5));
    connect(DM.permeate, WVC.inlet) annotation (Line(points={{0,45},{0,30},{-40,30},{-40,0},{-30,0}}, color={0,127,255}, thickness=0.5));
    connect(WVC.outlet, RM.lumenIn) annotation (Line(points={{-10,0},{15,0}}, color={0,127,255}, thickness=0.5));
    connect(RM.lumenOut, VP.inlet) annotation (Line(points={{45,0},{65,0}}, color={0,127,255}, thickness=0.5));
    connect(amb.outlet, AH.inlet) annotation (Line(points={{-10,-50},{10,-50}}, color={0,127,255}, thickness=0.5));
    connect(WVC.T_sat_dis, AH.T_sat_dis) annotation (Line(points={{-20,11},{-20,22},{-46,22},{-46,-70},{20,-70},{20,-61}}, color={0,0,127}, thickness=0.5));
    connect(AH.outlet, RM.shellIn) annotation (Line(points={{30,-50},{92,-50},{92,22},{52,22},{52,9},{45,9}}, color={0,127,255}, thickness=0.5));
    connect(RM.shellOut, exhaust.inlet) annotation (Line(points={{15,9},{8,9},{8,38},{65,38}}, color={0,127,255}, thickness=0.5));
    m_removed = DM.m_v4;
    W_DMHP = WVC.W + VP.W + AH.W_AH + DM.W_fan + RM.W_fan + AH.W_fan;
    SMER_DMHP = m_removed*3600/(W_DMHP/1000);
    SMER = m_removed*3600/((W_HP + W_DMHP)/1000);
    annotation (experiment(StopTime=1, Interval=1), Documentation(info="<html>
<p>Nominal case of Oh et al. (2025), Table 2. Expected values (Python reference, see docs/THEORY.md):
WVC pressure ratio ~2.46, VP pressure ratio per stage ~4.8, vapour balance ratio ~0.96.</p></html>"));
  end DMHP_Nominal;

  model SMHP_Nominal "Single-module humidity pump: the vacuum pump pulls directly on the DM permeate (Fig. 3a)"
    extends Modelica.Icons.Example;
    Components.ProcessAirSource air(T=333.15, T_dp=288.15, V_flow=11.3/60) annotation (Placement(transformation(extent={{-100,50},{-80,70}})));
    Components.Dryer dryer(eps_dry=0.3, dp_dry=200) annotation (Placement(transformation(extent={{-60,50},{-40,70}})));
    Components.DehumidificationModule DM annotation (Placement(transformation(extent={{-15,45},{15,75}})));
    Components.GasSink supply annotation (Placement(transformation(extent={{40,50},{60,70}})));
    Components.VacuumPump VP annotation (Placement(transformation(extent={{-30,-10},{-10,10}})));
    SI.Power W_SMHP "VP + DM fan";
    Real SMER_SMHP(unit="kg/(kW.h)") "Water removed per kWh of SMHP power only";
  equation
    connect(air.outlet, dryer.inlet) annotation (Line(points={{-80,60},{-60,60}}, color={0,127,255}, thickness=0.5));
    connect(dryer.outlet, DM.inlet) annotation (Line(points={{-40,60},{-15,60}}, color={0,127,255}, thickness=0.5));
    connect(air.w, DM.w_set) annotation (Line(points={{-80,55},{-76,55},{-76,44},{-106,44},{-106,86},{0,86},{0,76.5}}, color={0,0,127}, thickness=0.5));
    connect(DM.outlet, supply.inlet) annotation (Line(points={{15,60},{40,60}}, color={0,127,255}, thickness=0.5));
    connect(DM.permeate, VP.inlet) annotation (Line(points={{0,45},{0,30},{-40,30},{-40,0},{-30,0}}, color={0,127,255}, thickness=0.5));
    W_SMHP = VP.W + DM.W_fan;
    SMER_SMHP = DM.m_v4*3600/(W_SMHP/1000);
    annotation (experiment(StopTime=1, Interval=1));
  end SMHP_Nominal;

  model CO2CH4RealGas "CO2/CH4 natural-gas sweetening at 30 bar: Peng-Robinson, fugacity driving force, Joule-Thomson cooling"
    extends Modelica.Icons.Example;
    parameter HollowFiber.Media.EOS eos = HollowFiber.Media.EOS.PengRobinson "Switch to IdealGas to see the difference";
    parameter Boolean counterCurrent = true;
    HollowFiber.GasModules.GasSource feed(nS=2, y={0.3, 0.7}, p=30e5, T=303.15, n_total=0.02) annotation (Placement(transformation(extent={{-90,-10},{-70,10}})));
    HollowFiber.GasModules.ClosedEnd closed(nS=2, p=1.2e5) annotation (Placement(transformation(extent={{90,-50},{70,-30}})));
    HollowFiber.GasModules.GasMembraneModule mod(nS=2, sp={HollowFiber.Media.Data.CO2, HollowFiber.Media.Data.CH4},
      Q_GPU={60, 2}, d_sh=0.03, Phi=0.4, d_o=0.4e-3, d_i=0.2e-3, L=0.4, counterCurrent=counterCurrent, eos=eos, n=20) annotation (Placement(transformation(extent={{-30,-30},{30,30}})));
    HollowFiber.GasModules.GasSink ret(nS=2) annotation (Placement(transformation(extent={{70,-10},{90,10}})));
    HollowFiber.GasModules.GasSink perm(nS=2) annotation (Placement(transformation(extent={{-70,-50},{-90,-30}})));
  equation
    connect(feed.outlet, mod.feedIn) annotation (Line(points={{-70,0},{-30,0}}, color={0,127,0}, thickness=0.5));
    connect(closed.outlet, mod.sweepIn) annotation (Line(points={{70,-40},{50,-40},{50,-18},{30,-18}}, color={0,127,0}, thickness=0.5));
    connect(mod.retentate, ret.inlet) annotation (Line(points={{30,0},{70,0}}, color={0,127,0}, thickness=0.5));
    connect(mod.permeate, perm.inlet) annotation (Line(points={{-30,-18},{-50,-18},{-50,-40},{-70,-40}}, color={0,127,0}, thickness=0.5));
    annotation (experiment(StopTime=1, Interval=1), Documentation(info="<html><p>Expected (counter-current):
stage cut 0.372, permeate 75.6 % CO2, retentate 3.0 % CO2, retentate 16.8 degC (13 K Joule-Thomson cooling).
With IdealGas: stage cut 0.388, 30.0 degC everywhere.</p></html>"),
  Diagram(coordinateSystem(extent = {{-100, 40}, {100, -60}})));
  end CO2CH4RealGas;

  model SeawaterDCMD "DCMD of 3.5 % NaCl brine with the Hylle et al. module geometry (salt CP and water activity active)"
    extends Modelica.Icons.Example;
    HollowFiber.LiquidModules.LiquidSource brine(T=65 + 273.15, V_flow=99/3.6e6, w_s=0.035) annotation (Placement(transformation(extent={{-90,-10},{-70,10}})));
    HollowFiber.LiquidModules.LiquidSource cold(T=16 + 273.15, V_flow=29/3.6e6, w_s=0) annotation (Placement(transformation(extent={{90,-50},{70,-30}})));
    HollowFiber.LiquidModules.DCMDModule MD(n_f_user=19, d_sh=0.021, d_o=2.7e-3, d_i=1.8e-3, Lf=0.51, n=40) annotation (Placement(transformation(extent={{-30,-30},{30,30}})));
    HollowFiber.LiquidModules.LiquidSink s1 annotation (Placement(transformation(extent={{70,-10},{90,10}})));
    HollowFiber.LiquidModules.LiquidSink s2 annotation (Placement(transformation(extent={{-70,-50},{-90,-30}})));
  equation
    connect(brine.outlet, MD.feedIn) annotation (Line(points={{-70,0},{-30,0}}, color={0,0,255}, thickness=0.5));
    connect(cold.outlet, MD.permIn) annotation (Line(points={{70,-40},{50,-40},{50,-18},{30,-18}}, color={0,0,255}, thickness=0.5));
    connect(MD.feedOut, s1.inlet) annotation (Line(points={{30,0},{70,0}}, color={0,0,255}, thickness=0.5));
    connect(MD.permOut, s2.inlet) annotation (Line(points={{-30,-18},{-50,-18},{-50,-40},{-70,-40}}, color={0,0,255}, thickness=0.5));
    annotation (experiment(StopTime=1, Interval=1));
  end SeawaterDCMD;


  model ThinDiskDCMD "Dinner-plate DCMD module: 0.5 m shell, 2 cm long fibers; solved as a cross-flow device"
    extends Modelica.Icons.Example;
    HollowFiber.LiquidModules.LiquidSource brine(T=65 + 273.15, V_flow=2.2/3600, w_s=0.035) annotation (Placement(transformation(extent={{-90,-10},{-70,10}})));
    HollowFiber.LiquidModules.LiquidSource cold(T=16 + 273.15, V_flow=0.645/3600, w_s=0) annotation (Placement(transformation(extent={{90,-50},{70,-30}})));
    HollowFiber.LiquidModules.DCMDModule MD(n_f_user=10770, d_sh=0.5, d_o=2.7e-3, d_i=1.8e-3, Lf=0.02, feedInLumen=false,
      crossFlowEnds=true, n=20, nCross=10) annotation (Placement(transformation(extent={{-30,-30},{30,30}})));
    HollowFiber.LiquidModules.LiquidSink s1 annotation (Placement(transformation(extent={{70,-10},{90,10}})));
    HollowFiber.LiquidModules.LiquidSink s2 annotation (Placement(transformation(extent={{-70,-50},{-90,-30}})));
  equation
    connect(brine.outlet, MD.feedIn) annotation (Line(points={{-70,0},{-30,0}}, color={0,0,255}, thickness=0.5));
    connect(cold.outlet, MD.permIn) annotation (Line(points={{70,-40},{50,-40},{50,-18},{30,-18}}, color={0,0,255}, thickness=0.5));
    connect(MD.feedOut, s1.inlet) annotation (Line(points={{30,0},{70,0}}, color={0,0,255}, thickness=0.5));
    connect(MD.permOut, s2.inlet) annotation (Line(points={{-30,-18},{-50,-18},{-50,-40},{-70,-40}}, color={0,0,255}, thickness=0.5));
    annotation (experiment(StopTime=1, Interval=1), Documentation(info="<html><p>Lf (2 cm) is far below d_sh (50 cm), so the
two cross-flow end zones (0.5 d_sh each) meet and the module is solved on a 2-D grid: shell brine crosses the bundle, the
cold permeate flows along the fibers. Expected: distillate 2.26 g/s (8.1 kg/h), brine out 60.2 degC, distillate loop out 32.1 degC. Solving the same module 1-D
(crossFlowEnds = false) underpredicts the flux by about a third and raises a warning.</p></html>"));
  end ThinDiskDCMD;

  model ThinDiskGas "Disk-shaped CO2/CH4 module (13.4 cm shell, 2 cm fibers) with shell feed, solved as a cross-flow device"
    extends Modelica.Icons.Example;
    HollowFiber.GasModules.GasSource feed(nS=2, y={0.3, 0.7}, p=30e5, T=303.15, n_total=0.02) annotation (Placement(transformation(extent={{-90,-10},{-70,10}})));
    HollowFiber.GasModules.ClosedEnd closed(nS=2, p=1.2e5) annotation (Placement(transformation(extent={{90,-50},{70,-30}})));
    HollowFiber.GasModules.GasMembraneModule mod(nS=2, sp={HollowFiber.Media.Data.CO2, HollowFiber.Media.Data.CH4},
      Q_GPU={60, 2}, d_sh=0.13416, Phi=0.4, d_o=0.4e-3, d_i=0.2e-3, L=0.02, feedInLumen=false, crossFlowEnds=true, n=20) annotation (Placement(transformation(extent={{-30,-30},{30,30}})));
    HollowFiber.GasModules.GasSink ret(nS=2) annotation (Placement(transformation(extent={{70,-10},{90,10}})));
    HollowFiber.GasModules.GasSink perm(nS=2) annotation (Placement(transformation(extent={{-70,-50},{-90,-30}})));
  equation
    connect(feed.outlet, mod.feedIn) annotation (Line(points={{-70,0},{-30,0}}, color={0,127,0}, thickness=0.5));
    connect(closed.outlet, mod.sweepIn) annotation (Line(points={{70,-40},{50,-40},{50,-18},{30,-18}}, color={0,127,0}, thickness=0.5));
    connect(mod.retentate, ret.inlet) annotation (Line(points={{30,0},{70,0}}, color={0,127,0}, thickness=0.5));
    connect(mod.permeate, perm.inlet) annotation (Line(points={{-30,-18},{-50,-18},{-50,-40},{-70,-40}}, color={0,127,0}, thickness=0.5));
    annotation (experiment(StopTime=1, Interval=1), Documentation(info="<html><p>Same membrane area as CO2CH4RealGas.
Cross flow sits between co- and counter-current: stage cut 0.369 (long module: counter-current 0.372, co-current 0.360), retentate 19.1 degC.</p></html>"));
  end ThinDiskGas;

  model ROMaldistribution "Sekino HR8355 geometry in axial shell flow, split into 5 parallel shell channels (calculated maldistribution)"
    extends Modelica.Icons.Example;
    parameter Real fibersPerCell = 0 "<= 0: from molecular lateral mixing; 1: no lateral mixing (Voronoi cell per fiber)";
    HollowFiber.LiquidModules.LiquidSource sea(T=298.15, p=55e5, V_flow=2/3600, w_s=0.035) annotation (Placement(transformation(extent={{-90,-10},{-70,10}})));
    HollowFiber.LiquidModules.ROModule RO(radialFlow=false, n_f_user=598000, d_o=163e-6, d_i=70e-6, d_sh=0.19, Lf=0.99,
      nChannels=5, fibersPerCell=fibersPerCell) annotation (Placement(transformation(extent={{-30,-30},{30,30}})));
    HollowFiber.LiquidModules.LiquidSink brine annotation (Placement(transformation(extent={{70,-10},{90,10}})));
    HollowFiber.LiquidModules.LiquidSink perm annotation (Placement(transformation(extent={{30,-60},{50,-40}})));
  equation
    connect(sea.outlet, RO.feedIn) annotation (Line(points={{-70,0},{-30,0}}, color={0,0,255}, thickness=0.5));
    connect(RO.brine, brine.inlet) annotation (Line(points={{30,0},{70,0}}, color={0,0,255}, thickness=0.5));
    connect(RO.permeate, perm.inlet) annotation (Line(points={{0,-30},{0,-50},{30,-50}}, color={0,0,255}, thickness=0.5));
    annotation (experiment(StopTime=1, Interval=1), Documentation(info="<html><p>Channel 1 is the wall annulus, channels 2-5
have packing fractions from the quantiles of the local-packing distribution. Compare RO.Q_perm with nChannels = 1 to see the
loss from maldistribution, and RO.shellFlowFraction for where the feed goes. Expected with the default
(fibersPerCell = 0, molecular lateral mixing): 8.95 m3/d permeate vs 11.6 m3/d for a uniform shell (-23 %); 54 % of the
feed passes through the most open quarter of the bundle.</p></html>"));
  end ROMaldistribution;

  package Validation "Models that reproduce published experiments (run scripts in validation/)"
    extends Modelica.Icons.ExamplesPackage;

    model HylleDCMD "Hylle et al. (2023), Energies 16:3447: 19 PP fibers, lumen feed, counter-current, pure water"
      extends Modelica.Icons.Example;
      parameter SI.Temperature Tf_in = 65 + 273.15 "Table 1";
      parameter SI.Temperature Tp_in = 16 + 273.15;
      parameter Real Qf_Lh = 99 "Feed flow, L/h";
      parameter Real Qp_Lh = 29 "Permeate flow, L/h";
      HollowFiber.LiquidModules.LiquidSource feed(T=Tf_in, V_flow=Qf_Lh/3.6e6, w_s=0) annotation (Placement(transformation(extent={{-90,-10},{-70,10}})));
      HollowFiber.LiquidModules.LiquidSource cold(T=Tp_in, V_flow=Qp_Lh/3.6e6, w_s=0) annotation (Placement(transformation(extent={{90,-50},{70,-30}})));
      HollowFiber.LiquidModules.DCMDModule MD(n_f_user=19, d_sh=0.021, d_o=2.7e-3, d_i=1.8e-3, Lf=0.51,
        eps_p=0.73, d_pore=0.2e-6, n=40,
        tortuosityModel=HollowFiber.LiquidModules.Tortuosity.Hylle2,
        conductivityModel=HollowFiber.LiquidModules.MembraneConductivity.Parallel,
        shellModel=HollowFiber.Correlations.ShellTransfer.Hylle)
        "Accurel PP S6/2 dimensions (1.8/2.7 mm) inferred from the stated 0.45 mm wall, 0.2 um pores, 73 % porosity" annotation (Placement(transformation(extent={{-30,-30},{30,30}})));
      HollowFiber.LiquidModules.LiquidSink s1 annotation (Placement(transformation(extent={{70,-10},{90,10}})));
      HollowFiber.LiquidModules.LiquidSink s2 annotation (Placement(transformation(extent={{-70,-50},{-90,-30}})));
    equation
      connect(feed.outlet, MD.feedIn) annotation (Line(points={{-70,0},{-30,0}}, color={0,0,255}, thickness=0.5));
      connect(cold.outlet, MD.permIn) annotation (Line(points={{70,-40},{50,-40},{50,-18},{30,-18}}, color={0,0,255}, thickness=0.5));
      connect(MD.feedOut, s1.inlet) annotation (Line(points={{30,0},{70,0}}, color={0,0,255}, thickness=0.5));
      connect(MD.permOut, s2.inlet) annotation (Line(points={{-30,-18},{-50,-18},{-50,-40},{-70,-40}}, color={0,0,255}, thickness=0.5));
      annotation (experiment(StopTime=1, Interval=1));
    end HylleDCMD;

    model AirSeparation2019 "Polysulfone element of Fibers 7 (2019) 43: 8000 fibers, bore feed, counter-current, air"
      extends Modelica.Icons.Example;
      parameter SI.Pressure dP = 5e5 "Transmembrane pressure (Table 3)";
      parameter Real qFeed_m3h = 0.65 "Feed flow, m3(STP)/h = q_r + q_p of Table 3";
      parameter Real O2_GPU = 80*0.3703 "Pure-gas O2 permeance 80 L(STP)/(m2 h bar)";
      parameter Real selectivity = 5.5 "Pure-gas O2/N2 selectivity";
      HollowFiber.GasModules.GasSource feed(nS=2, y={0.2095, 0.7905}, p=101325 + dP, T=295.15,
        useStandardVolume=true, V_std=qFeed_m3h/3600) "argon lumped with nitrogen" annotation (Placement(transformation(extent={{-90,-10},{-70,10}})));
      HollowFiber.GasModules.ClosedEnd closed(nS=2, p=101325) annotation (Placement(transformation(extent={{90,-50},{70,-30}})));
      HollowFiber.GasModules.GasMembraneModule mod(nS=2, sp={HollowFiber.Media.Data.O2, HollowFiber.Media.Data.N2},
        Q_GPU={O2_GPU, O2_GPU/selectivity}, specifyFiberCount=true, n_f_user=8000, d_sh=0.0282, d_o=230e-6, d_i=155e-6,
        L=0.48, feedInLumen=true, counterCurrent=true, n=30, T_ref=295.15) annotation (Placement(transformation(extent={{-30,-30},{30,30}})));
      HollowFiber.GasModules.GasSink ret(nS=2) annotation (Placement(transformation(extent={{70,-10},{90,10}})));
      HollowFiber.GasModules.GasSink perm(nS=2) annotation (Placement(transformation(extent={{-70,-50},{-90,-30}})));
      Real stageCut = mod.stageCut;
      Real O2_retentate_pct = 100*mod.y_ret[1];
      Real q_perm_m3h = sum(mod.permeate.n)*HollowFiber.Constants.R*273.15/101325*3600;
      Real q_ret_m3h = sum(mod.retentate.n)*HollowFiber.Constants.R*273.15/101325*3600;
    equation
      connect(feed.outlet, mod.feedIn) annotation (Line(points={{-70,0},{-30,0}}, color={0,127,0}, thickness=0.5));
      connect(closed.outlet, mod.sweepIn) annotation (Line(points={{70,-40},{50,-40},{50,-18},{30,-18}}, color={0,127,0}, thickness=0.5));
      connect(mod.retentate, ret.inlet) annotation (Line(points={{30,0},{70,0}}, color={0,127,0}, thickness=0.5));
      connect(mod.permeate, perm.inlet) annotation (Line(points={{-30,-18},{-50,-18},{-50,-40},{-70,-40}}, color={0,127,0}, thickness=0.5));
      annotation (experiment(StopTime=1, Interval=1));
    end AirSeparation2019;

    model BuiVMD "Vacuum membrane dehumidifier of Bui et al. (2022), parameters from Oh et al. (2025) Table A2"
      extends Modelica.Icons.Example;
      parameter Real u_air = 1.0 "Lumen air velocity, m/s (0.25-2.5)";
      parameter SI.Temperature T_amb = 31.9 + 273.15;
      parameter Real w_amb = 17.8e-3 "kg/kg dry air";
      parameter Real sigma_GPU = 3395 "Water vapour permeance";
      parameter Real S = 4240 "H2O/air selectivity";
      parameter SI.AbsolutePressure p_vac = 600;
      final parameter Real nFib = 3/(Modelica.Constants.pi*3.5e-3*0.55);
      final parameter Real x_v = (w_amb/0.62198)/(1 + w_amb/0.62198) "Vapour mole fraction";
      final parameter Real nTot = u_air*nFib*Modelica.Constants.pi*(3e-3)^2/4*101325/(HollowFiber.Constants.R*T_amb);
      HollowFiber.GasModules.GasSource feed(nS=2, y={x_v, 1 - x_v}, p=101325, T=T_amb, n_total=nTot) annotation (Placement(transformation(extent={{-90,-10},{-70,10}})));
      HollowFiber.GasModules.ClosedEnd vac(nS=2, p=p_vac) annotation (Placement(transformation(extent={{90,-50},{70,-30}})));
      HollowFiber.GasModules.GasMembraneModule mod(nS=2, sp={HollowFiber.Media.Data.H2O, HollowFiber.Media.Data.Air},
        Q_GPU={sigma_GPU, sigma_GPU/S}, specifyFiberCount=true, n_f_user=nFib, d_sh=0.06, d_o=3.5e-3, d_i=3e-3, L=0.55,
        feedInLumen=true, counterCurrent=true, n=60, permeateFilm=false, T_ref=T_amb) annotation (Placement(transformation(extent={{-30,-30},{30,30}})));
      HollowFiber.GasModules.GasSink ret(nS=2) annotation (Placement(transformation(extent={{70,-10},{90,10}})));
      HollowFiber.GasModules.GasSink perm(nS=2) annotation (Placement(transformation(extent={{-70,-50},{-90,-30}})));
      Real w_out_gkg = 1000*0.62198*mod.retentate.n[1]/mod.retentate.n[2];
    equation
      connect(feed.outlet, mod.feedIn) annotation (Line(points={{-70,0},{-30,0}}, color={0,127,0}, thickness=0.5));
      connect(vac.outlet, mod.sweepIn) annotation (Line(points={{70,-40},{50,-40},{50,-18},{30,-18}}, color={0,127,0}, thickness=0.5));
      connect(mod.retentate, ret.inlet) annotation (Line(points={{30,0},{70,0}}, color={0,127,0}, thickness=0.5));
      connect(mod.permeate, perm.inlet) annotation (Line(points={{-30,-18},{-50,-18},{-50,-40},{-70,-40}}, color={0,127,0}, thickness=0.5));
      annotation (experiment(StopTime=1, Interval=1));
    end BuiVMD;

    model SekinoRO "Toyobo HR8355 seawater module of Sekino (1995), Table 3; radial-flow mode, nothing fitted"
      extends Modelica.Icons.Example;
      parameter SI.AbsolutePressure p_feed = 5.5e6 + 101325 "Feed pressure (figure values taken as gauge)";
      parameter Real C_feed = 35 "Feed NaCl, kg/m3";
      parameter SI.Temperature T_feed = 298.15;
      parameter Real V_feed_m3h = 2.0;
      parameter Boolean radial = true;
      parameter Boolean frictionless = false "Verification switch (axial mode)";
      final parameter Real w_feed = C_feed/HollowFiber.Media.Liquid.rhoSolution(T_feed, C_feed/1020);
      HollowFiber.LiquidModules.LiquidSource sea(T=T_feed, p=p_feed, V_flow=V_feed_m3h/3600, w_s=w_feed) annotation (Placement(transformation(extent={{-90,-10},{-70,10}})));
      HollowFiber.LiquidModules.ROModule RO(radialFlow=radial, n_f_user=598000, d_o=163e-6, d_i=70e-6, d_sh=0.19, Lf=0.99,
        frictionModel=if frictionless then HollowFiber.Correlations.Friction.UserConstant else HollowFiber.Correlations.Friction.Auto, f_user=0) annotation (Placement(transformation(extent={{-30,-30},{30,30}})));
      HollowFiber.LiquidModules.LiquidSink brine annotation (Placement(transformation(extent={{70,-10},{90,10}})));
      HollowFiber.LiquidModules.LiquidSink perm annotation (Placement(transformation(extent={{30,-60},{50,-40}})));
      Real permeate_m3d = RO.Q_perm*86400;
      Real saltPassage_pct = 100*(1 - RO.rejection);
    equation
      connect(sea.outlet, RO.feedIn) annotation (Line(points={{-70,0},{-30,0}}, color={0,0,255}, thickness=0.5));
      connect(RO.brine, brine.inlet) annotation (Line(points={{30,0},{70,0}}, color={0,0,255}, thickness=0.5));
      connect(RO.permeate, perm.inlet) annotation (Line(points={{0,-30},{0,-50},{30,-50}}, color={0,0,255}, thickness=0.5));
      annotation (experiment(StopTime=1, Interval=1));
    end SekinoRO;

    model SekinoROAxial "Same module in axial-flow mode with explicit bore shooting (used by validation/verify_ro.py)"
      extends SekinoRO(radial=false);
    end SekinoROAxial;
  end Validation;

  package Verification "Stress tests used by validation/stress_tests.py: orientation, end zones, cross flow, channels, thin disks"
    extends Modelica.Icons.ExamplesPackage;
    model Gas
      parameter HollowFiber.Media.EOS eos = HollowFiber.Media.EOS.IdealGas;
      parameter Boolean counterCurrent = true;
      parameter Boolean feedInLumen = true;
      parameter Boolean crossFlowEnds = false;
      parameter Real shellTransferFactor = 1;
      parameter Integer nCh = 1;
      parameter Real d_sh = 0.03;
      parameter Real L = 0.4;
      parameter Integer n = 20;
      parameter Integer nCross = 10;
      parameter Real n_feed = 0.02;
      parameter Boolean films = true;
      parameter Boolean frictionless = false;
      HollowFiber.GasModules.GasSource feed(nS=2, y={0.3, 0.7}, p=30e5, T=303.15, n_total=n_feed) annotation (Placement(transformation(extent={{-90,-10},{-70,10}})));
      HollowFiber.GasModules.ClosedEnd closed(nS=2, p=1.2e5) annotation (Placement(transformation(extent={{90,-50},{70,-30}})));
      HollowFiber.GasModules.GasMembraneModule mod(nS=2, sp={HollowFiber.Media.Data.CO2, HollowFiber.Media.Data.CH4},
        Q_GPU={60, 2}, d_sh=d_sh, Phi=0.4, d_o=0.4e-3, d_i=0.2e-3, L=L, counterCurrent=counterCurrent, eos=eos, n=n,
        feedInLumen=feedInLumen, crossFlowEnds=crossFlowEnds, shellTransferFactor=shellTransferFactor, nChannels=nCh, nCross=nCross, feedFilm=films, permeateFilm=films,
        frictionModel=if frictionless then HollowFiber.Correlations.Friction.UserConstant else HollowFiber.Correlations.Friction.Auto, f_user=0) annotation (Placement(transformation(extent={{-30,-30},{30,30}})));
      HollowFiber.GasModules.GasSink ret(nS=2) annotation (Placement(transformation(extent={{70,-10},{90,10}})));
      HollowFiber.GasModules.GasSink perm(nS=2) annotation (Placement(transformation(extent={{-70,-50},{-90,-30}})));
    equation
      connect(feed.outlet, mod.feedIn) annotation (Line(points={{-70,0},{-30,0}}, color={0,127,0}, thickness=0.5));
      connect(closed.outlet, mod.sweepIn) annotation (Line(points={{70,-40},{50,-40},{50,-18},{30,-18}}, color={0,127,0}, thickness=0.5));
      connect(mod.retentate, ret.inlet) annotation (Line(points={{30,0},{70,0}}, color={0,127,0}, thickness=0.5));
      connect(mod.permeate, perm.inlet) annotation (Line(points={{-30,-18},{-50,-18},{-50,-40},{-70,-40}}, color={0,127,0}, thickness=0.5));
      annotation (experiment(StopTime=1, Interval=1));
    end Gas;
    model Gas5 extends Gas(nCh=5); end Gas5;
    model GasDisk "same area as Gas, 2 cm thick" extends Gas(d_sh=0.13416, L=0.02, crossFlowEnds=true); end GasDisk;
    model GasDiskAxial "same disk solved 1-D" extends Gas(d_sh=0.13416, L=0.02, crossFlowEnds=false); end GasDiskAxial;
    model GasPlate "0.5 m dinner plate, feed scaled to area" extends Gas(d_sh=0.5, L=0.02, crossFlowEnds=true, n_feed=0.278); end GasPlate;

    model DC "Hylle-type DCMD module, seawater feed"
      parameter Boolean feedInLumen = true;
      parameter Boolean counterCurrent = true;
      parameter Boolean crossFlowEnds = false;
      parameter Integer nCh = 1;
      parameter Real nf = 19;
      parameter Real d_sh = 0.021;
      parameter Real Lf = 0.51;
      parameter Real scale = 1 "flow scale";
      parameter Integer n = 40;
      parameter Integer nCross = 10;
      parameter Real C_factor = 1;
      parameter Real Nuf = 0 "> 0: all film Nu/Sh set to this value (films effectively off when large)";
      HollowFiber.LiquidModules.LiquidSource brine(T=65 + 273.15, V_flow=scale*99/3.6e6, w_s=0.035) annotation (Placement(transformation(extent={{-90,-10},{-70,10}})));
      HollowFiber.LiquidModules.LiquidSource cold(T=16 + 273.15, V_flow=scale*29/3.6e6, w_s=0) annotation (Placement(transformation(extent={{90,-50},{70,-30}})));
      HollowFiber.LiquidModules.DCMDModule MD(n_f_user=nf, d_sh=d_sh, d_o=2.7e-3, d_i=1.8e-3, Lf=Lf, n=n, feedInLumen=feedInLumen,
        counterCurrent=counterCurrent, crossFlowEnds=crossFlowEnds, nChannels=nCh, nCross=nCross, C_factor=C_factor,
        lumenModel=if Nuf > 0 then HollowFiber.Correlations.LumenTransfer.UserConstant else HollowFiber.Correlations.LumenTransfer.Auto,
        shellModel=if Nuf > 0 then HollowFiber.Correlations.ShellTransfer.UserConstant else HollowFiber.Correlations.ShellTransfer.Hylle,
        crossModel=if Nuf > 0 then HollowFiber.Correlations.CrossFlowTransfer.UserConstant else HollowFiber.Correlations.CrossFlowTransfer.YangCussler,
        Nu_lumen_user=Nuf, Nu_shell_user=Nuf, Nu_cross_user=Nuf, feedCP=Nuf <= 0) annotation (Placement(transformation(extent={{-30,-30},{30,30}})));
      HollowFiber.LiquidModules.LiquidSink s1 annotation (Placement(transformation(extent={{70,-10},{90,10}})));
      HollowFiber.LiquidModules.LiquidSink s2 annotation (Placement(transformation(extent={{-70,-50},{-90,-30}})));
    equation
      connect(brine.outlet, MD.feedIn) annotation (Line(points={{-70,0},{-30,0}}, color={0,0,255}, thickness=0.5));
      connect(cold.outlet, MD.permIn) annotation (Line(points={{70,-40},{50,-40},{50,-18},{30,-18}}, color={0,0,255}, thickness=0.5));
      connect(MD.feedOut, s1.inlet) annotation (Line(points={{30,0},{70,0}}, color={0,0,255}, thickness=0.5));
      connect(MD.permOut, s2.inlet) annotation (Line(points={{-30,-18},{-50,-18},{-50,-40},{-70,-40}}, color={0,0,255}, thickness=0.5));
      annotation (experiment(StopTime=1, Interval=1));
    end DC;
    model DC5 extends DC(nCh=5); end DC5;
    model DCDisk "same membrane area, 2 cm thick" extends DC(nf=484.5, d_sh=0.1061, Lf=0.02, crossFlowEnds=true); end DCDisk;
    model DCDiskAxial "same disk solved 1-D" extends DC(nf=484.5, d_sh=0.1061, Lf=0.02, crossFlowEnds=false); end DCDiskAxial;
    model DCPlate "0.5 m plate, flows scaled to area" extends DC(nf=10770, d_sh=0.5, Lf=0.02, crossFlowEnds=true, scale=22.23); end DCPlate;

    model ROa "Sekino HR8355 geometry, axial"
      parameter Boolean feedInLumen = false;
      parameter Boolean permeateCoCurrent = false;
      parameter Boolean crossFlowEnds = false;
      parameter Integer nCh = 1;
      parameter Real nf = 598000;
      parameter Real d_sh = 0.19;
      parameter Real Lf = 0.99;
      parameter Real V_m3h = 2;
      parameter Integer n = 40;
      HollowFiber.LiquidModules.LiquidSource sea(T=298.15, p=55e5, V_flow=V_m3h/3600, w_s=0.035) annotation (Placement(transformation(extent={{-90,-10},{-70,10}})));
      HollowFiber.LiquidModules.ROModule RO(radialFlow=false, n_f_user=nf, d_o=163e-6, d_i=70e-6, d_sh=d_sh, Lf=Lf, n=n,
        feedInLumen=feedInLumen, permeateCoCurrent=permeateCoCurrent, crossFlowEnds=crossFlowEnds, nChannels=nCh,
        crossModel=HollowFiber.Correlations.CrossFlowTransfer.Sekino) annotation (Placement(transformation(extent={{-30,-30},{30,30}})));
      HollowFiber.LiquidModules.LiquidSink brine annotation (Placement(transformation(extent={{70,-10},{90,10}})));
      HollowFiber.LiquidModules.LiquidSink perm annotation (Placement(transformation(extent={{30,-60},{50,-40}})));
    equation
      connect(sea.outlet, RO.feedIn) annotation (Line(points={{-70,0},{-30,0}}, color={0,0,255}, thickness=0.5));
      connect(RO.brine, brine.inlet) annotation (Line(points={{30,0},{70,0}}, color={0,0,255}, thickness=0.5));
      connect(RO.permeate, perm.inlet) annotation (Line(points={{0,-30},{0,-50},{30,-50}}, color={0,0,255}, thickness=0.5));
      annotation (experiment(StopTime=1, Interval=1));
    end ROa;
    model RO5 extends ROa(nCh=5); end RO5;
    model RODisk "same area, 5 cm thick" extends ROa(nf=598000*0.99/0.05, d_sh=0.19*sqrt(0.99/0.05), Lf=0.05, crossFlowEnds=true); end RODisk;

  end Verification;

  annotation (Documentation(info="<html><p>Run with OpenModelica: open the library in OMEdit and simulate, or run
Resources/Scripts/runExamples.mos with omc.</p></html>"));
end Examples;