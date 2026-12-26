within;
package HollowFiber "Hollow fiber membrane modules: gas separation, vacuum dehumidification, membrane distillation, reverse osmosis"

  package Constants "Physical constants and unit conversions used throughout the library"
    extends Modelica.Icons.Package;
    constant Real R(final unit="J/(mol.K)") = 8.314462618 "Universal gas constant";
    constant Real M_v(final unit="kg/mol") = 0.018015 "Molar mass of water vapour";
    constant Real M_a(final unit="kg/mol") = 0.028965 "Molar mass of dry air";
    constant Real R_v(final unit="J/(kg.K)") = R/M_v "Specific gas constant, water vapour";
    constant Real R_a(final unit="J/(kg.K)") = R/M_a "Specific gas constant, dry air";
    constant Real k_w = M_v/M_a "Molar mass ratio (the 0.622 in Eq. 3)";
    constant Real Barrer(final unit="mol/(m.s.Pa)") = 3.35e-16 "1 Barrer in SI (paper nomenclature)";
    constant Real GPU(final unit="mol/(m2.s.Pa)") = 3.35e-10 "1 GPU in SI (paper nomenclature)";
    constant Real cp_a(final unit="J/(kg.K)") = 1006 "Specific heat of dry air (assumed constant)";
    constant Real cp_v(final unit="J/(kg.K)") = 1860 "Specific heat of water vapour (assumed constant)";
    constant Real gamma_a = 1.40 "Heat capacity ratio of air";
    constant Real gamma_v = 1.33 "Heat capacity ratio of water vapour";
  end Constants;

  annotation (
    Icon(coordinateSystem(preserveAspectRatio=true, extent={{-100,-100},{100,100}}), graphics={
      Rectangle(extent={{-100,100},{100,-100}}, lineColor={200,200,200}, fillColor={248,248,248},
        fillPattern=FillPattern.Solid, radius=25),
      Ellipse(extent={{-82,82},{82,-82}}, lineColor={90,90,90}, fillColor={214,224,234},
        fillPattern=FillPattern.Sphere, lineThickness=1),
      Ellipse(extent={{-12,12},{12,-12}}, lineColor={170,120,40}, fillColor={250,215,140}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{-5,5},{5,-5}}, lineColor={170,120,40}, fillColor={255,255,255}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{18,12},{42,-12}}, lineColor={170,120,40}, fillColor={250,215,140}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{25,5},{35,-5}}, lineColor={170,120,40}, fillColor={255,255,255}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{-42,12},{-18,-12}}, lineColor={170,120,40}, fillColor={250,215,140}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{-35,5},{-25,-5}}, lineColor={170,120,40}, fillColor={255,255,255}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{3,38},{27,14}}, lineColor={170,120,40}, fillColor={250,215,140}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{10,31},{20,21}}, lineColor={170,120,40}, fillColor={255,255,255}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{-27,38},{-3,14}}, lineColor={170,120,40}, fillColor={250,215,140}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{-20,31},{-10,21}}, lineColor={170,120,40}, fillColor={255,255,255}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{3,-14},{27,-38}}, lineColor={170,120,40}, fillColor={250,215,140}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{10,-21},{20,-31}}, lineColor={170,120,40}, fillColor={255,255,255}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{-27,-14},{-3,-38}}, lineColor={170,120,40}, fillColor={250,215,140}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{-20,-21},{-10,-31}}, lineColor={170,120,40}, fillColor={255,255,255}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{33,38},{57,14}}, lineColor={170,120,40}, fillColor={250,215,140}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{40,31},{50,21}}, lineColor={170,120,40}, fillColor={255,255,255}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{-57,38},{-33,14}}, lineColor={170,120,40}, fillColor={250,215,140}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{-50,31},{-40,21}}, lineColor={170,120,40}, fillColor={255,255,255}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{33,-14},{57,-38}}, lineColor={170,120,40}, fillColor={250,215,140}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{40,-21},{50,-31}}, lineColor={170,120,40}, fillColor={255,255,255}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{-57,-14},{-33,-38}}, lineColor={170,120,40}, fillColor={250,215,140}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{-50,-21},{-40,-31}}, lineColor={170,120,40}, fillColor={255,255,255}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{48,12},{72,-12}}, lineColor={170,120,40}, fillColor={250,215,140}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{55,5},{65,-5}}, lineColor={170,120,40}, fillColor={255,255,255}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{-72,12},{-48,-12}}, lineColor={170,120,40}, fillColor={250,215,140}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{-65,5},{-55,-5}}, lineColor={170,120,40}, fillColor={255,255,255}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{-12,64},{12,40}}, lineColor={170,120,40}, fillColor={250,215,140}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{-5,57},{5,47}}, lineColor={170,120,40}, fillColor={255,255,255}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{-12,-40},{12,-64}}, lineColor={170,120,40}, fillColor={250,215,140}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{-5,-47},{5,-57}}, lineColor={170,120,40}, fillColor={255,255,255}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{18,64},{42,40}}, lineColor={170,120,40}, fillColor={250,215,140}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{25,57},{35,47}}, lineColor={170,120,40}, fillColor={255,255,255}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{-42,64},{-18,40}}, lineColor={170,120,40}, fillColor={250,215,140}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{-35,57},{-25,47}}, lineColor={170,120,40}, fillColor={255,255,255}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{18,-40},{42,-64}}, lineColor={170,120,40}, fillColor={250,215,140}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{25,-47},{35,-57}}, lineColor={170,120,40}, fillColor={255,255,255}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{-42,-40},{-18,-64}}, lineColor={170,120,40}, fillColor={250,215,140}, fillPattern=FillPattern.Solid),
      Ellipse(extent={{-35,-47},{-25,-57}}, lineColor={170,120,40}, fillColor={255,255,255}, fillPattern=FillPattern.Solid)}),
    version="0.3.0",
    uses(Modelica(version="4.0.0")),
    Documentation(info="<html>
<p>Steady-state models of hollow fiber membrane (HFM) modules: gas separation (any gas or vapour mixture,
ideal or Peng-Robinson), vacuum dehumidification, direct contact membrane distillation and reverse osmosis,
with a choice of feed side, cross-flow end zones, thin-disk (2-D cross-flow) modules and shell-side
maldistribution. The dual-module humidity pump components (package Components) follow:</p>
<p>J. Oh, A.J. Fix, M.A. Rahman, D. Ziviani, J.E. Braun, D.M. Warsinger,
<i>Dual-Module humidity pump with hollow fiber membranes for isothermal dehumidification in industrial drying</i>,
Applied Thermal Engineering 261 (2025) 125062.</p>
<p>All models are algebraic (no states). Simulate the examples with StopTime = 1 s; every output is constant.
See README.md and docs/ for the equations, assumptions and validation.</p>
</html>"));
end HollowFiber;
