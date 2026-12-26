within HollowFiber;
package Interfaces "Directional moist-gas connectors"
  extends Modelica.Icons.InterfacesPackage;
  import SI = Modelica.Units.SI;

  connector GasInlet "Steady moist-gas stream entering a component"
    input SI.AbsolutePressure p "Total pressure";
    input SI.Temperature T "Temperature";
    input SI.MassFlowRate m_a "Dry-air mass flow rate";
    input SI.MassFlowRate m_v "Water-vapour mass flow rate";
    annotation (Icon(graphics={Ellipse(extent={{-100,100},{100,-100}}, lineColor={0,127,255},
      fillColor={0,127,255}, fillPattern=FillPattern.Solid)}));
  end GasInlet;

  connector GasOutlet "Steady moist-gas stream leaving a component"
    output SI.AbsolutePressure p "Total pressure";
    output SI.Temperature T "Temperature";
    output SI.MassFlowRate m_a "Dry-air mass flow rate";
    output SI.MassFlowRate m_v "Water-vapour mass flow rate";
    annotation (Icon(graphics={Ellipse(extent={{-100,100},{100,-100}}, lineColor={0,127,255},
      fillColor={255,255,255}, fillPattern=FillPattern.Solid)}));
  end GasOutlet;

  annotation (Documentation(info="<html><p>The models are steady and flows have a fixed direction, so a causal
(input/output) connector carrying p, T and the two component mass flows is enough. Connect an outlet to an inlet.</p></html>"));
end Interfaces;
