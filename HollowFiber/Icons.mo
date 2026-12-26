within HollowFiber;
package Icons "Icons used by the library's components (graphics only, no equations)"
  extends Modelica.Icons.IconsPackage;

  partial class Module "Hollow fiber module: cylindrical shell, potted headers, fibers"
    annotation (Icon(coordinateSystem(preserveAspectRatio=true, extent={{-100,-100},{100,100}}), graphics={
      Rectangle(extent={{-82,40},{82,-40}}, lineColor={90,90,90}, fillColor={226,232,238},
        fillPattern=FillPattern.HorizontalCylinder, radius=6),
      Rectangle(extent={{-82,30},{82,25}}, lineColor={170,120,40}, fillColor={250,215,140},
        fillPattern=FillPattern.HorizontalCylinder),
      Rectangle(extent={{-82,17},{82,12}}, lineColor={170,120,40}, fillColor={250,215,140},
        fillPattern=FillPattern.HorizontalCylinder),
      Rectangle(extent={{-82,4},{82,-1}}, lineColor={170,120,40}, fillColor={250,215,140},
        fillPattern=FillPattern.HorizontalCylinder),
      Rectangle(extent={{-82,-9},{82,-14}}, lineColor={170,120,40}, fillColor={250,215,140},
        fillPattern=FillPattern.HorizontalCylinder),
      Rectangle(extent={{-82,-22},{82,-27}}, lineColor={170,120,40}, fillColor={250,215,140},
        fillPattern=FillPattern.HorizontalCylinder),
      Rectangle(extent={{-100,42},{-82,-42}}, lineColor={70,70,70}, fillColor={150,155,160},
        fillPattern=FillPattern.HorizontalCylinder, radius=4),
      Rectangle(extent={{82,42},{100,-42}}, lineColor={70,70,70}, fillColor={150,155,160},
        fillPattern=FillPattern.HorizontalCylinder, radius=4),
      Text(extent={{-150,92},{150,56}}, textString="%name", textColor={0,0,255})}));
  end Module;

  partial class Source "Stream source"
    annotation (Icon(coordinateSystem(preserveAspectRatio=true, extent={{-100,-100},{100,100}}), graphics={
      Rectangle(extent={{-90,50},{50,-50}}, lineColor={60,60,60}, fillColor={235,245,255},
        fillPattern=FillPattern.Solid, radius=14),
      Polygon(points={{50,28},{96,0},{50,-28},{50,28}}, lineColor={60,60,60}, fillColor={60,60,60},
        fillPattern=FillPattern.Solid),
      Ellipse(extent={{-66,26},{-14,-26}}, lineColor={60,60,60}, fillColor={255,255,255}, fillPattern=FillPattern.Solid),
      Line(points={{-40,26},{-40,-26}}, color={60,60,60}),
      Line(points={{-66,0},{-14,0}}, color={60,60,60}),
      Text(extent={{-150,100},{150,62}}, textString="%name", textColor={0,0,255})}));
  end Source;

  partial class Sink "Stream sink"
    annotation (Icon(coordinateSystem(preserveAspectRatio=true, extent={{-100,-100},{100,100}}), graphics={
      Polygon(points={{-96,28},{-50,0},{-96,-28},{-96,28}}, lineColor={60,60,60}, fillColor={60,60,60},
        fillPattern=FillPattern.Solid),
      Rectangle(extent={{-50,50},{90,-50}}, lineColor={60,60,60}, fillColor={240,240,240},
        fillPattern=FillPattern.Solid, radius=14),
      Polygon(points={{-10,22},{40,0},{-10,-22},{-10,22}}, lineColor={120,120,120}, fillColor={200,200,200},
        fillPattern=FillPattern.Solid),
      Line(points={{50,30},{50,-30}}, color={120,120,120}, thickness=1),
      Text(extent={{-150,100},{150,62}}, textString="%name", textColor={0,0,255})}));
  end Sink;

  partial class ClosedEnd "Dead end: no sweep, fixed permeate pressure"
    annotation (Icon(coordinateSystem(preserveAspectRatio=true, extent={{-100,-100},{100,100}}), graphics={
      Rectangle(extent={{-40,40},{100,-40}}, lineColor={60,60,60}, fillColor={235,235,235},
        fillPattern=FillPattern.Solid),
      Rectangle(extent={{-60,60},{-40,-60}}, lineColor={60,60,60}, fillColor={90,90,90},
        fillPattern=FillPattern.Solid),
      Text(extent={{-30,22},{94,-22}}, textString="p", textColor={60,60,60}),
      Text(extent={{-150,100},{150,66}}, textString="%name", textColor={0,0,255})}));
  end ClosedEnd;

  partial class Compressor "Compressor"
    annotation (Icon(coordinateSystem(preserveAspectRatio=true, extent={{-100,-100},{100,100}}), graphics={
      Ellipse(extent={{-70,70},{70,-70}}, lineColor={60,60,60}, fillColor={255,248,200},
        fillPattern=FillPattern.Sphere),
      Line(points={{-60,36},{60,16}}, color={60,60,60}, thickness=0.5),
      Line(points={{-60,-36},{60,-16}}, color={60,60,60}, thickness=0.5),
      Line(points={{-100,0},{-70,0}}, color={60,60,60}),
      Line(points={{70,0},{100,0}}, color={60,60,60}),
      Text(extent={{-150,-78},{150,-112}}, textString="%name", textColor={0,0,255})}));
  end Compressor;

  partial class Pump "Vacuum pump"
    annotation (Icon(coordinateSystem(preserveAspectRatio=true, extent={{-100,-100},{100,100}}), graphics={
      Ellipse(extent={{-70,70},{70,-70}}, lineColor={60,60,60}, fillColor={255,215,215},
        fillPattern=FillPattern.Sphere),
      Polygon(points={{-36,50},{60,0},{-36,-50},{-36,50}}, lineColor={60,60,60}, fillColor={255,255,255},
        fillPattern=FillPattern.Solid),
      Line(points={{-100,0},{-70,0}}, color={60,60,60}),
      Text(extent={{-150,112},{150,78}}, textString="%name", textColor={0,0,255})}));
  end Pump;

  partial class Heater "Heat-recovery ventilator with electric heater"
    annotation (Icon(coordinateSystem(preserveAspectRatio=true, extent={{-100,-100},{100,100}}), graphics={
      Rectangle(extent={{-90,50},{90,-50}}, lineColor={60,60,60}, fillColor={255,235,225},
        fillPattern=FillPattern.Solid, radius=6),
      Line(points={{-70,0},{-55,25},{-35,-25},{-15,25},{5,-25},{25,25},{45,-25},{60,0},{70,0}},
        color={200,40,20}, thickness=0.75),
      Text(extent={{-150,100},{150,62}}, textString="%name", textColor={0,0,255})}));
  end Heater;

  partial class Dryer "Convective dryer"
    annotation (Icon(coordinateSystem(preserveAspectRatio=true, extent={{-100,-100},{100,100}}), graphics={
      Rectangle(extent={{-90,60},{90,-60}}, lineColor={60,60,60}, fillColor={255,236,200},
        fillPattern=FillPattern.Solid, radius=4),
      Line(points={{-90,-30},{90,-30}}, color={150,110,60}, thickness=0.5),
      Rectangle(extent={{-70,-30},{-40,-12}}, lineColor={150,110,60}, fillColor={210,170,110}, fillPattern=FillPattern.Solid),
      Rectangle(extent={{-15,-30},{15,-12}}, lineColor={150,110,60}, fillColor={210,170,110}, fillPattern=FillPattern.Solid),
      Rectangle(extent={{40,-30},{70,-12}}, lineColor={150,110,60}, fillColor={210,170,110}, fillPattern=FillPattern.Solid),
      Line(points={{-50,6},{-45,22},{-50,38}}, color={120,170,220}, smooth=Smooth.Bezier),
      Line(points={{0,6},{5,22},{0,38}}, color={120,170,220}, smooth=Smooth.Bezier),
      Line(points={{50,6},{55,22},{50,38}}, color={120,170,220}, smooth=Smooth.Bezier),
      Text(extent={{-150,108},{150,70}}, textString="%name", textColor={0,0,255})}));
  end Dryer;

  partial class CrossSection "Library icon: cross-section of a hollow fiber module"
    annotation (Icon(coordinateSystem(preserveAspectRatio=true, extent={{-100,-100},{100,100}}), graphics={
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
      Ellipse(extent={{-35,-47},{-25,-57}}, lineColor={170,120,40}, fillColor={255,255,255}, fillPattern=FillPattern.Solid)}));
  end CrossSection;

  annotation (Documentation(info="<html><p>Partial classes that only carry graphics. Components extend them
and add their own port stubs and labels.</p></html>"));
end Icons;
