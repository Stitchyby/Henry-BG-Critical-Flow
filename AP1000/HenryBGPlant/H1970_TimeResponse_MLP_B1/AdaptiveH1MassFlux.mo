within HenryBGPlant.H1970_TimeResponse_MLP_B1;
block AdaptiveH1MassFlux
  "Fluid-port-free Henry1970 + hydraulic-loss MLP calculation block"
  import Modelica.Units.SI;

  Modelica.Blocks.Interfaces.RealInput p_up(unit="Pa")
    "Upstream absolute pressure"
    annotation (Placement(transformation(extent={{-120,50},{-80,90}})));
  Modelica.Blocks.Interfaces.RealInput h_up(unit="J/kg")
    "Upstream specific enthalpy"
    annotation (Placement(transformation(extent={{-120,0},{-80,40}})));

  Modelica.Blocks.Interfaces.RealOutput Gc(unit="kg/(m2.s)")
    "H1 critical mass flux"
    annotation (Placement(transformation(extent={{100,65},{120,85}})));
  Modelica.Blocks.Interfaces.RealOutput Pc(unit="Pa")
    "H1 critical pressure"
    annotation (Placement(transformation(extent={{100,30},{120,50}})));
  Modelica.Blocks.Interfaces.RealOutput insideTrainingBox
    "1 when all six internal features are inside the training bounding box"
    annotation (Placement(transformation(extent={{100,-5},{120,15}})));
  Modelica.Blocks.Interfaces.RealOutput chokedFlag
    "1 when p_down <= Pc"
    annotation (Placement(transformation(extent={{100,-40},{120,-20}})));
  Modelica.Blocks.Interfaces.RealOutput unsupportedSubcritical
    "1 when p_up>p_down>Pc; no flashing-subcritical closure is supplied"
    annotation (Placement(transformation(extent={{100,-75},{120,-55}})));

  parameter SI.Length diameter=0.1524 "Break/hydraulic diameter";
  parameter SI.Length length=0.1 "Hydraulic path length";
  parameter Real K_entry(min=0)=0.5 "Explicit local loss coefficient";
  parameter SI.Length epsilon(min=0)=25e-6 "Absolute roughness";
  parameter SI.Pressure p_down=101325 "Environment/backpressure";

equation
  (Gc, Pc, insideTrainingBox) =
    predict(p_up, h_up, diameter, length, K_entry, epsilon);
  chokedFlag = noEvent(if p_down <= Pc then 1 else 0);
  unsupportedSubcritical = noEvent(if p_up > p_down and p_down > Pc then 1 else 0);

  annotation (
    defaultComponentName="h1MLP",
    Icon(graphics={
      Rectangle(extent={{-100,100},{100,-100}}, lineColor={0,110,75},
        fillColor={232,248,241}, fillPattern=FillPattern.Solid),
      Text(extent={{-90,35},{90,-5}}, textString="TR-B1", textColor={0,110,75}),
      Text(extent={{-90,-15},{90,-55}}, textString="G=%Gc", textColor={0,110,75})}),
    Documentation(info="<html><p>Standalone numerical block for checking the frozen H1 MLP without fluid ports.</p></html>"));
end AdaptiveH1MassFlux;
