within HenryBGPlant.H1970_TimeResponse_MLP_B1;
model AdaptiveH1Break
  "AP1000 fluid-port break component using the frozen raw-input MLP-A (B1 package name retained)"
  import Modelica.Units.SI;

  replaceable package Medium = Modelica.Media.Water.StandardWater
    annotation (choicesAllMatching=true);

  TRANSFORM.Fluid.Interfaces.FluidPort_State port_b(redeclare package Medium=Medium)
    "Connection to the cold leg or other upstream node"
    annotation (Placement(transformation(extent={{130,-6},{146,10}}),
        iconTransformation(extent={{130,-6},{146,10}})));
  Modelica.Blocks.Interfaces.RealInput opening
    "Break opening: 0 closed, 1 fully open"
    annotation (Placement(transformation(extent={{-154,-12},{-130,12}}),
        iconTransformation(extent={{-154,-12},{-130,12}})));

  parameter SI.Length diameter=0.1524 "Equivalent break diameter";
  parameter SI.Length length=0.1
    "Hydraulic path length; selected AP1000 integration value";
  parameter Real K_entry(min=0)=0.5
    "Explicit local loss coefficient; database-domain nominal";
  parameter SI.Length epsilon(min=0)=25e-6
    "Absolute roughness; TRANSFORM standard pipe default";
  parameter Real Cd(min=0)=1.0
    "Additional discharge coefficient; default 1 because H1 already includes hydraulic loss";
  parameter SI.MassFlowRate m_flow_offset(min=0)=0
    "Constant mass-flow reduction applied after the discharge multiplier";
  parameter SI.Pressure p_down=101325 "Environment/backpressure";
  parameter SI.Temperature T_sink=298.15 "Environment reverse-flow enthalpy temperature";
  parameter Boolean limitInputs=true
    "Clamp the six MLP features to the training axis-aligned bounds";
  parameter Real openingEps=1e-10 "Closed-state leakage threshold";

  final parameter SI.Area area=Modelica.Constants.pi*diameter^2/4;
  final parameter SI.SpecificEnthalpy h_sink=
    Medium.specificEnthalpy_pT(p_down, T_sink);

  SI.Pressure p_up_raw;
  SI.SpecificEnthalpy h_up_raw;
  SI.Pressure p_up;
  SI.SpecificEnthalpy h_up;
  SI.Length diameterMLP;
  SI.Length lengthMLP;
  Real K_entryMLP;
  SI.Length epsilonMLP;
  Real Gc(unit="kg/(m2.s)") "MLP-predicted time-response B1 critical mass flux";
  SI.Pressure Pc "MLP-predicted time-response B1 critical pressure";
  Real insideTrainingBox(min=0, max=1);
  Real chokedFlag(min=0, max=1);
  Real unsupportedSubcritical(min=0, max=1);
  Real openingActual(min=0, max=1);
  SI.MassFlowRate m_break_raw
    "Uncorrected break mass flow before Cd scaling and the constant offset";
  SI.MassFlowRate m_break
    "Corrected mass flow from the primary system to the environment";
  Real inputClamped(min=0, max=1)
    "1 when at least one raw feature lies outside the training bounding box";

equation
  p_up_raw = port_b.p;
  h_up_raw = inStream(port_b.h_outflow);

  p_up = noEvent(if limitInputs then
    min(Data.inputMaximum[1], max(Data.inputMinimum[1], p_up_raw))
    else max(1, p_up_raw));
  h_up = noEvent(if limitInputs then
    min(Data.inputMaximum[2], max(Data.inputMinimum[2], h_up_raw)) else h_up_raw);
  diameterMLP = noEvent(if limitInputs then
    min(Data.inputMaximum[3], max(Data.inputMinimum[3], diameter)) else diameter);
  lengthMLP = noEvent(if limitInputs then
    min(Data.inputMaximum[4], max(Data.inputMinimum[4], length))
    else length);
  K_entryMLP = noEvent(if limitInputs then
    min(Data.inputMaximum[5], max(Data.inputMinimum[5], K_entry)) else K_entry);
  epsilonMLP = noEvent(if limitInputs then
    min(Data.inputMaximum[6], max(Data.inputMinimum[6], epsilon))
    else epsilon);

  inputClamped = noEvent(if limitInputs and
    (p_up_raw < Data.inputMinimum[1] or p_up_raw > Data.inputMaximum[1] or
     h_up_raw < Data.inputMinimum[2] or h_up_raw > Data.inputMaximum[2] or
     diameter < Data.inputMinimum[3] or diameter > Data.inputMaximum[3] or
     length < Data.inputMinimum[4] or length > Data.inputMaximum[4] or
     K_entry < Data.inputMinimum[5] or K_entry > Data.inputMaximum[5] or
     epsilon < Data.inputMinimum[6] or epsilon > Data.inputMaximum[6])
    then 1 else 0);

  openingActual = noEvent(if opening <= openingEps then 0
    else min(1, max(0, opening)));

   (Gc, Pc, insideTrainingBox) =
    predict(p_up, h_up, diameterMLP, lengthMLP, K_entryMLP, epsilonMLP,
      pDown=p_down,
      enabled=noEvent(openingActual > 0 and p_up_raw > p_down));

  chokedFlag = noEvent(if openingActual > 0 and p_up_raw > p_down
    and p_down <= Pc then 1 else 0);

  unsupportedSubcritical = noEvent(if openingActual > 0 and p_up_raw > p_down
    and p_down > Pc then 1 else 0);

  // Only the validated choked branch is active. Unsupported subcritical flashing is not fabricated.
  m_break_raw = noEvent(if openingActual <= 0 or p_up_raw <= p_down or
    chokedFlag < 0.5 then 0 else openingActual*area*Gc);
  m_break = noEvent(max(0, Cd*m_break_raw - m_flow_offset));

  port_b.m_flow = m_break;
  port_b.h_outflow = h_sink;
  port_b.Xi_outflow = zeros(Medium.nXi);
  port_b.C_outflow = zeros(Medium.nC);

  annotation (
    defaultComponentName="timeResponseBreak",
    Icon(coordinateSystem(extent={{-160,-100},{160,100}}), graphics={
      Text(extent={{-60,85},{56,68}},                            textColor={0,85,170},
          textString="临界流破口组件"),
      Rectangle(
        extent={{-130,60},{130,-70}},
        lineColor={95,95,95},
        fillColor={245,245,245},
        fillPattern=FillPattern.Solid,
        borderPattern=BorderPattern.Raised),
      Rectangle(
        extent={{-110,22},{22,-18}},
        lineColor={0,85,170},
        fillColor={0,127,255},
        fillPattern=FillPattern.HorizontalCylinder),
      Rectangle(
        extent={{70,22},{118,-18}},
        lineColor={0,85,170},
        fillColor={0,127,255},
        fillPattern=FillPattern.HorizontalCylinder),
      Ellipse(
        extent={{-118,23},{-102,-19}},
        lineColor={0,85,170},
        fillColor={170,213,255},
        fillPattern=FillPattern.Solid),
      Ellipse(
        extent={{110,23},{126,-19}},
        lineColor={0,85,170},
        fillColor={170,213,255},
        fillPattern=FillPattern.Solid),
      Polygon(
        points={{22,22},{38,48},{48,15},{70,22},{58,0},{70,-18},{42,-8},{22,-18},
              {32,4},{22,22}},
        lineColor={180,0,0},
        fillColor={255,85,85},
        fillPattern=FillPattern.Solid),
      Line(
        points={{46,-8},{32,-46}},
        color={0,127,255},
        thickness=0.5),
      Line(
        points={{50,-4},{60,-48}},
        color={0,127,255},
        thickness=0.5),
      Line(
        points={{54,2},{84,-38}},
        color={0,127,255},
        thickness=0.5),
      Ellipse(
        extent={{26,-54},{36,-44}},
        lineColor={0,127,255},
        fillColor={170,213,255},
        fillPattern=FillPattern.Solid),
      Ellipse(
        extent={{56,-56},{68,-44}},
        lineColor={0,127,255},
        fillColor={170,213,255},
        fillPattern=FillPattern.Solid),
      Ellipse(
        extent={{82,-44},{94,-32}},
        lineColor={0,127,255},
        fillColor={170,213,255},
        fillPattern=FillPattern.Solid),
      Text(
        extent={{120,-8},{173,-24}},
        textColor={0,85,170},
        textString="RCS")}),
    Documentation(info="<html>
<p>Raw mass flow is opening*area*Gc when the atmospheric discharge is choked.
The fluid-port flow is max(0, Cd*m_break_raw - m_flow_offset), allowing an optional
constant flow reduction without producing reverse break flow.</p>
<p>The model does not invent a closure for Pc&lt;p_down&lt;p_up. In that unsupported
region it sets mass flow to zero and raises <code>unsupportedSubcritical</code>.</p>
<p><code>inputClamped</code> must be monitored in AP1000 runs because the frozen
training pressure range starts at 5 MPa.</p>
</html>"));
end AdaptiveH1Break;
