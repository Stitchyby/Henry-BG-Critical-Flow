within HenryBGPlant.H1970_TimeResponse_Formula;
model AdaptiveH1Break "AP1000 break component using the Henry-BG equations"
  import Modelica.Units.SI;
  replaceable package Medium = Modelica.Media.Water.StandardWater
    annotation (choicesAllMatching=true);
  TRANSFORM.Fluid.Interfaces.FluidPort_State port_b(redeclare package Medium=Medium)
    annotation (Placement(transformation(extent={{130,-6},{146,10}})));
  Modelica.Blocks.Interfaces.RealInput opening
    annotation (Placement(transformation(extent={{-154,-12},{-130,12}})));

  parameter SI.Length diameter=0.1524;
  parameter SI.Length length=0.1;
  parameter Real K_entry(min=0)=0.5;
  parameter SI.Length epsilon(min=0)=25e-6;
  parameter Real Cd(min=0)=1.0;
  parameter SI.MassFlowRate m_flow_offset(min=0)=0
    "Constant mass-flow reduction applied after the discharge multiplier";
  parameter SI.Pressure p_down=101325;
  parameter SI.Temperature T_sink=298.15;
  parameter Boolean limitInputs=true;
  parameter Real openingEps=1e-10;
  final parameter SI.Area area=Modelica.Constants.pi*diameter^2/4;
  final parameter SI.SpecificEnthalpy h_sink=Medium.specificEnthalpy_pT(p_down,T_sink);

  SI.Pressure p_up_raw;
  SI.SpecificEnthalpy h_up_raw;
  SI.Pressure pFormula;
  SI.SpecificEnthalpy hFormula;
  Real Gc(unit="kg/(m2.s)");
  SI.Pressure Pc;
  Real l_n_over_L;
  Real regime "0 inactive/failed, 1 internal, 2 liquid fallback, 3 inlet";
  Real solverValid;
  Real chokedFlag;
  Real unsupportedSubcritical;
  Real openingActual;
  SI.MassFlowRate m_break_raw
    "Uncorrected break mass flow before Cd scaling and the constant offset";
  SI.MassFlowRate m_break;
  Real inputClamped;
  TrialInfo bp "Henry-BG diagnostics, zero outside flashing regimes";
equation
  p_up_raw = port_b.p;
  h_up_raw = inStream(port_b.h_outflow);
  pFormula = noEvent(if limitInputs then min(16e6,max(5e6,p_up_raw)) else p_up_raw);
  hFormula = noEvent(if limitInputs then min(1649665.3078723219,
    max(830545.9396283481,h_up_raw)) else h_up_raw);
  inputClamped = noEvent(if limitInputs and (pFormula <> p_up_raw or hFormula <> h_up_raw)
    then 1 else 0);
  openingActual = noEvent(if opening <= openingEps then 0 else min(1,max(0,opening)));
  (Gc,Pc,l_n_over_L,regime,solverValid,bp) = solve(
    pFormula,hFormula,diameter,length,K_entry,epsilon,p_down,
    openingActual > openingEps and p_up_raw > p_down);
  chokedFlag = noEvent(if solverValid > 0.5 and p_down <= Pc then 1 else 0);
  unsupportedSubcritical = noEvent(if p_up_raw > p_down and p_down > Pc then 1 else 0);
  m_break_raw = noEvent(if openingActual <= 0 or p_up_raw <= p_down or chokedFlag < 0.5
    then 0 else openingActual*area*Gc);
  m_break = noEvent(max(0, Cd*m_break_raw - m_flow_offset));
  port_b.m_flow = m_break;
  port_b.h_outflow = h_sink;
  port_b.Xi_outflow = zeros(Medium.nXi);
  port_b.C_outflow = zeros(Medium.nC);

  annotation(defaultComponentName="formulaBreak",
    Documentation(info="<html><p>The break component evaluates the Henry-BG equations directly.
The fluid interface and discharge logic are intentionally identical so CPU
timings compare the physical solver with the neural surrogate.</p></html>"));
end AdaptiveH1Break;
