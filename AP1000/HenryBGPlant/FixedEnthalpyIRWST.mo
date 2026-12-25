within HenryBGPlant;
// Project specialization of the TRANSFORM tank balance for pure water.
// Fixed specific enthalpy, fixed initial level, and a single liquid port.
// See THIRD_PARTY.md for the upstream attribution and changes.
model FixedEnthalpyIRWST "Finite water inventory at fixed specific enthalpy"
  replaceable package Medium = Modelica.Media.Water.StandardWater
    constrainedby Modelica.Media.Interfaces.PartialMedium;
  parameter SI.Area A;
  parameter SI.Volume V0 = 0;
  parameter SI.AbsolutePressure p_start;
  input SI.AbsolutePressure p_surface = p_start;
  parameter SI.Length level_start;
  parameter SI.Temperature T_start;
  parameter SI.Length dheight;
  parameter Boolean allowFlowReversal = false;
  final parameter SI.SpecificEnthalpy h_start =
    Medium.specificEnthalpy_pTX(p_start, T_start, Medium.X_default);
  final parameter SI.Density rho_start =
    Medium.density(Medium.setState_phX(p_start, h_start, Medium.X_default));
  TRANSFORM.Fluid.Interfaces.FluidPort_State port(
    redeclare package Medium = Medium,
    m_flow(min=if allowFlowReversal then -Modelica.Constants.inf else 0),
    h_outflow(start=h_start),
    p(start=p_start + rho_start*Modelica.Constants.g_n*level_start));
  SI.Length level(start=level_start, fixed=true, stateSelect=StateSelect.prefer);
  SI.Volume V;
  SI.Mass m;
  SI.Density rho;
  SI.AbsolutePressure p(start=p_start);
  SI.SpecificEnthalpy h;
equation
  assert(Medium.nXi == 0 and Medium.nC == 0, "IRWST requires pure water without trace substances.");
  h = h_start;
  rho = Medium.density(Medium.setState_phX(p_surface, h));
  V = V0 + A*level;
  m = rho*V;
  der(m) = port.m_flow;
  p = p_surface + rho*Modelica.Constants.g_n*level;
  port.p = p + rho*Modelica.Constants.g_n*dheight;
  port.h_outflow = h;
  port.Xi_outflow = Medium.X_default[1:Medium.nXi];
  port.C_outflow = zeros(Medium.nC);
end FixedEnthalpyIRWST;
