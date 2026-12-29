within HenryBGPlant.H1970_TimeResponse_Formula;
block AdaptiveH1MassFlux "Henry-BG calculation block without fluid ports"
  import Modelica.Units.SI;
  Modelica.Blocks.Interfaces.RealInput p_up(unit="Pa");
  Modelica.Blocks.Interfaces.RealInput h_up(unit="J/kg");
  Modelica.Blocks.Interfaces.RealOutput Gc(unit="kg/(m2.s)");
  Modelica.Blocks.Interfaces.RealOutput Pc(unit="Pa");
  Modelica.Blocks.Interfaces.RealOutput l_n_over_L;
  Modelica.Blocks.Interfaces.RealOutput regime;
  Modelica.Blocks.Interfaces.RealOutput solverValid;
  Modelica.Blocks.Interfaces.RealOutput chokedFlag;

  parameter SI.Length diameter=0.1524;
  parameter SI.Length length=0.1;
  parameter Real K_entry(min=0)=0.5;
  parameter SI.Length epsilon(min=0)=25e-6;
  parameter SI.Pressure p_down=101325;
  parameter Boolean limitInputs=true;
  SI.Pressure pFormula;
  SI.SpecificEnthalpy hFormula;
  TrialInfo bp "Henry-BG diagnostics, zero outside flashing regimes";
equation
  pFormula = noEvent(if limitInputs then min(16e6,max(5e6,p_up)) else p_up);
  hFormula = noEvent(if limitInputs then min(1649665.3078723219,
    max(830545.9396283481,h_up)) else h_up);
  (Gc,Pc,l_n_over_L,regime,solverValid,bp) = solve(
    pFormula,hFormula,diameter,length,K_entry,epsilon,p_down);
  chokedFlag = noEvent(if solverValid > 0.5 and p_down <= Pc then 1 else 0);
end AdaptiveH1MassFlux;
