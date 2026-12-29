within HenryBGPlant.H1970_TimeResponse_Formula;
record TrialInfo "Henry-BG diagnostics for a converged flashing root"
  Modelica.Units.SI.Pressure pStart;
  Modelica.Units.SI.Pressure Pm;
  Modelica.Units.SI.Length Ldev;
  Modelica.Units.SI.Time tdev;
  Modelica.Units.SI.Time Theta_BP;
  Real Phi;
  Real xCritical;
  Real Neff;
  Real criticalResidual;
  Real relativePressureResidual;
end TrialInfo;
