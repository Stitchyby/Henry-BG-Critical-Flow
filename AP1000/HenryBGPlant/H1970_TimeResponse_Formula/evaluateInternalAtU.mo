within HenryBGPlant.H1970_TimeResponse_Formula;
function evaluateInternalAtU
  "Solve onset at u=l_n/L, then evaluate the local-time critical/hydraulic trial"
  input Modelica.Units.SI.Pressure p0;
  input Modelica.Units.SI.SpecificEnthalpy h0;
  input Modelica.Units.SI.Length diameter;
  input Modelica.Units.SI.Length length;
  input Real K_entry;
  input Modelica.Units.SI.Length epsilon;
  input Modelica.Units.SI.Pressure pDown;
  input Real u;
  output Boolean valid;
  output Real G(unit="kg/(m2.s)");
  output Modelica.Units.SI.Pressure Pc;
  output Modelica.Units.SI.Pressure pressureResidual;
  output Real xCritical;
  output Real criticalResidual;
  output TrialInfo info;
protected
  Real T0;
  Real s0;
  Real v0;
  Real mu0;
  Real Pn;
  Real deltaPOnset;
  Real lOnset;
  Real gLo;
  Real gHi;
  Real gMid;
  Real fD;
  Real onsetResidual;
algorithm
  info := TrialInfo(0,0,0,0,0,0,0,0,0,0);
  valid := false;
  G := 0;
  Pc := pDown;
  pressureResidual := 1e30;
  xCritical := 0;
  criticalResidual := 1e6;
  if not (diameter > 0 and length > 0 and 1+K_entry > 0 and epsilon >= 0 and
      p0 > pDown and u > 0 and u < 1) then
    return;
  end if;
  (T0,s0,v0,mu0) := inletData(p0,h0);
  Pn := Constants.onsetFactor*Medium.saturationPressure(T0);
  deltaPOnset := p0-Pn;
  lOnset := u*length;
  if deltaPOnset <= 0 then
    return;
  end if;
  gLo := 1;
  gHi := 2e5;
  for grow in 1:4 loop
    fD := frictionFactor(gHi*diameter/mu0,epsilon/diameter);
    onsetResidual := 0.5*gHi*gHi*v0*(1+K_entry+fD*lOnset/diameter)-deltaPOnset;
    if onsetResidual < 0 then
      gHi := 2*gHi;
    end if;
  end for;
  for iteration in 1:55 loop
    gMid := 0.5*(gLo+gHi);
    fD := frictionFactor(gMid*diameter/mu0,epsilon/diameter);
    onsetResidual := 0.5*gMid*gMid*v0*(1+K_entry+fD*lOnset/diameter)-deltaPOnset;
    if onsetResidual > 0 then
      gHi := gMid;
    else
      gLo := gMid;
    end if;
  end for;
  G := 0.5*(gLo+gHi);
  (valid,Pc,pressureResidual,xCritical,criticalResidual,info) := evaluateAtMassFlux(
    p0,h0,diameter,length,K_entry,epsilon,pDown,G,false);
end evaluateInternalAtU;
