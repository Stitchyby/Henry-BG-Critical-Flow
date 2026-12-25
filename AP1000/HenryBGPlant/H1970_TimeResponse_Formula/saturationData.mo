within HenryBGPlant.H1970_TimeResponse_Formula;
function saturationData "Saturated liquid/vapor properties at pressure"
  input Modelica.Units.SI.Pressure p;
  output Modelica.Units.SI.SpecificVolume vl;
  output Modelica.Units.SI.SpecificVolume vg;
  output Modelica.Units.SI.SpecificEntropy sf;
  output Modelica.Units.SI.SpecificEntropy sg;
  output Modelica.Units.SI.DynamicViscosity muL;
  output Modelica.Units.SI.DynamicViscosity muG;
  input Boolean withViscosity=true;
protected
  Modelica.Media.Common.IF97BaseTwoPhase liq;
  Modelica.Media.Common.IF97BaseTwoPhase vap;
  Real Ts;
algorithm
  Ts := Medium.saturationTemperature(p);
  liq := Modelica.Media.Water.IF97_Utilities.waterBaseProp_pT(p,Ts,1);
  vap := Modelica.Media.Water.IF97_Utilities.waterBaseProp_pT(p,Ts,2);
  vl := 1/liq.rho;
  vg := 1/vap.rho;
  sf := liq.s;
  sg := vap.s;
  muL := if withViscosity then waterViscosity(liq.rho,Ts) else 0;
  muG := if withViscosity then waterViscosity(vap.rho,Ts) else 0;
end saturationData;
