within HenryBGPlant.H1970_TimeResponse_Formula;
function thetaBP "Bubble growth timescale at each trial pressure with the 1/e residual superheat criterion"
  import IF97 = Modelica.Media.Water.IF97_Utilities;
  input Real T0;
  input Real Pm;
  output Real theta "s, zero if trial is inadmissible";
protected
  Modelica.Media.Common.IF97BaseTwoPhase liq;
  Modelica.Media.Common.IF97BaseTwoPhase vap;
  Real Ts;
  Real E;
  Real Ja;
  Real Ja13;
  Real Nu;
  Real alpha;
algorithm
  theta := 0;
  if Pm < Constants.pMin or Pm > Constants.pMax then
    return;
  end if;
  Ts := Medium.saturationTemperature(Pm);
  if T0 <= Ts then
    return;
  end if;
  liq := IF97.waterBaseProp_pT(Pm,Ts,1);
  vap := IF97.waterBaseProp_pT(Pm,Ts,2);
  E := liq.cp*(T0-Ts)/(vap.h-liq.h);
  if E <= 0 or Constants.qBP*E >= 1 then
    return;
  end if;
  Ja := liq.rho/vap.rho*E;
  Ja13 := Ja^(1.0/3.0);
  Nu := 2 + 12/Modelica.Constants.pi*(Ja+0.5*(Modelica.Constants.pi/6)^(2.0/3.0)*Ja13);
  alpha := liquidConductivity(liq)/(liq.rho*liq.cp);
  theta := Constants.C_BP*1e-9/(alpha*Nu*Ja13)*
    ((1-Constants.qBP)/(1-Constants.qBP*E))^(2.0/3.0);
end thetaBP;
