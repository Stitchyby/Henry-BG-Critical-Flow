within HenryBGPlant.H1970_TimeResponse_Formula;
function criticalTerms "Extended Henry-Fauske critical residual at one Pc"
  input Modelica.Units.SI.SpecificEntropy s0;
  input Modelica.Units.SI.SpecificVolume v0;
  input Real G(unit="kg/(m2.s)");
  input Modelica.Units.SI.Pressure Pc;
  input Modelica.Units.SI.Length diameter;
  input Modelica.Units.SI.Length Ldev;
  input Real T0;
  input Real pStart;
  input Real tdev "rho_n*Ldev/G in s";
  output Boolean valid;
  output Real residual "log(G^2 Acrit)";
  output Real xCritical;
  output Modelica.Units.SI.SpecificVolume vlCritical;
  output Modelica.Units.SI.SpecificVolume vgCritical;
  output Real phiTime;
  output Real theta;
  output Real Neffective;
protected
  Real sf;
  Real sg;
  Real muL;
  Real muG;
  Real vlM;
  Real vgM;
  Real sfM;
  Real sgM;
  Real muLM;
  Real muGM;
  Real vlP;
  Real vgP;
  Real sfP;
  Real sgP;
  Real muLP;
  Real muGP;
  Real step;
  Real dsf;
  Real dsg;
  Real xE;
  Real NH;
  Real xLongBase;
  Real lengthFactor;
  Real dxEdP;
  Real Acrit;
algorithm
  valid := false;
  vlCritical := 0;
  vgCritical := 0;
  residual := 1e6;
  xCritical := 0;
  phiTime := 0;
  theta := 0;
  Neffective := 0;
  step := max(Pc*1e-5,10);
  if not (G > 0 and v0 > 0 and diameter > 0 and Ldev > 0 and
      Pc > Constants.pMin and Pc < pStart and pStart < Constants.pMax and
      Pc-step > 611.657 and Pc+step < 16.529e6 and tdev > 0) then
    return;
  end if;
  (vlCritical,vgCritical,sf,sg,muL,muG) := saturationData(Pc,false);
  xE := (s0 - sf)/(sg - sf);
  valid := xE > 0 and xE < 1;
  if valid then
    NH := if xE < 0.05 then 20*xE else 1;
    xLongBase := NH*xE;
    valid := xLongBase > 0 and xLongBase < 1;
    if valid then
      theta := thetaBP(T0,0.5*(pStart+Pc));
      if theta <= 0 then
        valid := false;
        return;
      end if;
      phiTime := 1-exp(-tdev/theta);
      lengthFactor := 1 - exp(-Constants.B_Henry*Ldev/diameter);
      Neffective := phiTime*NH;
      xCritical := phiTime*lengthFactor*xLongBase;
      // Phi is held fixed in the local critical derivative.
      (vlM,vgM,sfM,sgM,muLM,muGM) := saturationData(Pc - step,false);
      (vlP,vgP,sfP,sgP,muLP,muGP) := saturationData(Pc + step,false);
      dsf := (sfP - sfM)/(2*step);
      dsg := (sgP - sgM)/(2*step);
      dxEdP := -((1 - xE)*dsf + xE*dsg)/(sg - sf);
      Acrit := xCritical*vgCritical/Pc - (vgCritical - v0)*Neffective*dxEdP;
      valid := Acrit > 0 and xCritical < 1;
      if valid then
        residual := log(G*G*Acrit);
      end if;
    end if;
  end if;
end criticalTerms;
