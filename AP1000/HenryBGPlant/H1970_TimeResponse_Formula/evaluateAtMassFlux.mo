within HenryBGPlant.H1970_TimeResponse_Formula;
function evaluateAtMassFlux
  "Critical-pressure candidate and local-time hydraulic residual at fixed G"
  input Modelica.Units.SI.Pressure p0;
  input Modelica.Units.SI.SpecificEnthalpy h0;
  input Modelica.Units.SI.Length diameter;
  input Modelica.Units.SI.Length length;
  input Real K_entry;
  input Modelica.Units.SI.Length epsilon;
  input Modelica.Units.SI.Pressure pDown;
  input Real G(unit="kg/(m2.s)");
  input Boolean inletBranch;
  output Boolean valid "Admissible trial with converged critical residual";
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
  Real fD;
  Real q;
  Real lRaw;
  Real lUsed;
  Real Ldev;
  Real dpEntry;
  Real dpFL;
  Real pStart;
  Real pcLo;
  Real pcHi;
  Real pcA;
  Real pcB;
  Real pcM;
  Real rA;
  Real rB;
  Real rM;
  Real xA;
  Real xB;
  Real xM;
  Real vlA;
  Real vgA;
  Real vlB;
  Real vgB;
  Real vlM;
  Real vgM;
  Real phiA;
  Real phiB;
  Real phiM;
  Boolean okA;
  Boolean okB;
  Boolean okM;
  Boolean bracketFound;
  Real half;
  Real distance;
  Real pLocal;
  Real vl;
  Real vg;
  Real sf;
  Real sg;
  Real muL;
  Real muG;
  Real xE;
  Real NH;
  Real tdev;
  Real theta;
  Real Neff;
  Real phiLocal;
  Real xLocal;
  Real phiLo2;
  Real dpFTP;
  Real vlStart;
  Real vgStart;
  Real sfStart;
  Real sgStart;
  Real muLStart;
  Real muGStart;
  Real vmCritical;
algorithm
  info := TrialInfo(0,0,0,0,0,0,0,0,0,0);
  valid := false;
  Pc := pDown;
  pressureResidual := 1e30;
  xCritical := 0;
  criticalResidual := 1e6;
  okM := false;
  if not (G > 0 and diameter > 0 and length > 0 and
      1+K_entry > 0 and epsilon >= 0 and p0 > pDown) then
    return;
  end if;
  (T0,s0,v0,mu0) := inletData(p0,h0);
  Pn := Constants.onsetFactor*Medium.saturationPressure(T0);
  fD := frictionFactor(G*diameter/mu0,epsilon/diameter);
  q := 0.5*G*G*v0;
  lRaw := diameter/fD*(2*(p0-Pn)/(G*G*v0)-(1+K_entry));
  if inletBranch then
    if not (lRaw <= 0) then
      return;
    end if;
    lUsed := 0;
  else
    if not (lRaw > 0 and lRaw < length) then
      return;
    end if;
    lUsed := lRaw;
  end if;
  Ldev := length-lUsed;
  dpEntry := (1+K_entry)*q;
  dpFL := fD*lUsed/diameter*q;
  pStart := p0-dpEntry-dpFL;
  pcLo := max(pDown*1.000001,701);
  pcHi := min(min(p0*0.999999,Pn*0.999999),pStart*0.999999);
  if not (pcLo < pcHi and pStart < Constants.pMax) then
    return;
  end if;
  (vlStart,vgStart,sfStart,sgStart,muLStart,muGStart) := saturationData(pStart,false);
  tdev := Ldev/(vlStart*G);
  // Keep the original pressure grid and first critical-pressure bracket.
  bracketFound := false;
  pcA := pcLo;
  (okA,rA,xA,vlA,vgA,phiA) := criticalTerms(s0,v0,G,pcA,diameter,Ldev,T0,pStart,tdev);
  for i in 2:18 loop
    pcB := exp(log(pcLo)+(i-1)*(log(pcHi)-log(pcLo))/17);
    (okB,rB,xB,vlB,vgB,phiB) := criticalTerms(s0,v0,G,pcB,diameter,Ldev,T0,pStart,tdev);
    if not bracketFound and okA and okB and rA*rB <= 0 then
      bracketFound := true;
      for iteration in 1:48 loop
        // Bracketed interpolation, with bisection as a safeguard.
        pcM := if mod(iteration,4) == 0 or rB == rA then 0.5*(pcA+pcB)
          else pcA-rA*(pcB-pcA)/(rB-rA);
        (okM,rM,xM,vlM,vgM,phiM) := criticalTerms(s0,v0,G,pcM,diameter,Ldev,T0,pStart,tdev);
        if okM then
          if abs(rM) <= 1e-9 then
            pcA := pcM;
            pcB := pcM;
            break;
          end if;
          if rA*rM <= 0 then
            pcB := pcM;
            rB := rM;
          else
            pcA := pcM;
            rA := rM;
          end if;
        else
          return;
        end if;
      end for;
      Pc := 0.5*(pcA+pcB);
      (okM,criticalResidual,xCritical,vlM,vgM,phiM,theta,Neff) := criticalTerms(s0,v0,G,Pc,diameter,Ldev,T0,pStart,tdev);
      break;
    end if;
    if not bracketFound then
      pcA := pcB;
      rA := rB;
      okA := okB;
    end if;
  end for;
  if not (bracketFound and okM and abs(criticalResidual) <= Constants.residualTolerance
      and Pc > pDown and Pc < pStart and xCritical >= 0 and xCritical < 1) then
    return;
  end if;
  half := 0.5*Ldev;
  dpFTP := 0;
  for j in 1:Constants.nGauss loop
    distance := half*(Constants.gaussX[j]+1);
    pLocal := pStart+(Pc-pStart)*distance/Ldev;
    (vl,vg,sf,sg,muL,muG) := saturationData(pLocal);
    xE := (s0-sf)/(sg-sf);
    if xE <= 0 then
      xLocal := 0;
    else
      NH := if xE < 0.05 then 20*xE else 1;
      // The exit and all axial points share this trial's Pm and Theta_BP.
      phiLocal := 1-exp(-(distance/Ldev)*tdev/theta);
      xLocal := phiLocal*NH*xE*(1-exp(-Constants.B_Henry*distance/diameter));
    end if;
    if not (xLocal >= 0 and xLocal < 1) then
      return;
    end if;
    phiLo2 := (1+xLocal*(vg/vl-1))*(1+xLocal*(muL/muG-1))^(-0.25);
    fD := frictionFactor(G*diameter/muL,epsilon/diameter);
    dpFTP := dpFTP+half*Constants.gaussW[j]*phiLo2*fD*G*G*vl/(2*diameter);
  end for;
  vmCritical := (1-xCritical)*vlM+xCritical*vgM;
  pressureResidual := p0-Pc-(dpEntry+dpFL+dpFTP+G*G*(vmCritical-vlStart));
  info := TrialInfo(pStart,0.5*(pStart+Pc),Ldev,tdev,theta,phiM,
    xCritical,Neff,criticalResidual,pressureResidual/p0);
  valid := abs(pressureResidual) < Modelica.Constants.inf and
    (inletBranch or abs(pStart-Pn) <= max(2,5e-6*p0));
end evaluateAtMassFlux;
