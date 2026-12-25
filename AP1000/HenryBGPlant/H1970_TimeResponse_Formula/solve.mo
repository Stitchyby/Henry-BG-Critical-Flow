within HenryBGPlant.H1970_TimeResponse_Formula;
function solve "First validated internal root, then first inlet root, otherwise original liquid fallback"
  input Modelica.Units.SI.Pressure p0;
  input Modelica.Units.SI.SpecificEnthalpy h0;
  input Modelica.Units.SI.Length diameter;
  input Modelica.Units.SI.Length length;
  input Real K_entry;
  input Modelica.Units.SI.Length epsilon;
  input Modelica.Units.SI.Pressure pDown=101325;
  input Boolean enabled=true
    "Skip the expensive root search when the break is closed or has no pressure drop";
  output Real Gc(unit="kg/(m2.s)");
  output Modelica.Units.SI.Pressure Pc;
  output Real l_n_over_L;
  output Real regime "0 failed, 1 internal flash, 2 original liquid fallback, 3 inlet-truncated flash";
  output Real solverValid "0 failed, 1 valid";
  output TrialInfo info;
protected
  TrialInfo trial;
  Boolean okA;
  Boolean okB;
  Boolean okM;
  Boolean okGrid;
  Real gA;
  Real gB;
  Real gM;
  Real pcA;
  Real pcB;
  Real pcM;
  Real rA;
  Real rB;
  Real rM;
  Real xA;
  Real xB;
  Real xM;
  Real gGrid;
  Real pcGrid;
  Real rGrid;
  Real cA;
  Real cB;
  Real cM;
  Real cGrid;
  Real xGrid;
  Real uA;
  Real uB;
  Real uM;
  Real T0;
  Real s0;
  Real v0;
  Real mu0;
  Real Pn;
  Real pExit;
  Real deltaP;
  Real gLo;
  Real gHi;
  Real fD;
  Real q;
  Real balance;
  Real lRaw;
  Real gBoundary;
  Real logGA;
  Real logGB;
  Real logGM;
  Real logGGrid;
algorithm
  info := TrialInfo(0,0,0,0,0,0,0,0,0,0);
  Gc := 0;
  Pc := pDown;
  l_n_over_L := 1;
  regime := 0;
  solverValid := 0;

  if enabled and p0 > pDown and diameter > 0 and length > 0 and
      1+K_entry > 0 and epsilon >= 0 and p0 <= Constants.pMax and p0 > Constants.pMin then
  uA := Constants.uGrid[1];
  (okA,gA,pcA,rA,xA,cA,trial) := evaluateInternalAtU(
    p0,h0,diameter,length,K_entry,epsilon,pDown,uA);
  if okA and abs(cA) <= Constants.residualTolerance and abs(rA/p0) <= 1e-8 then
    Gc := gA;
    Pc := pcA;
    l_n_over_L := uA;
    info := trial;
    regime := 1;
    solverValid := 1;
    return;
  end if;
  for i in 2:Constants.nU loop
    uB := Constants.uGrid[i];
    (okB,gB,pcB,rB,xB,cB,trial) := evaluateInternalAtU(
      p0,h0,diameter,length,K_entry,epsilon,pDown,uB);
    okGrid := okB;
    gGrid := gB;
    pcGrid := pcB;
    rGrid := rB;
    cGrid := cB;
    xGrid := xB;
    if okB and abs(cB) <= Constants.residualTolerance and abs(rB/p0) <= 1e-8 then
      Gc := gB;
      Pc := pcB;
      l_n_over_L := uB;
      info := trial;
      regime := 1;
      solverValid := 1;
      return;
    end if;
    if okA and okB and rA*rB <= 0 then
      for iteration in 1:42 loop
        uM := 0.5*(uA + uB);
        (okM,gM,pcM,rM,xM,cM,trial) := evaluateInternalAtU(
          p0,h0,diameter,length,K_entry,epsilon,pDown,uM);
        if okM then
          if abs(cM) <= Constants.residualTolerance and abs(rM/p0) <= 1e-8 then
            Gc := gM;
            Pc := pcM;
            l_n_over_L := uM;
            info := trial;
            regime := 1;
            solverValid := 1;
            return;
          end if;
          if rA*rM <= 0 then
            uB := uM;
            gB := gM;
            pcB := pcM;
            rB := rM;
          else
            uA := uM;
            gA := gM;
            pcA := pcM;
            rA := rM;
          end if;
        else
          break;
        end if;
      end for;
      uM := 0.5*(uA + uB);
      (okM,gM,pcM,rM,xM,cM,trial) := evaluateInternalAtU(
        p0,h0,diameter,length,K_entry,epsilon,pDown,uM);
      if okM and abs(cM) <= Constants.residualTolerance and abs(rM/p0) <= 1e-8 then
        Gc := gM;
        Pc := pcM;
        l_n_over_L := uM;
        info := trial;
        regime := 1;
        solverValid := 1;
        return;
      end if;
    end if;
    uA := Constants.uGrid[i];
    okA := okGrid;
    gA := gGrid;
    pcA := pcGrid;
    rA := rGrid;
    cA := cGrid;
    xA := xGrid;
  end for;

  // Branch B is independent of the l_n=0 onset equality. Internal search
  // has finished, so its first validated inlet root can return immediately.
  (T0,s0,v0,mu0) := inletData(p0,h0);
  Pn := Constants.onsetFactor*Medium.saturationPressure(T0);
  if p0 > Pn and p0 > max(pDown*1.000001,701) then
    gBoundary := sqrt(2*(p0-Pn)/(v0*(1+K_entry)));
    gLo := max(100,gBoundary*(1+1e-8));
    gHi := min(2e6,sqrt(2*(p0-max(pDown*1.000001,701))/(v0*(1+K_entry))))*(1-1e-8);
    if gLo < gHi then
      logGA := log(gLo);
      gA := gLo;
      (okA,pcA,rA,xA,cA,trial) := evaluateAtMassFlux(
        p0,h0,diameter,length,K_entry,epsilon,pDown,gA,true);
      if okA and abs(cA) <= Constants.residualTolerance and abs(rA/p0) <= 1e-8 then
        Gc := gA;
        Pc := pcA;
        l_n_over_L := 0;
        info := trial;
        regime := 3;
        solverValid := 1;
        return;
      end if;
      for i in 2:Constants.nGInlet loop
        logGB := log(gLo)+(i-1)*(log(gHi)-log(gLo))/(Constants.nGInlet-1);
        logGGrid := logGB;
        gB := exp(logGB);
        (okB,pcB,rB,xB,cB,trial) := evaluateAtMassFlux(
          p0,h0,diameter,length,K_entry,epsilon,pDown,gB,true);
        okGrid := okB;
        rGrid := rB;
        if okB and abs(cB) <= Constants.residualTolerance and abs(rB/p0) <= 1e-8 then
          Gc := gB;
          Pc := pcB;
          l_n_over_L := 0;
          info := trial;
          regime := 3;
          solverValid := 1;
          return;
        end if;
        // Pc can approach pStart inside the last scan interval. An invalid
        // upper endpoint is a domain boundary, never a signed residual.
        if okA and ((okB and rA*rB <= 0) or (not okB and rA > 0)) then
          for iteration in 1:42 loop
            logGM := 0.5*(logGA+logGB);
            gM := exp(logGM);
            (okM,pcM,rM,xM,cM,trial) := evaluateAtMassFlux(
              p0,h0,diameter,length,K_entry,epsilon,pDown,gM,true);
            if okM then
              if abs(cM) <= Constants.residualTolerance and abs(rM/p0) <= 1e-8 then
                Gc := gM;
                Pc := pcM;
                l_n_over_L := 0;
                info := trial;
                regime := 3;
                solverValid := 1;
                return;
              end if;
              if rA*rM <= 0 then
                logGB := logGM;
                rB := rM;
              else
                logGA := logGM;
                rA := rM;
              end if;
            else
              logGB := logGM;
            end if;
          end for;
        end if;
        logGA := logGGrid;
        okA := okGrid;
        rA := rGrid;
      end for;
    end if;
  end if;

  if solverValid < 0.5 then
    pExit := max(pDown, Pn);
    deltaP := p0 - pExit;
    if deltaP > 0 then
      gLo := 1e-9;
      gHi := sqrt(2*deltaP/(v0*(1 + K_entry)));
      for iteration in 1:60 loop
        gM := 0.5*(gLo + gHi);
        fD := frictionFactor(gM*diameter/mu0, epsilon/diameter);
        q := 0.5*gM*gM*v0;
        balance := q*(1 + K_entry + fD*length/diameter) - deltaP;
        if balance > 0 then
          gHi := gM;
        else
          gLo := gM;
        end if;
      end for;
      gM := 0.5*(gLo + gHi);
      fD := frictionFactor(gM*diameter/mu0, epsilon/diameter);
      lRaw := diameter/fD*(2*(p0 - Pn)/(gM*gM*v0) - (1 + K_entry));
      if lRaw >= length - max(1e-9, 1e-8*length) then
        Gc := gM;
        Pc := pExit;
        l_n_over_L := lRaw/length;
        regime := 2;
        solverValid := 1;
      end if;
    end if;
  end if;
  end if;
end solve;
