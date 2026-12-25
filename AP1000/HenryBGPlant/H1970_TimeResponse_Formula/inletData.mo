within HenryBGPlant.H1970_TimeResponse_Formula;
function inletData "Refine the IF97 backward temperature against the specified liquid enthalpy"
  import IF97 = Modelica.Media.Water.IF97_Utilities;
  input Real p;
  input Real h;
  output Real T;
  output Real s;
  output Real v;
  output Real mu;
protected
  Modelica.Media.Common.IF97BaseTwoPhase state;
  Modelica.Media.Common.IF97BaseTwoPhase sat;
algorithm
  sat := IF97.waterBaseProp_pT(p,Medium.saturationTemperature(p),1);
  if abs(h-sat.h) <= 1e-4 then
    // At zero subcooling the input is the saturated liquid, including
    // when rounding in a backward p,h correlation would select region 4.
    state := sat;
  elseif h < sat.h then
    state := IF97.waterBaseProp_ph(p,h,1,1);
    for i in 1:4 loop
      state := IF97.waterBaseProp_pT(p,state.T+(h-state.h)/state.cp,1);
      if abs(state.h-h) < 1e-6 then
        break;
      end if;
    end for;
  else
    // Preserve StandardWater handling outside the liquid-input domain.
    state := IF97.waterBaseProp_ph(p,h);
  end if;
  T := state.T;
  s := state.s;
  v := 1/state.rho;
  mu := waterViscosity(state.rho,T);
end inletData;
