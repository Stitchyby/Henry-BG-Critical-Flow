within HenryBGPlant;
package H1970_TimeResponse_Formula "Henry-1970 BP-E1 product with 1/e residual superheat"
  extends Modelica.Icons.Package;
  package Medium = Modelica.Media.Water.StandardWater;
  annotation (Documentation(info="<html>
<p>Direct Modelica implementation of frozen BP-E1 (efold.py, BP_product).
The upstream enthalpy fixes T0. Onset uses 0.95 Psat(T0). At each trial
(G,Pc), saturated liquid at the actual flashing start supplies rho_n.
The properties at Pm=(Pstart+Pc)/2 determine Theta_BP in seconds.</p>
<p>Phi=1-exp(-rho_n Ldev/(G Theta_BP)), xc=FL NH Phi xE, Neff=NH Phi.
All 24 Gauss points share that trial's Theta_BP and use their own development
distance. IF97 regions 1 and 2 are evaluated directly up to 16.5 MPa.</p>
<p>Internal roots take priority over inlet roots. Both residuals must be
within 2e-6. Regime 2 is the separate liquid outlet fallback.
BP diagnostics are meaningful only for regimes 1 and 3.</p>
</html>"));
end H1970_TimeResponse_Formula;
