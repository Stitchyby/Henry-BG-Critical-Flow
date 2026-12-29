within HenryBGPlant.H1970_TimeResponse_Formula;
function liquidConductivity "IAPWS 2011 industrial thermal conductivity for saturated liquid up to 16.5 MPa"
  input Modelica.Media.Common.IF97BaseTwoPhase liq;
  output Real lambda "W/(m.K)";
protected
  Real d;
  Real r;
  Real a;
  Real b;
  Real k0;
  Real k1;
  Real k2;
  Real invRef;
  Real deltaX;
  Real y;
  Real Z;
  Real cvcp;
algorithm
  d := liq.rho/322;
  r := 647.096/liq.T;
  a := r-1;
  b := d-1;
  k0 := 1/(sqrt(r)*(0.002443221 + r*(0.01323095 + r*(0.006770357 + r*(-0.003454586 + r*(0.0004096266))))));
  k1 := exp(d*((1.60397357 + b*(-0.646013523 + b*(0.111443906 + b*(0.102997357 + b*(-0.0504123634 + b*(0.00609859258))))))
    + a*((2.33771842 + b*(-2.78843778 + b*(1.53616167 + b*(-0.463045512 + b*(0.0832827019 + b*(-0.00719201245))))))
    + a*((2.19650529 + b*(-4.54580785 + b*(3.55777244 + b*(-1.40944978 + b*(0.275418278 + b*(-0.0205938816))))))
    + a*((-1.21051378 + b*(1.60812989 + b*(-0.621178141 + b*(0.0716373224))))
    + a*((-2.720337 + b*(4.57586331 + b*(-3.18369245 + b*(1.1168348 + b*(-0.19268305 + b*(0.012913842))))))))))));
  // Industrial reference susceptibility, Eq. 25. Only the two upper
  // density intervals occur on the supported saturated liquid branch.
  assert(d > 1.242236025, "Invalid saturated liquid density for Henry-BG");
  invRef := if d <= 1.863354037 then
    1.55225959906681 + d*(0.464621290821181 + d*(8.93237374861479 + d*(-11.0321960061126 + d*(6.1678099993336 + d*(-0.965458722086812)))))
    else 1.11999926419994 + d*(0.595748562571649 + d*(9.8895256507892 + d*(-10.325505114704 + d*(4.66861294457414 + d*(-0.503243546373828)))));
  // liq.pd is (dp/drho)_T in Pa per kg/m3. cp and cv use J/(kg.K).
  deltaX := max(0,d*(22.064e6/(322*liq.pd)-1.5*r/invRef));
  y := 0.13/0.4*(deltaX/0.06)^(0.63/1.239);
  cvcp := liq.cv/liq.cp;
  Z := if y < 1.2e-7 then 0 else 2/(Modelica.Constants.pi*y)*
    ((1-cvcp)*atan(y)+y*cvcp-(1-exp(-1/(1/y+y^2/(3*d^2)))));
  k2 := 177.8514*d*liq.cp/461.51805/r/waterViscosity(liq.rho,liq.T)*1e-6*Z;
  lambda := 1e-3*(k0*k1+k2);
end liquidConductivity;
