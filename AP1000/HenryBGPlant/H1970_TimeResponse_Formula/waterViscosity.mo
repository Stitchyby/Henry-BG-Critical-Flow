within HenryBGPlant.H1970_TimeResponse_Formula;
function waterViscosity "IAPWS 2008 industrial viscosity, SI"
  input Real rho;
  input Real T;
  output Real mu;
protected
  Real r;
  Real a;
  Real b;
  Real H;
algorithm
  r := 647.096/T;
  a := r-1;
  b := rho/322-1;
  H := (0.520094 + b*(0.222531 + b*(-0.281378 + b*(0.161913 + b*(-0.0325372)))))
    + a*((0.0850895 + b*(0.999115 + b*(-0.906851 + b*(0.257399))))
    + a*((-1.08374 + b*(1.88797 + b*(-0.772479)))
    + a*((-0.289555 + b*(1.26613 + b*(-0.489837 + b*(0 + b*(0.0698452 + b*(0 + b*(-0.00435673)))))))
    + a*((0 + b*(0 + b*(-0.25704 + b*(0 + b*(0 + b*(0.00872102))))))
    + a*((0 + b*(0.120573 + b*(0 + b*(0 + b*(0 + b*(0 + b*(-0.000593264))))))))))));
  mu := 1e-4*exp(rho/322*H)/(sqrt(r)*(1.67752 + r*(2.20462 + r*(0.6366564 + r*(-0.241605)))));
end waterViscosity;
