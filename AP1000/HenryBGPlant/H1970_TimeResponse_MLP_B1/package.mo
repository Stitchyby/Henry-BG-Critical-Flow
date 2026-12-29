within HenryBGPlant;
package H1970_TimeResponse_MLP_B1 "Henry-BG critical-flow surrogate"
  extends Modelica.Icons.Package;
  annotation (Documentation(info="<html>
<p>Modelica implementation of the Henry-BG neural network selected at epoch 994.</p>
<p>The 12,000 Henry-BG labels use the product response and the 1/e remaining
superheat criterion. The network has two 64-unit tanh hidden layers.</p>
<p>Inputs are P0, h0, D, L, K_entry and epsilon in SI units.
The outputs are Gc and Pc. The training backpressure is 101325 Pa.</p>
<p>The fluid-port component applies opening, area, Cd and mass-flow offset
separately. Monitor inputClamped and unsupportedSubcritical during transients.</p>
</html>"));
end H1970_TimeResponse_MLP_B1;
