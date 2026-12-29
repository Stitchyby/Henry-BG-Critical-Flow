within HenryBGPlant.H1970_TimeResponse_MLP_B1;
function predict "Predict critical mass flux and pressure with the Henry-BG surrogate"
  import Modelica.Units.SI;

  input SI.Pressure P0 "Upstream absolute pressure";
  input SI.SpecificEnthalpy h0 "Upstream specific enthalpy";
  input SI.Length D "Hydraulic/break diameter";
  input SI.Length L "Hydraulic path length";
  input Real K_entry(min=0) "Explicit entrance/local loss coefficient";
  input SI.Length epsilon(min=0) "Absolute roughness";
  input SI.Pressure pDown = 101325;
  input Boolean enabled = true;

  output Real Gc(unit="kg/(m2.s)") "Predicted critical mass flux";
  output SI.Pressure Pc "Predicted critical pressure";
  output Real insideTrainingBox(min=0, max=1)
    "1 only inside the axis-aligned feature bounds of the training split";

protected
  Real u[Data.nInput] "Engineering features in the training order";
  Real z[Data.nInput] "Standardized features";
  Real hidden1[Data.nHidden1];
  Real hidden2[Data.nHidden2];
  Real scaledOutput[Data.nOutput];
  Real transformedOutput[Data.nOutput];
  Real accumulator;
  Real boundedLogit;

algorithm
   if not enabled then
    Gc := 0;
    Pc := pDown;
    insideTrainingBox := 0;
    return;
  end if;
  assert(P0 > 0, "Henry-BG surrogate requires P0 > 0 Pa");
  assert(D > 0, "Henry-BG surrogate requires D > 0 m");
  assert(L >= 0, "Henry-BG surrogate requires L >= 0 m");
  assert(K_entry >= 0, "Henry-BG surrogate requires K_entry >= 0");
  assert(epsilon >= 0, "Henry-BG surrogate requires epsilon >= 0 m");

  u := {P0, h0, D, L, K_entry, epsilon};
  insideTrainingBox := 1;
  for i in 1:Data.nInput loop
    z[i] := (u[i] - Data.inputMean[i])/Data.inputScale[i];
    if u[i] < Data.inputMinimum[i] or u[i] > Data.inputMaximum[i] then
      insideTrainingBox := 0;
    end if;
  end for;

  for j in 1:Data.nHidden1 loop
    accumulator := Data.b1[j];
    for i in 1:Data.nInput loop
      accumulator := accumulator + Data.W1[j,i]*z[i];
    end for;
    hidden1[j] := tanh(accumulator);
  end for;

  for j in 1:Data.nHidden2 loop
    accumulator := Data.b2[j];
    for i in 1:Data.nHidden1 loop
      accumulator := accumulator + Data.W2[j,i]*hidden1[i];
    end for;
    hidden2[j] := tanh(accumulator);
  end for;

  for k in 1:Data.nOutput loop
    accumulator := Data.b3[k];
    for j in 1:Data.nHidden2 loop
      accumulator := accumulator + Data.W3[k,j]*hidden2[j];
    end for;
    scaledOutput[k] := accumulator;
    transformedOutput[k] := scaledOutput[k]*Data.targetScale[k] + Data.targetMean[k];
  end for;

  // Match the Python inverse transforms while protecting exp from overflow.
  Gc := noEvent(exp(min(20, max(-20, transformedOutput[1]))));
  boundedLogit := noEvent(min(50, max(-50, transformedOutput[2])));
  Pc := noEvent(P0/(1 + exp(-boundedLogit)));

  annotation (Inline=false, smoothOrder=1, Documentation(info="<html>
<p>Inputs are converted to [P0,h0,D,L,K,epsilon], standardized, evaluated by
a 6-64-64-2 tanh network, and inverse-transformed to Gc and Pc.</p>
<p><code>insideTrainingBox</code> is a domain diagnostic, not a guarantee of accuracy.</p>
</html>"));
end predict;
