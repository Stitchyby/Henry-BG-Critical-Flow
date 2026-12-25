within HenryBGPlant;
// Project-specific adaptation for HenryBGPlant. See THIRD_PARTY.md.
// Based on TRANSFORM pressure loss equations. Copyright 2017, UT-Battelle, LLC.
// Modified property evaluation and namespace. Apache-2.0.
model TwoPhase_Developed_2Region_NumStable_Fast
  "Two-phase-capable numerically stable pressure loss with lean property evaluation"
  import TRANSFORM;
  extends TRANSFORM.Fluid.ClosureRelations.PressureLoss.Models.DistributedPipe_1D.PartialMomentumBalance(
    redeclare replaceable package Medium =
        Modelica.Media.Water.StandardWater constrainedby
      Modelica.Media.Interfaces.PartialTwoPhaseMedium);

  TRANSFORM.Fluid.ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_MSLDetailed.dp_IN_con[
    nFM] IN_con(
    length=dlengths,
    diameter_a=dimensions[1:nFM],
    diameter_b=dimensions[2:nFM + 1],
    crossArea_a=crossAreas[1:nFM],
    crossArea_b=crossAreas[2:nFM + 1],
    roughness_a=roughnesses[1:nFM],
    roughness_b=roughnesses[2:nFM + 1],
    each Re_turbulent=Re_turb);

  TRANSFORM.Fluid.ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_MSLDetailed.dp_IN_var[
    nFM] IN_var(
    rho_a=ds_a,
    rho_b=ds_b,
    mu_a=mus_a,
    mu_b=mus_b);

  parameter SI.AbsolutePressure dp_nominal(start=1, fixed=false)
    "Nominal pressure loss";
  parameter SI.MassFlowRate m_flow_nominal=1e2*m_flow_small
    "Nominal mass flow rate";
  parameter Boolean use_d_nominal=false
    "Use constant nominal density instead of evaluating the medium";
  parameter SI.Density d_nominal=Medium.density_phX(
      Medium.p_default,
      Medium.h_default,
      Medium.X_default);
  parameter Boolean use_mu_nominal=false
    "Use constant nominal viscosity instead of evaluating the medium";
  parameter SI.DynamicViscosity mu_nominal=Medium.dynamicViscosity(
      Medium.setState_phX(
      Medium.p_default,
      Medium.h_default,
      Medium.X_default));
  parameter Boolean continuousFlowReversal=if use_d_nominal and use_mu_nominal
       then true else false;

  SI.DynamicViscosity mus[nFM];
  SI.DynamicViscosity mus_a[nFM]=if use_mu_nominal then fill(mu_nominal, nFM)
       else {Medium.dynamicViscosity(states[i]) for i in 1:nFM};
  SI.DynamicViscosity mus_b[nFM]=if use_mu_nominal then fill(mu_nominal, nFM)
       else {Medium.dynamicViscosity(states[i + 1]) for i in 1:nFM};
  SI.Density ds[nFM];
  SI.Density ds_a[nFM]=if use_d_nominal then fill(d_nominal, nFM)
       else {Medium.density(states[i]) for i in 1:nFM};
  SI.Density ds_b[nFM]=if use_d_nominal then fill(d_nominal, nFM)
       else {Medium.density(states[i + 1]) for i in 1:nFM};

protected
  TRANSFORM.Fluid.ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_MSLDetailed.dp_IN_var
    IN_var_nominal(
    rho_a=d_nominal,
    rho_b=d_nominal,
    mu_a=mu_nominal,
    mu_b=mu_nominal);
  SI.AbsolutePressure dp_fric_nominal=sum(
      TRANSFORM.Fluid.ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_MSLDetailed.dp_DP(
      IN_con,
      IN_var_nominal,
      m_flow_nominal,
      m_flow_small));

initial equation
  dp_nominal = dp_fric_nominal + g_n*sum(dheights)*d_nominal;

equation
  for i in 1:nFM loop
    Res[i] = 0.5*(dimensions[i] + dimensions[i + 1])*abs(m_flows[i])/
      (0.25*(crossAreas[i] + crossAreas[i + 1])*
      (mus_a[i] + mus_b[i]));
    ds[i] = TRANSFORM.Math.spliceTanh(
      ds_a[i],
      ds_b[i],
      m_flows[i],
      m_flow_small);
    mus[i] = TRANSFORM.Math.spliceTanh(
      mus_a[i],
      mus_b[i],
      m_flows[i],
      m_flow_small);
  end for;

  if continuousFlowReversal then
    if from_dp then
      m_flows = homotopy(
        actual=
          TRANSFORM.Fluid.ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_MSLDetailed.dp_MFLOW(
          IN_con,
          IN_var,
          dps_fg - {g_n*dheights[i]*ds_a[i] for i in 1:nFM},
          dp_small/nFM),
        simplified=m_flow_nominal/dp_nominal*
          (dps_fg - g_n*dheights*d_nominal));
    else
      dps_fg = homotopy(
        actual=
          TRANSFORM.Fluid.ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_MSLDetailed.dp_DP(
          IN_con,
          IN_var,
          m_flows,
          m_flow_small) +
          {g_n*dheights[i]*ds_a[i] for i in 1:nFM},
        simplified=dp_nominal/m_flow_nominal*m_flows +
          g_n*dheights*d_nominal);
    end if;
  else
    if from_dp then
      m_flows = homotopy(
        actual=
          TRANSFORM.Fluid.ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_MSLDetailed.dp_MFLOW_staticHead(
          IN_con,
          IN_var,
          dps_fg,
          dp_small/nFM,
          g_n*dheights),
        simplified=m_flow_nominal/dp_nominal*
          (dps_fg - g_n*dheights*d_nominal));
    else
      dps_fg = homotopy(
        actual=
          TRANSFORM.Fluid.ClosureRelations.PressureLoss.Functions.TubesAndConduits.SinglePhase.LaminarTurbulent_MSLDetailed.dp_DP_staticHead(
          IN_con,
          IN_var,
          m_flows,
          m_flow_small,
          g_n*dheights),
        simplified=dp_nominal/m_flow_nominal*m_flows +
          g_n*dheights*d_nominal);
    end if;
  end if;

  annotation (Documentation(info="<html>
<p>This model preserves the pressure-loss equations of
<code>TwoPhase_Developed_2Region_NumStable</code>, but evaluates only density
and dynamic viscosity from the two-phase medium state. It avoids the repeated
saturation, surface-tension, heat-capacity, and void-fraction calculations in
<code>BaseProperties2Phase</code> when those properties are not used by the
friction correlation.</p>
</html>"));
end TwoPhase_Developed_2Region_NumStable_Fast;
