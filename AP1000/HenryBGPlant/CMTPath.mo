within HenryBGPlant;
  model CMTPath
    "解析合并并联隔离阀、公共注入管阻和CV016/CV017的两端口无状态关系"
    extends TRANSFORM.Fluid.Interfaces.Records.Medium_fluid;

    parameter SI.PressureDifference dp_isolation_nominal(
      min=Modelica.Constants.small)
      "每只全开隔离阀的名义压降";
    parameter SI.MassFlowRate m_flow_isolation_nominal(min=0)
      "每只并联隔离阀的名义流量";
    parameter SI.PressureDifference dp_isolation_regularization=100
      "隔离阀平方根关系的零压差正则化压力";
    parameter Real V014_leakageOpening(
      min=Modelica.Constants.small, max=1)=1e-6;
    parameter Boolean V014_fault_stuckClosed=false;
    parameter Boolean V014_fault_stuckOpen=false;
    parameter Real V014_fault_maxOpening(min=0, max=1)=1;
    parameter Real V014_fault_flowAreaFraction(min=0, max=1)=1;
    parameter Real V015_leakageOpening(
      min=Modelica.Constants.small, max=1)=1e-6;
    parameter Boolean V015_fault_stuckClosed=false;
    parameter Boolean V015_fault_stuckOpen=false;
    parameter Real V015_fault_maxOpening(min=0, max=1)=1;
    parameter Real V015_fault_flowAreaFraction(min=0, max=1)=1;
    parameter Units.HydraulicResistance R_injection
      "公共注入管阻";
    parameter Units.HydraulicResistance R_CV016
      "CV016正向线性阻力";
    parameter Units.HydraulicResistance R_CV017
      "CV017正向线性阻力";
    parameter Real downstreamResistanceMultiplier(min=1)=1
      "F3：CMT隔离阀下游等效注入路径总阻力倍率";
    parameter Boolean CV016_fault_stuckClosed=false;
    parameter Boolean CV016_fault_stuckOpen=false
      "保留独立卡开故障接口；当前上游隔离阀仍阻止整条支路反流";
    parameter Real CV016_fault_flowAreaFraction(min=0, max=1)=1;
    parameter Boolean CV017_fault_stuckClosed=false;
    parameter Boolean CV017_fault_stuckOpen=false
      "保留独立卡开故障接口；当前上游隔离阀仍阻止整条支路反流";
    parameter Real CV017_fault_flowAreaFraction(min=0, max=1)=1;

    Modelica.Blocks.Interfaces.RealInput opening(min=0, max=1)
      "保护系统给出的公共正常开度指令"
      annotation (Placement(transformation(
        extent={{-20,-20},{20,20}}, rotation=270, origin={0,100})));
    TRANSFORM.Fluid.Interfaces.FluidPort_Flow port_a(
      redeclare package Medium = Medium)
      "CMT底部侧"
      annotation (Placement(transformation(extent={{-110,-10},{-90,10}})));
    TRANSFORM.Fluid.Interfaces.FluidPort_Flow port_b(
      redeclare package Medium = Medium)
      "DVI侧"
      annotation (Placement(transformation(extent={{90,-10},{110,10}})));

    SI.PressureDifference dp=port_a.p - port_b.p;
    SI.PressureDifference dp_forward=noEvent(max(0, dp));
    SI.MassFlowRate m_flow=port_a.m_flow
      "正值表示CMT向DVI注入";
    Real V014_opening_effective(min=0, max=1);
    Real V015_opening_effective(min=0, max=1);
    Real V014_hydraulicOpening(
      min=Modelica.Constants.small, max=1);
    Real V015_hydraulicOpening(
      min=Modelica.Constants.small, max=1);
    Real isolationDenominator;
    Real isolationFlowGain
      "并联隔离阀总流量相对于sqrt(dp)的增益";
    Real quadraticCoefficient(unit="Pa.s2/kg2")
      "解析总压降关系中的m_flow平方项系数";
    Units.HydraulicResistance linearCoefficient
      "解析总压降关系中的m_flow一次项系数";
    Units.HydraulicResistance R_check_total
      "两只止回阀按各自故障面积折算后的串联阻力";
    Units.HydraulicResistance R_downstream_base
      "正常状态下隔离阀下游注入路径总阻力";
    Units.HydraulicResistance R_downstream_effective
      "F3作用后的隔离阀下游等效总阻力";
    Boolean pathBlocked
      "任一止回阀卡关或完全堵塞时为true";

  equation
    V014_opening_effective =
      if V014_fault_stuckClosed then 0
      else if V014_fault_stuckOpen then 1
      else noEvent(min(V014_fault_maxOpening, max(0, opening)));
    V015_opening_effective =
      if V015_fault_stuckClosed then 0
      else if V015_fault_stuckOpen then 1
      else noEvent(min(V015_fault_maxOpening, max(0, opening)));
    V014_hydraulicOpening=noEvent(min(
      1,
      V014_leakageOpening +
        V014_fault_flowAreaFraction*V014_opening_effective));
    V015_hydraulicOpening=noEvent(min(
      1,
      V015_leakageOpening +
        V015_fault_flowAreaFraction*V015_opening_effective));

    isolationDenominator=
      sqrt(dp_isolation_nominal + dp_isolation_regularization) -
      sqrt(dp_isolation_regularization);
    isolationFlowGain=m_flow_isolation_nominal*
      (V014_hydraulicOpening + V015_hydraulicOpening)/
      isolationDenominator;
    quadraticCoefficient=1/(isolationFlowGain*isolationFlowGain);
    pathBlocked=CV016_fault_stuckClosed or CV017_fault_stuckClosed or
      CV016_fault_flowAreaFraction <= Modelica.Constants.small or
      CV017_fault_flowAreaFraction <= Modelica.Constants.small;
    R_check_total=
      R_CV016/max(Modelica.Constants.small, CV016_fault_flowAreaFraction) +
      R_CV017/max(Modelica.Constants.small, CV017_fault_flowAreaFraction);
    R_downstream_base=R_injection + R_check_total;
    R_downstream_effective=downstreamResistanceMultiplier*R_downstream_base;
    linearCoefficient=R_downstream_effective +
      2*sqrt(dp_isolation_regularization)/isolationFlowGain;

    // dp = quadraticCoefficient*m_flow^2 + linearCoefficient*m_flow.
    // 使用稳定的正根解析式，完全消去隔离阀、管阻和两只止回阀之间的压力。
    m_flow=noEvent(
      if pathBlocked or dp_forward <= 0 then 0
      else 2*dp_forward/
        (linearCoefficient + sqrt(
          linearCoefficient*linearCoefficient +
          4*quadraticCoefficient*dp_forward)));
    port_a.m_flow + port_b.m_flow = 0;

    port_a.h_outflow=inStream(port_b.h_outflow);
    port_b.h_outflow=inStream(port_a.h_outflow);
    port_a.Xi_outflow=inStream(port_b.Xi_outflow);
    port_b.Xi_outflow=inStream(port_a.Xi_outflow);
    port_a.C_outflow=inStream(port_b.C_outflow);
    port_b.C_outflow=inStream(port_a.C_outflow);

    annotation (defaultComponentName="CMT_OUT_Equivalent",
      Icon(coordinateSystem(preserveAspectRatio=false), graphics={
        Line(points={{-100,0},{100,0}}, color={0,127,255}),
        Line(points={{-86,0},{-70,34},{-42,34}}, color={0,127,255}),
        Line(points={{-86,0},{-70,-34},{-42,-34}}, color={0,127,255}),
        Line(points={{-42,34},{-26,0}}, color={0,127,255}),
        Line(points={{-42,-34},{-26,0}}, color={0,127,255}),
        Ellipse(
          extent={{-74,44},{-38,24}},
          lineColor={0,0,0},
          fillColor={255,255,255},
          fillPattern=FillPattern.Solid),
        Ellipse(
          extent={{-74,-24},{-38,-44}},
          lineColor={0,0,0},
          fillColor={255,255,255},
          fillPattern=FillPattern.Solid),
        Rectangle(
          extent={{-18,20},{10,-20}},
          lineColor={0,127,255},
          fillColor={255,255,255},
          fillPattern=FillPattern.Solid),
        Polygon(
          points={{20,24},{48,0},{20,-24},{20,24}},
          lineColor={0,0,0},
          fillColor={0,0,0},
          fillPattern=FillPattern.Solid),
        Line(points={{50,26},{50,-26}}, color={0,0,0}),
        Polygon(
          points={{60,24},{88,0},{60,-24},{60,24}},
          lineColor={0,0,0},
          fillColor={0,0,0},
          fillPattern=FillPattern.Solid),
        Line(points={{90,26},{90,-26}}, color={0,0,0}),
        Text(
          extent={{-22,18},{14,-18}},
          textColor={0,0,255},
          textString="R")}),
      Documentation(info="<html>
<p>该元件在一个两端口无状态方程中保留原两只并联隔离阀、公共注入管阻、
CV016和CV017的正向水力特性。并联隔离阀平方根关系先解析反解为压降，
再与三个线性串联压降相加，最终用二次方程稳定正根直接计算总流量。</p>
<p>顶层不再实例化V014、V015、独立注入管阻、CV016和CV017。它们的名义
水力参数和独立故障参数直接作为本等效件参数保留，例如
V014_fault_stuckClosed、CV016_fault_flowAreaFraction和R_injection。
图标仍显示两只并联隔离阀、公共管阻和两只串联止回阀的原物理含义。</p>
</html>"));
  end CMTPath;
