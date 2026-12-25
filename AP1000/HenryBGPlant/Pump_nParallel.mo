within HenryBGPlant;
// Project-specific adaptation for HenryBGPlant. See THIRD_PARTY.md.
model Pump_nParallel
   replaceable package Medium =
    Modelica.Media.Interfaces.PartialMedium "介质模型"
    annotation(choicesAllMatching = true);

  parameter Boolean use_input = false
    "是否使用外部连接器输入来动态控制质量流量"
    annotation(choices(checkBox = true));

  parameter SI.MassFlowRate m_flow_single_nominal = 0
    "单台泵的额定质量流量（固定值）"
    annotation(Dialog(enable = not use_input));

  parameter Real nParallel = 1
    "并联运行的泵台数（总流量 = 单泵流量 × nParallel）"
    annotation(Dialog);

  parameter Boolean allowFlowReversal = true
    "= true 允许流体反向流动, false 则强制只能按设计方向单向流动"
    annotation(Dialog(tab = "Advanced"));

  // ---------------------------------------------------------------
  // 变量声明
  // ---------------------------------------------------------------
  SI.MassFlowRate m_flow_single  "单台泵的质量流量";
  SI.MassFlowRate m_flow_total   "并联泵组的总质量流量";

  Modelica.Fluid.Interfaces.FluidPort port_a(
    redeclare package Medium = Medium,
    m_flow(min = if allowFlowReversal then -Modelica.Constants.inf else 0))
    annotation(Placement(transformation(extent = {{-110,-10},{-90,10}})));

  Modelica.Fluid.Interfaces.FluidPort port_b(
    redeclare package Medium = Medium,
    m_flow(max = if allowFlowReversal then +Modelica.Constants.inf else 0))
    annotation(Placement(transformation(extent = {{90,-10},{110,10}})));

  Modelica.Blocks.Interfaces.RealInput in_m_flow = m_flow_internal
    if use_input
    "外部输入：单台泵的质量流量信号"
    annotation(Placement(
      transformation(
        origin  = {0,80},
        extent  = {{-20,-20},{20,20}},
        rotation = 270),
      iconTransformation(
        extent  = {{-13,-13},{13,13}},
        rotation = 270,
        origin  = {0,73})));

protected
  SI.MassFlowRate m_flow_internal "内部单泵流量（对应固定值或外部信号）";

equation
  // ---------------------------------------------------------------
  // 1. 确定单台泵的流量
  //    use_input = false → 固定参数 m_flow_single_nominal
  //    use_input = true  → 由外部信号 in_m_flow 驱动
  // ---------------------------------------------------------------
  if not use_input then
    m_flow_internal = m_flow_single_nominal;
  end if;

  m_flow_single = m_flow_internal;          // 单台泵流量
  m_flow_total  = m_flow_single * nParallel; // 并联总流量

  // ---------------------------------------------------------------
  // 2. 端口质量守恒（按总流量）
  //    port_a.m_flow > 0 → 流体从 a 流入组件（泵入口）
  //    port_b.m_flow < 0 → 流体从 b 流出组件（泵出口）
  // ---------------------------------------------------------------
  port_a.m_flow + port_b.m_flow = 0;   // 总质量守恒
  port_a.m_flow = m_flow_total;        // a 口承载全部并联总流量

  // ---------------------------------------------------------------
  // 3. 能量与组分守恒（理想传递，忽略泵做功引起的焓升）
  //    每台并联泵承受 1/nParallel 的流量，但焓值、组分是相同的，
  //    因此并联不影响 h / Xi / C 的方程形式。
  // ---------------------------------------------------------------
  port_a.h_outflow  = inStream(port_b.h_outflow);
  port_b.h_outflow  = inStream(port_a.h_outflow);

  port_a.Xi_outflow = inStream(port_b.Xi_outflow);
  port_b.Xi_outflow = inStream(port_a.Xi_outflow);

  port_a.C_outflow  = inStream(port_b.C_outflow);
  port_b.C_outflow  = inStream(port_a.C_outflow);

  annotation (
    defaultComponentName = "pump",
    Icon(graphics={
      Rectangle(
        extent =          {{-80,30},{-40,-30}},
        lineColor =       {0,0,0},
        fillColor =       {0,127,255},
        fillPattern =     FillPattern.HorizontalCylinder),
      Rectangle(
        extent =          {{-2,60},{80,0}},
        lineColor =       {0,0,0},
        fillColor =       {0,127,255},
        fillPattern =     FillPattern.HorizontalCylinder),
      Ellipse(
        extent =          {{60,60},{-60,-60}},
        lineColor =       {0,0,0},
        fillColor =       {0,128,255},
        fillPattern =     FillPattern.Sphere),
      Polygon(
        points =          {{-20,20},{-20,-22},{30,0},{-20,20}},
        lineColor =       {0,0,0},
        pattern =         LinePattern.None,
        fillPattern =     FillPattern.HorizontalCylinder,
        fillColor =       {255,255,255}),
      Text(
        extent =          {{-22,18},{28,-14}},
        textString =      "m_flow",
        lineColor =       {0,0,0})}),
    Documentation(info = "<html>
<p>
该组件为<b>理想质量流量源（并联泵组）</b>，可通过参数
<code>nParallel</code> 设置并联台数。
</p>

<h4>流量关系</h4>
<ul>
  <li><code>m_flow_nominal</code>（或外部信号 <code>in_m_flow</code>）
      代表<b>单台泵</b>的质量流量。</li>
  <li>系统端口处的<b>总流量</b> =
      单台泵流量 × <code>nParallel</code>。</li>
  <li>每台泵入口实际承受的流量 =
      总流量 / <code>nParallel</code>，
      与 <code>m_flow_nominal</code> 一致。</li>
</ul>

<h4>建模选项</h4>
<ul>
  <li><code>use_input = false</code>：流量固定为 <code>m_flow_nominal</code>。</li>
  <li><code>use_input = true</code>：通过顶部信号引脚 <code>in_m_flow</code>
      动态给定单台泵流量。</li>
</ul>

<h4>注意</h4>
<p>
本组件忽略泵做功引起的焓升，出口焓值 = 入口焓值。
若需精确计算压头对温度的影响，请使用完整泵模型。
</p>
</html>"),    Icon(coordinateSystem(preserveAspectRatio=false)), Diagram(
        coordinateSystem(preserveAspectRatio=false)));
end Pump_nParallel;
