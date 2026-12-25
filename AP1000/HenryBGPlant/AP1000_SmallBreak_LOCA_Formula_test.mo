within HenryBGPlant;
package AP1000_SmallBreak_LOCA_Formula_test
  "Light waterreactor based on the Westinhouse 4-Loop PWR"
  extends TRANSFORM.Icons.ExamplesPackage;
  package Examples
    extends TRANSFORM.Icons.ExamplesPackage;
    model AP1000_SBLOCA_Top
      import TRANSFORM;
      extends TRANSFORM.Icons.Example;
      parameter Real downstreamResistanceMultiplier(min=1)=1
        "F3：CMT隔离阀下游注入路径等效总阻力倍率";
      parameter Integer CMT_fault_mode(min=0, max=6)=0
        "0正常；1单组阀退化；2双组阀共因退化；3阀后阻力；4液位测量偏差；5指令延迟；6慢开";
      parameter Real AOV_A_fault_opening(min=0, max=1)=1;
      parameter Real AOV_B_fault_opening(min=0, max=1)=1;
      parameter Real CMT_level_sensor_bias(min=-1, max=1)=0
        "CMT测量液相份额的加性偏差";
      parameter SI.Time extra_CMT_delay(min=0)=0;
      parameter SI.Time CMT_fault_open_time(min=Modelica.Constants.small)=1;
      final parameter Real AOV_A_opening_effective=
        if CMT_fault_mode == 1 or CMT_fault_mode == 2 then
          AOV_A_fault_opening else 1;
      final parameter Real AOV_B_opening_effective=
        if CMT_fault_mode == 2 then AOV_B_fault_opening else 1;
      final parameter Real CMT_level_sensor_bias_effective=
        if CMT_fault_mode == 4 then CMT_level_sensor_bias else 0;
      final parameter SI.Time CMT_delay_effective=15 +
        (if CMT_fault_mode == 5 then extra_CMT_delay else 0);
      final parameter SI.Time CMT_open_time_effective=
        if CMT_fault_mode == 6 then CMT_fault_open_time else 1;
      SI.SpecificEnthalpy Ts_tube[PHS.steamGenerator.geometry.nV] = PHS.steamGenerator.tube.mediums.T;
      SI.SpecificEnthalpy hs_tube[PHS.steamGenerator.geometry.nV] = PHS.steamGenerator.tube.mediums.h;
      SI.SpecificEnthalpy hs_shell[PHS.steamGenerator.geometry.nV] = PHS.steamGenerator.shell.mediums.h;

        HenryBGPlant.AP1000_SmallBreak_LOCA_Formula_test.AP1000_SBLOCA PHS(
          CMT_OUT_Equivalent(
            downstreamResistanceMultiplier=downstreamResistanceMultiplier,
            V014_fault_maxOpening=AOV_A_opening_effective,
            V015_fault_maxOpening=AOV_B_opening_effective),
          CMT_MassFraction(y=noEvent(min(1, max(0,
            PHS.CMT.liquidVolumeFraction + CMT_level_sensor_bias_effective)))),
          redeclare HenryBGPlant.AP1000_SmallBreak_LOCA_Formula_test.CS_SBLOCA_Stage2 CS(
          use_CR_control=true,
          use_SGpump_control=true,
          use_PZRheater_control=false,
          RCP_flow_frac_min=0.15,
          t_break=400,
          CMT_delay_after_S=CMT_delay_effective,
          CMT_open_time=CMT_open_time_effective))
        annotation (Placement(transformation(extent={{-40,-48},{40,32}})));

      // 当前Final模型的CMT故障根因与诊断输出；默认参数不改变基准工况。
      Real CMT_mass_fraction_true(unit="1")=PHS.CMT.liquidVolumeFraction;
      Real CMT_mass_fraction_measured(unit="1")=PHS.CMT_MassFraction.y;
      SI.Length CMT_level_true=PHS.CMT.level;
      SI.Length CMT_level_measured=noEvent(min(PHS.data.length_CMT,
        max(0, PHS.CMT.level +
        CMT_level_sensor_bias_effective*PHS.data.length_CMT)));
      Real CMT_ideal_command(unit="1")=if not PHS.CS.S_signal or
        PHS.CS.time_after_S < 15 then 0 else
        noEvent(min(1, max(0, (PHS.CS.time_after_S - 15)/1)));
      Real CMT_faulted_command(unit="1")=PHS.CS.CMT_INJ_opening_cmd.y;
      Real AOV_A_command(unit="1")=CMT_faulted_command;
      Real AOV_B_command(unit="1")=CMT_faulted_command;
      Real AOV_A_actual_opening(unit="1")=
        PHS.CMT_OUT_Equivalent.V014_opening_effective;
      Real AOV_B_actual_opening(unit="1")=
        PHS.CMT_OUT_Equivalent.V015_opening_effective;
      Real CMT_actual_equivalent_opening(unit="1")=0.5*(
        PHS.CMT_OUT_Equivalent.V014_hydraulicOpening +
        PHS.CMT_OUT_Equivalent.V015_hydraulicOpening);
      SI.MassFlowRate CMT_flow=PHS.CMT_OUT_Equivalent.m_flow;
      SI.Pressure CMT_outlet_pressure=PHS.CMT_OUT_Equivalent.port_a.p;
      SI.Pressure CMT_injection_node_pressure=PHS.CMT_OUT_Equivalent.port_b.p;
      SI.PressureDifference CMT_pressure_difference=PHS.CMT_OUT_Equivalent.dp;
      SI.Pressure PZR_pressure=PHS.pressurizer.drum2Phase.p;
      SI.Pressure hot_leg_pressure=PHS.hotLeg.port_a.p;
      SI.Pressure cold_leg_pressure=PHS.coldlegBroken.port_a.p;
      SI.MassFlowRate core_inlet_flow=PHS.res_coreInlet.port_a.m_flow;
      SI.Temperature core_outlet_temperature=PHS.T_Core_Outlet.T;
      SI.Power core_power=PHS.coreSubchannel.kinetics.Q_total;
      SI.MassFlowRate break_mass_flow_raw=PHS.breakmodel.m_break_raw;
      SI.MassFlowRate break_mass_flow=PHS.breakmodel.port_b.m_flow;
      Boolean S_signal=PHS.CS.S_signal;
      Boolean ADS1_low_level_signal=PHS.CS.ADS1_low_level_signal;
      Boolean ADS1_signal=PHS.CS.ADS1_signal;
      Boolean ADS4_signal=PHS.CS.ADS4_signal;
      Real ADS123_command(unit="1")=PHS.CS.ADS123_relief_opening_cmd.y;
      Real ADS123_actual_opening(unit="1")=PHS.ADS123_Valve.opening_actual;
      SI.MassFlowRate ADS123_mass_flow=PHS.ADS123_Valve.port_a.m_flow;
      Real ADS4_command(unit="1")=PHS.CS.ADS4_opening_cmd.y;
      Real ADS4_actual_opening(unit="1")=PHS.ADS4_Valve.opening_actual;
      SI.MassFlowRate ADS4_mass_flow=PHS.ADS4_Valve.port_a.m_flow;
      Real ACC_remaining_fraction(unit="1")=PHS.ACC.massFraction;
      Boolean ACC_signal=PHS.CS.ACC_signal;
      Real ACC_command(unit="1")=PHS.CS.ACC_opening_cmd.y;
      SI.MassFlowRate ACC_mass_flow=PHS.ACC_Valve.m_flow;
      Real MSIV_command(unit="1")=PHS.CS.MSIV_opening_cmd.y;
      SI.MassFlowRate main_steam_mass_flow=PHS.massFlowRate1.m_flow;
      SI.Time t_MSIV_start=if PHS.CS.trip_low_pressure_signal then
        PHS.CS.t_trip_low_pressure_actual + PHS.CS.MSIV_delay_after_low_PZR
        else 1e99;
      Real IRWST_command(unit="1")=PHS.CS.IRWST_opening_cmd.y;
      Real IRWST_actual_opening(unit="1")=PHS.IRWST_Valve.opening_actual;
      SI.MassFlowRate IRWST_mass_flow=PHS.IRWST_Valve.port_a.m_flow;
      SI.Time t_trip=PHS.CS.t_trip_actual;
      SI.Time t_trip_low_pressure=PHS.CS.t_trip_low_pressure_actual;
      SI.Time t_S=PHS.CS.t_S_actual;
      SI.Time t_CMT_command=if PHS.CS.S_signal then
        PHS.CS.t_S_actual + CMT_delay_effective else 1e99;
      SI.Time t_ADS1_low_level=PHS.CS.t_ADS1_low_level;
      SI.Time t_ADS1=PHS.CS.t_ADS1_actual;
      SI.Time t_ADS2=if PHS.CS.ADS1_signal then PHS.CS.t_ADS1_actual +
        PHS.CS.ADS2_delay_after_ADS1_effective else 1e99;
      SI.Time t_ADS3=if PHS.CS.ADS1_signal then PHS.CS.t_ADS1_actual +
        PHS.CS.ADS2_delay_after_ADS1_effective +
        PHS.CS.ADS3_delay_after_ADS2_effective else 1e99;
      SI.Time t_ADS4=PHS.CS.t_ADS4_actual;
      SI.Time t_ACC=PHS.CS.t_ACC_actual;
      SI.Time t_IRWST_pressure=PHS.CS.t_IRWST_pressure_actual;

      TRANSFORM.Utilities.ErrorAnalysis.UnitTests unitTests(n=2, x={PHS.pressurizer.drum2Phase.p,
            PHS.coreSubchannel.kinetics.Q_total})
        annotation (Placement(transformation(extent={{80,80},{100,100}})));
      Modelica.Fluid.Sources.Boundary_ph steam(
        redeclare package Medium = Modelica.Media.Water.StandardWater,
        use_p_in=false,
        p=PHS.data.p_shellSide,
        h=PHS.data.h_vsat,
        nPorts=1) annotation (Placement(transformation(extent={{69,9},{59,19}})));
      Modelica.Fluid.Sources.Boundary_pT feedwater(
        redeclare package Medium = Modelica.Media.Water.StandardWater,
        use_p_in=false,
        use_T_in=false,
        p=PHS.data.p_shellSide - 1e5,
        T=PHS.data.T_inlet_shell,
        nPorts=1) annotation (Placement(transformation(extent={{69,-23},{59,-13}})));
      //==============================曲线对比==================================
    Modelica.Blocks.Sources.RealExpression p_pzr_MPa(
      y=PHS.p_pressurizer.y/1e6)
      "Dymola pressurizer/RCS pressure, MPa";

    equation
      connect(PHS.port_b, steam.ports[1])
        annotation (Line(points={{32.4,5.33333},{46,5.33333},{46,14},{59,14}},
                                                   color={0,127,255}));
      connect(feedwater.ports[1], PHS.port_a)
        annotation (Line(points={{59,-18},{46,-18},{46,-16},{32,-16}},
                                                     color={0,127,255}));
      annotation (
        Diagram(coordinateSystem(preserveAspectRatio=false, extent={{-100,-100},{
                100,100}})),
        experiment(
          StopTime=720,
          __Dymola_NumberOfIntervals=1000,
          __Dymola_Algorithm="Esdirk45a"),
        __Dymola_experimentSetupOutput);
    end AP1000_SBLOCA_Top;
  end Examples;

  model CS_Default
    extends BaseClasses.Partial_ControlSystem;
    Modelica.Blocks.Sources.Constant ControlRod_Reactivity(k=0)
      annotation (Placement(transformation(extent={{-10,40},{10,60}})));
    Modelica.Blocks.Sources.Constant Q_flow_liquidHeater(k=0)
      annotation (Placement(transformation(extent={{-10,-80},{10,-60}})));
  equation
    connect(actuatorBus.reactivity_ControlRod, ControlRod_Reactivity.y)
      annotation (Line(
        points={{30.1,-99.9},{30.1,-99.9},{30.1,50},{11,50}},
        color={111,216,99},
        pattern=LinePattern.Dash,
        thickness=0.5));
    connect(actuatorBus.Q_flow_liquidHeater, Q_flow_liquidHeater.y)
      annotation (Line(
        points={{30.1,-99.9},{30.1,-70},{11,-70}},
        color={111,216,99},
        pattern=LinePattern.Dash,
        thickness=0.5));
  annotation(defaultComponentName="PHS_CS", Icon(graphics={
          Text(
            extent={{-94,82},{94,74}},
            lineColor={0,0,0},
            lineThickness=1,
            fillColor={255,255,237},
            fillPattern=FillPattern.Solid,
            textString="CS: Basic/Default")}));
  end CS_Default;


  model ED_Default
    extends BaseClasses.Partial_EventDriver;
  annotation(defaultComponentName="PHS_CS", Icon(graphics={
          Text(
            extent={{-94,82},{94,74}},
            lineColor={0,0,0},
            lineThickness=1,
            fillColor={255,255,237},
            fillPattern=FillPattern.Solid,
            textString="ED: Basic/Default")}));
  end ED_Default;

  package Data
    record Data_CMT
      import from_inch =
             TRANSFORM.Units.Conversions.Functions.Distance_m.from_in;
      import from_feet =
             TRANSFORM.Units.Conversions.Functions.Distance_m.from_ft;
      import TRANSFORM.Units.Conversions.Functions.Temperature_K.from_degF;
      import from_feet3 =
             TRANSFORM.Units.Conversions.Functions.Volume_m3.from_ft3;
      import TRANSFORM.Units.Conversions.Functions.Pressure_Pa.from_psi;
      import TRANSFORM.Units.Conversions.Functions.MassFlowRate_kg_s.from_lbm_hr;
       extends BaseClasses.Record_Data;
       parameter SI.Length dimension_hotleg = 0.7874 "Hot leg inner diameter (d1s1)";
       parameter SI.Length dimension_coldleg = 0.559 "Hot leg inner diameter (d1s1)";
       parameter SI.Length length_hotleg = from_feet(50) "Hot leg length";
       parameter SI.Length length_coldleg = from_feet(50) "Cold leg length";
       parameter Real nParallel_hotleg=2
                                        "number of hot leg";
       parameter Real nParallel_coldleg=4
                                         "number of cold leg";
       parameter Real nParallel_coldleg_broken=1
         "Number of cold legs represented by the broken branch";
       parameter Real nParallel_coldleg_intact=nParallel_coldleg -
           nParallel_coldleg_broken
         "Number of cold legs represented by the intact branch";
       parameter SI.Power Q_total_th=3415e6 "DCD Chapter 5";
       parameter SIadd.NonDim Q_frac = 0.974 "Fraction of heat generatated in fuel (d2s1)";
       parameter SI.Pressure p_nominal = from_psi(2250) "15.513Mpa";
       parameter SI.MassFlowRate m_flow_nominal = 15185.6 "hot leg 7592.8kg/s Cold leg 3796.4kg/s";
       parameter Real nParallel_pump=4
                                      "";
       parameter SI.MassFlowRate m_flow_single_nominal = m_flow_nominal/nParallel_pump
                                                                         "";
       parameter SI.MassFlowRate m_flow_coldleg_broken_start=
           m_flow_nominal*nParallel_coldleg_broken/nParallel_coldleg
         "Initial total flow through the single broken cold-leg branch";
       parameter SI.MassFlowRate m_flow_coldleg_intact_start=
           m_flow_nominal*nParallel_coldleg_intact/nParallel_coldleg
         "Initial total flow through the three intact cold legs";
       parameter SI.PressureDifference dp_coldleg_balance_nominal=1
         "Nominal balancing pressure drop retained from the original common cold-leg resistance";
       parameter Real k_coldleg_broken_resistance(min=0)=1
         "Calibration multiplier for the single broken cold-leg branch resistance";
       parameter Real k_coldleg_intact_resistance(min=0)=1
         "Calibration multiplier for the three-intact-cold-leg branch resistance";
       parameter Units.HydraulicResistance R_coldleg_broken=
           k_coldleg_broken_resistance*dp_coldleg_balance_nominal/
           m_flow_coldleg_broken_start
         "Linear resistance of the single broken cold-leg branch";
       parameter Units.HydraulicResistance R_coldleg_intact=
           k_coldleg_intact_resistance*dp_coldleg_balance_nominal/
           m_flow_coldleg_intact_start
         "Linear resistance of the three intact cold legs";
       parameter SI.Temperature T_core_inlet_nominal = from_degF(535) "280.7";
       parameter SI.Temperature T_core_outlet_nominal = from_degF(612.2) "321.1";
       parameter SI.TemperatureDifference T_core_avgRise_nominal = T_core_outlet_nominal - T_core_inlet_nominal "Average rise in vessel77.2 300.9";
       parameter SI.Temperature T_core_avg = 0.5*(T_core_outlet_nominal+T_core_inlet_nominal) "Average temperature of core";
       parameter SI.Length dimension_core = from_feet(11.06) "Equivalent core diameter (d2s1)";
       parameter SI.Length length_fuel = from_inch(168) "Core length between fuel ends 4.2672m";
       parameter SI.Mass m_uranium_1 = 84590 "Fuel weight of uranium (first core) (d2s1)";
       parameter SIadd.NonDim nAssembly = 157 "Number of assemblies - 17x17 (d2s1)";
       parameter String Material_fuel = "Uranium Oxide" "Fuel pellet material";
       parameter String Material_cladding = "Zircaloy-4" "Cladding material";
       parameter SI.Length r_outer_fuelRod = 0.5*from_inch(0.374) "Outside diameter of fuel rod (d3s1)";
       parameter SI.Length th_clad_fuelRod = from_inch(0.0225) "Cladding thickness of fuel rod (d3s1)";
       parameter SI.Length th_gap_fuelRod = 0.5*from_inch(0.0065) "Gap thickness between pellet and cladding (d3s1)";
       parameter SI.Length r_pellet_fuelRod = 0.5*from_inch(0.3225) "Pellet radius (d3s1)";
       parameter SI.Length pitch_fuelRod = from_inch(0.496) "Fuel rod pitch (d3s1)";
       parameter SIadd.NonDim sizeAssembly = 17 "square size of assembly (e.g., 17 = 17x17)";
       parameter SIadd.NonDim nRodFuel_assembly = 264 "# of fuel rods per assembly (d3s1)";
       parameter SIadd.NonDim nRodNonFuel_assembly = sizeAssembly^2 - 264 "# of non-fuel rods per assembly (d3s1)";
       parameter SI.Temperature T_ref_fuel=T_core_avg+400
                                              " 892 995.384K";
       parameter Real k_core_power_large(min=0, max=1)=1.00
         "Large-break multiplier for effective core nominal/decay heat power";
       parameter SI.Temperature T_ref_coolant=T_core_avg
                                             " 292 291.85";
       parameter Units.TempFeedbackCoeff alpha_fuel=-9.44e-6
                                                            "";
       parameter Units.TempFeedbackCoeff alpha_coolant=-9.72e-5
                                                               "";
       parameter SI.Length length_inlet_plenum = length_fuel "Length of core inlet plenum";
       parameter SI.Area crossArea_inlet_plenum = 0.25*Modelica.Constants.pi*dimension_core^2 "Cross area of inlet plenum";
       parameter SI.Length length_outlet_plenum = length_fuel "Length of core outlet plenum";
       parameter SI.Area crossArea_outlet_plenum = 0.25*Modelica.Constants.pi*dimension_core^2 "Cross area of outlet plenum";
       parameter SI.Length length_downcomer = length_inlet_plenum + length_fuel + length_outlet_plenum "Downcomer length";
       parameter SI.Area crossArea_downcomer = Modelica.Constants.pi*0.56^2 "0.56m ";
       parameter SI.Length perimeter_downcomer = Modelica.Constants.pi*0.56*2 "Estimated perimeter of downcomer";
       //parameter SI.Height pressurizer_level=1.68 "nominal pressurizer level";
       //parameter Units.NonDim pressurizer_Vfrac_liquid=0.34"nominal fraction of liquid in pressurizer";
       // Pressurizer
       parameter SI.Length dimension_pzr =1.108*2  "Pressurizer diameter (d5s1)";
       parameter SI.Area crossArea_pzr=0.25*Modelica.Constants.pi*dimension_pzr^2;
       parameter SI.Length th_pzr = from_inch(5.688) "pressurizer wall thickness";
       parameter SI.Length length_pzr =V_pzr/crossArea_pzr  "Pressurizer height (d5s1)";
       parameter SI.Volume V_pzr = from_feet3(2100) "Empty volume of pressurizer (d5s1)";
       parameter SI.Volume V_water_pzr_nominal = from_feet3(700) "Pressurizer nominal water volume (d5s1)1300";
       parameter SI.Volume V_steam_pzr_nominal = V_pzr-V_water_pzr_nominal "Pressurizer nominal steam volume (d5s1)";
      parameter SIadd.NonDim Vfrac_liquid_pzr = V_water_pzr_nominal/V_pzr "Nominal volume fraction of pressurizer";
      parameter Real pzr_liquid_guard_open_frac=0.12
        "Liquid-inventory fraction above which the bottom surge path is fully open";
      parameter Real pzr_liquid_guard_close_frac=0.05
        "Liquid-inventory fraction below which the bottom surge path is fully closed";
      parameter Real pzr_vapor_guard_open_frac=0.12
        "Remaining liquid-inventory fraction below which the vapor path starts opening";
      parameter Real pzr_vapor_guard_full_frac=0.05
        "Remaining liquid-inventory fraction below which the vapor path is fully open";
       // Steam Generator
       // 2 sections: lower section with tubes and upper section with moisture sepeartor/boiler level
       // 1 SG per loop: 2 loops
       parameter Real nSG = 2 "Total number of steam generators (i.e., 2 loops and 1 per loop)";
       parameter String Material_SGtube = "Inconel Alloy 690";
       parameter SI.Pressure p_shellSide = from_psi(836) "Shell side full load pressure 5.76 MPa";
       parameter SI.Temperature T_inlet_shell = 500.15 " 440=227";
       parameter SI.SpecificEnthalpy h_inlet_shell = Medium.specificEnthalpy_pT(p_shellSide,T_inlet_shell) "inlet shell temperature from FWH";
       parameter SI.MassFlowRate m_flow_shellSide_per = from_lbm_hr(7.49e6) "Steam flow per steam generator (d6s1)";
       parameter SI.MassFlowRate m_flow_shellSide_total = m_flow_shellSide_per*nSG "Total Steam flow to steam generators";
       parameter SI.Length length_lowerShell = 10.42 "";
       parameter SI.Length length_upperShell = 6.62 "";
       parameter SI.Volume V_SG_InletPlenum=8.32
                                                "";
       parameter SI.Volume V_SG_OutletPlenum=8.32
                                                 "";
       parameter SI.Pressure p_RCP_suction_min=1.0e5
         "RCP flow is suppressed below this SG-outlet suction pressure";
       parameter SI.PressureDifference dp_RCP_suction_band=5.0e5
         "Pressure band for smooth low-suction RCP flow limiting";
      parameter Real RCP_suction_flow_floor_frac(min=0, max=1)=0.15
        "Minimum single-pump flow fraction retained in the PHS suction limiter";
       parameter SI.Length r_outer_upperShell_eff = 0.5*diameter_inner_upperShell*sqrt(nSG) "Upper shell outer radius effective based on nSG steam generators lumped together";
       parameter SI.Length th_shell = from_inch(8) "Estimate of shell thickness (s2 picture)";
       parameter SI.Length diameter_inner_lowerShell = 3.96 "Lower shell inner diameter (d6s1)";
       parameter SI.Length diameter_inner_upperShell = 5.334 "Upper shell inner diameter (d6s1)";
       parameter SI.Area crossArea_SG_downcomer = 0.2*nSG*0.25*Modelica.Constants.pi*(diameter_inner_lowerShell^2 - diameter_outer_SGtube^2*nTubes*2) "Estimate of SG downcomer cross area (0.2 of available)";
       parameter SI.Volume volume_SG_downcomer = crossArea_SG_downcomer*length_lowerShell "Estimate of volume for SG downcomer 103.2m3/3646ft3";
       parameter Real nTubes = 10025 "# of tubes in SG, estimate based on available area";
       parameter SI.Length length_SGtube = 2*length_lowerShell "Estimate of SG tube length";
       parameter SI.Length diameter_outer_SGtube = 0.01748 "SG tube outer diameter 0.688inch";
       parameter SI.Length th_SGtube = 0.001016 "SG tube thickness 0.040inch";
       parameter SI.Length diameter_inner_SGtube = diameter_outer_SGtube-2*th_SGtube "SG tube inner diameter";
       parameter SI.CoefficientOfHeatTransfer alpha_SGtube_nominal=3.7e4
         "Primary-side SG coefficient calibrated from the nominal detailed correlation";
       parameter SI.CoefficientOfHeatTransfer alpha_SGtube_min=500
         "Residual SG primary-side coefficient at near-zero circulation";
       parameter Real k_SGtube_alpha_min_large(min=0)=1.0
         "Large-break multiplier for residual SG primary-side heat transfer";
       parameter SI.MassFlowRate m_flow_SGtube_single_nominal=0.757
         "Nominal flow through one equivalent SG tube";
       parameter Real SGtube_flowExponent=0.8
         "Mass-flow exponent for the robust SG primary-side heat-transfer model";
       // For SG conditions
       package Medium=Modelica.Media.Water.StandardWater;
      parameter Medium.SaturationProperties sat=Medium.setSat_p(p_shellSide) "";
       parameter Medium.ThermodynamicState bubble=Medium.setBubbleState(sat, 1) "";
       parameter Medium.ThermodynamicState dew=Medium.setDewState(sat, 1) "";
       parameter Medium.SpecificEnthalpy h_lsat=bubble.h "";
       parameter Medium.SpecificEnthalpy h_vsat=dew.h "";
      //cold break
      parameter SI.Length D_break=0.0508*3
        "Cold-leg break diameter used by the B1 time-response MLP";
      parameter SI.Length L_break=0.1
        "Effective hydraulic break length for the B1 surrogate";
      parameter Real K_break(min=0)=0.5
        "Entrance/local loss coefficient for the B1 surrogate";
      parameter SI.Length epsilon_break(min=0)=25e-6
        "Absolute break-path roughness for the B1 surrogate";
      parameter Real Cd_break(min=0)=1.0
        "Additional discharge multiplier; unity avoids double-counting hydraulic losses";
      parameter SI.MassFlowRate m_flow_offset_break(min=0)=0
        "Constant reduction applied to break mass flow after Cd_break scaling";
      // CMT: one equivalent component represents the two physical trains
      parameter Integer nCMT_equiv=2
        "Number of physical CMTs represented by the equivalent component";
      parameter SI.Volume V_CMT_single=70.8 "Volume of one CMT";
      parameter SI.Volume V_CMT_equiv=nCMT_equiv*V_CMT_single
        "Combined volume of the two physical CMTs";
      parameter SI.Length length_CMT=10.0 "Equivalent tank height";
      parameter SI.Area crossArea_CMT_equiv=V_CMT_equiv/length_CMT
        "Cross-sectional area of the combined equivalent CMT";
      parameter SI.Temperature T_CMT_start=322.15
        "Initial CMT water temperature";
      parameter Medium.ThermodynamicState CMT_state_start=
          Medium.setState_pT(p_nominal, T_CMT_start)
        "Initial thermodynamic state used to calculate CMT inventory";
      parameter SI.Density rho_CMT_start=Medium.density(CMT_state_start);
      parameter SI.Mass CMT_m_initial=V_CMT_equiv*rho_CMT_start
        "Combined initial water mass of both physical CMTs";
      parameter Real C_CMT_pressure_single(unit="kg/Pa")=1e-4
        "Top-zone pressure compliance of one physical CMT";
      parameter Real C_CMT_pressure_equiv(unit="kg/Pa")=
          nCMT_equiv*C_CMT_pressure_single
        "Combined pressure compliance of the two physical CMTs";
      parameter Real C_boron_CMT=3400
        "Minimum boron concentration in CMT water, ppm";
      parameter SI.Length dheight_CMT_to_DVI=2.286
        "CMT bottom elevation above the DVI nozzle (7.5 ft)";
      parameter SI.Length dheight_CMT_PBL=dheight_CMT_to_DVI + length_CMT;
      parameter SI.Pressure p_CMT_top_start=p_nominal -
          rho_CMT_start*Modelica.Constants.g_n*dheight_CMT_PBL;
      parameter SI.PressureDifference dp_CMT_PBL_static=
          rho_CMT_start*Modelica.Constants.g_n*dheight_CMT_PBL;
      parameter SI.PressureDifference dp_CMT_PBL_nominal=1e5;
      parameter SI.MassFlowRate m_flow_CMT_single_nominal=130
        "Fully open nominal flow of one physical CMT train";
      parameter SI.MassFlowRate m_flow_CMT_nominal=
          nCMT_equiv*m_flow_CMT_single_nominal
        "Fully open nominal flow of the two-train equivalent CMT";
      parameter Units.HydraulicResistance R_CMT_PBL=
          dp_CMT_PBL_nominal/m_flow_CMT_nominal;
      parameter SI.PressureDifference dp_CMT_inlet_diffuser_nominal=1e4;
      parameter Units.HydraulicResistance R_CMT_inlet_diffuser=
          dp_CMT_inlet_diffuser_nominal/m_flow_CMT_nominal;
      parameter SI.MassFlowRate m_flow_CMT_isolationValve_nominal=
          0.5*m_flow_CMT_nominal
        "Flow through each logical valve; each represents two corresponding physical valves";
      parameter SI.Pressure dp_CMT_nominal=4.67e5
        "Calibrated nominal drop of each CMT isolation valve; matches the 6-inch CMT low-1 timing";
      parameter Units.HydraulicResistance R_CMT_injection_single=10
        "Downstream injection-line resistance of one physical CMT train";
      parameter Units.HydraulicResistance R_CMT_injection=
          R_CMT_injection_single/nCMT_equiv
        "Equivalent resistance of the two physical injection lines in parallel";
      parameter SI.PressureDifference dp_CMT_check_nominal=1e4;
      parameter Units.HydraulicResistance R_CMT_check=
          dp_CMT_check_nominal/m_flow_CMT_nominal
        "Equivalent forward resistance of corresponding check valves in parallel";

      //ACC
      parameter SI.Pressure p_ACC_start=4.930e6
        "Accumulator initial absolute pressure from the paper";
      parameter SI.Pressure p_ACC_injection_start=4.83e6
        "RCS low-pressure permissive for accumulator injection from the paper";
      parameter Integer nACC_equiv=2
        "Number of accumulators represented by the ACC branch";
      parameter SI.Volume V_ACC_total_single=56.6
        "Total internal volume of one spherical accumulator from the paper";
      parameter SI.Volume V_ACC_water_start_single=48.1
        "Initial water volume of one accumulator from the paper";
      parameter SI.Temperature T_ACC_start=322.15
        "Initial accumulator water temperature; containment-temperature assumption";
      parameter Real n_ACC_polytropic(min=1, max=1.67)=1.4
        "Nitrogen expansion exponent; 1.4 is the first-stage adiabatic assumption";
      parameter SI.Length dheight_ACC=0
        "Equivalent accumulator outlet elevation head";
      parameter SI.MassFlowRate m_flow_ACC_nominal=300
        "Two-accumulator equivalent flow at the nominal branch pressure drop";
      parameter SI.Pressure dp_ACC_nominal=1e6
        "Total nominal running pressure drop of the equivalent MOV, tuning orifice, piping, and two check valves";
      parameter SI.PressureDifference dp_ACC_CV469_cracking=0
        "CV469 cracking pressure; kept zero until plant-specific valve data are available";
      parameter SI.PressureDifference dp_ACC_CV473_cracking=0
        "CV473 cracking pressure; kept zero until plant-specific valve data are available";

      //ADS
      parameter Real ADS123_mass_frac=0.675
        "CMT remaining mass fraction for ADS-1/2/3 equivalent actuation";
      parameter Real ADS4_mass_frac=0.86
        "Common equivalent CMT mass-fraction threshold for ADS-4 actuation";

      parameter SI.MassFlowRate ADS123_m_flow_nominal=20
        "Legacy prescribed-flow capacity retained for result compatibility";
      parameter SI.Area Av_ADS123=2.25e-2
        "Total equivalent vaporizing-valve area for ADS-1/2/3";
      parameter SI.MassFlowRate m_flow_ADS123_valve_nominal=200
        "ADS-1/2/3 nominal flow used for valve regularization";
      parameter SI.Pressure dp_ADS123_nominal=2e6
        "ADS-1/2/3 nominal pressure drop used for valve regularization";
      parameter SI.Area Av_ADS4=3.0e-3
        "Numerically calibrated equivalent ADS-4 vaporizing-valve flow area";
      parameter SI.MassFlowRate m_flow_ADS4_nominal=280
        "ADS-4 nominal flow used for valve regularization";
      parameter SI.Pressure dp_ADS4_nominal=2e6
        "ADS-4 nominal pressure drop used for valve regularization";
      parameter SI.Time ADS4_riseTime=5
        "ADS-4 valve filtered-opening rise time";
      parameter SI.Time ADS4_riseTime_large=ADS4_riseTime
        "6-inch ADS-4 valve filtered-opening rise time";
      parameter Real ADS4_leakageOpening(min=0, max=1)=1e-5
        "ADS-4 valve leakage opening used for numerical regularization";
      parameter Real ADS4_leakageOpening_large(min=0, max=1)=ADS4_leakageOpening
        "6-inch ADS-4 valve leakage opening used for numerical regularization";

      // IRWST gravity injection
      parameter SI.Volume V_IRWST=2092
        "Minimum IRWST water volume from the paper";
      parameter SI.Area A_IRWST=200
        "Equivalent horizontal water-surface area";
      parameter SI.Length level_IRWST_start=V_IRWST/A_IRWST
        "Initial equivalent IRWST water level";
      parameter SI.Length dheight_IRWST=60.93
        "按6 inch论文IRWST注入时刻标定的集总通道等效压头，不代表几何高差";
      parameter SI.Pressure p_IRWST_surface=101325
        "Initial IRWST free-surface absolute pressure";
      parameter SI.MassFlowRate m_flow_IRWST_nominal=3
        "Equivalent two-line gravity-injection flow at nominal pressure drop";
      parameter SI.Pressure dp_IRWST_nominal=2e5
        "Nominal pressure drop used to size the IRWST injection valve";

      // PRHR first-stage equivalent heat-removal model
      parameter SI.Temperature T_IRWST_start=273.15 + 48.89
        "Initial IRWST temperature from the paper";
      parameter SI.ThermalConductance UA_PRHR=2.92e5
        "Effective PRHR conductance calibrated with the upgraded CMT flow to the 2-inch ACC actuation time";
      annotation (
        defaultComponentName="data",
        Icon(coordinateSystem(preserveAspectRatio=false), graphics={Text(
              lineColor={0,0,0},
              extent={{-100,-90},{100,-70}},
              textString="Basic")}),
        Diagram(coordinateSystem(preserveAspectRatio=false)),
        Documentation(info="<html>
</html>"));
    end Data_CMT;
  end Data;

  package BaseClasses
    extends TRANSFORM.Icons.BasesPackage;
    partial model Partial_SubSystem
      extends TRANSFORM.Examples.BaseClasses.Partial_SubSystem;
      replaceable Partial_ControlSystem CS annotation (choicesAllMatching=true,
          Placement(transformation(extent={{-18,122},{-2,138}})));
      replaceable Partial_EventDriver ED annotation (choicesAllMatching=true,
          Placement(transformation(extent={{4,122},{20,138}})));
      replaceable Record_Data data
        annotation (Placement(transformation(extent={{140,120},{156,136}})));
      SignalSubBus_ActuatorInput actuatorBus
        annotation (Placement(transformation(extent={{10,80},{50,120}}),
            iconTransformation(extent={{10,80},{50,120}})));
      SignalSubBus_SensorOutput sensorBus
        annotation (Placement(transformation(extent={{-50,80},{-10,120}}),
            iconTransformation(extent={{-50,80},{-10,120}})));
    equation
      connect(sensorBus, ED.sensorBus) annotation (Line(
          points={{-30,100},{9.6,100},{9.6,122}},
          color={239,82,82},
          pattern=LinePattern.Dash,
          thickness=0.5));
      connect(sensorBus, CS.sensorBus) annotation (Line(
          points={{-30,100},{-12.4,100},{-12.4,122}},
          color={239,82,82},
          pattern=LinePattern.Dash,
          thickness=0.5));
      connect(actuatorBus, CS.actuatorBus) annotation (Line(
          points={{30,100},{12,100},{-7.6,100},{-7.6,122}},
          color={111,216,99},
          pattern=LinePattern.Dash,
          thickness=0.5));
      connect(actuatorBus, ED.actuatorBus) annotation (Line(
          points={{30,100},{14.4,100},{14.4,122}},
          color={111,216,99},
          pattern=LinePattern.Dash,
          thickness=0.5));
      annotation (
        defaultComponentName="PHS",
        Icon(coordinateSystem(preserveAspectRatio=false, extent={{-160,-140},{160,
                140}})),
        Diagram(coordinateSystem(preserveAspectRatio=false, extent={{-160,-140},{
                160,140}})));
    end Partial_SubSystem;

    partial model Partial_SubSystem_A
      extends Partial_SubSystem;
      extends Record_SubSystem_A;
      import Modelica.Constants;
       Fluid.Interfaces.FluidPort_State      port_a(redeclare package Medium =
             Medium, m_flow(min=if allowFlowReversal then -Constants.inf else 0))
         "Fluid connector a (positive design flow direction is from port_a to port_b)"
         annotation (Placement(transformation(extent={{110,-50},{130,-30}}),
             iconTransformation(extent={{110,-50},{130,-30}})));
       Fluid.Interfaces.FluidPort_Flow       port_b(redeclare package Medium =
             Medium, m_flow(max=if allowFlowReversal then +Constants.inf else 0))
         "Fluid connector b (positive design flow direction is from port_a to port_b)"
         annotation (Placement(transformation(extent={{112,30},{132,50}}),
            iconTransformation(extent={{112,30},{132,50}})));
    equation
      connect(port_b, port_b)
        annotation (Line(points={{122,40},{122,40}}, color={0,127,255}));
      annotation (
        defaultComponentName="PHS",
        Icon(coordinateSystem(preserveAspectRatio=false, extent={{-160,-140},{160,140}})),
        Diagram(coordinateSystem(preserveAspectRatio=false, extent={{-160,-140},{160,
                140}})));
    end Partial_SubSystem_A;

    partial record Record_Data
      extends TRANSFORM.Icons.Record;
      annotation (defaultComponentName="data",
      Icon(coordinateSystem(preserveAspectRatio=false)), Diagram(
            coordinateSystem(preserveAspectRatio=false)));
    end Record_Data;

    partial model Partial_ControlSystem
      extends TRANSFORM.Examples.BaseClasses.Partial_ControlSystem;//
      SignalSubBus_ActuatorInput actuatorBus
        annotation (Placement(transformation(extent={{10,-120},{50,-80}}),
            iconTransformation(extent={{10,-120},{50,-80}})));
      SignalSubBus_SensorOutput sensorBus
        annotation (Placement(transformation(extent={{-50,-120},{-10,-80}}),
            iconTransformation(extent={{-50,-120},{-10,-80}})));
      annotation (
        defaultComponentName="CS",
        Icon(coordinateSystem(preserveAspectRatio=false, extent={{-100,-100},{100,
                100}})),
        Diagram(coordinateSystem(preserveAspectRatio=false, extent={{-100,-100},{
                100,100}})));
    end Partial_ControlSystem;

    partial model Partial_EventDriver
      extends TRANSFORM.Examples.BaseClasses.Partial_EventDriver;
      SignalSubBus_ActuatorInput actuatorBus
        annotation (Placement(transformation(extent={{10,-120},{50,-80}}),
            iconTransformation(extent={{10,-120},{50,-80}})));
      SignalSubBus_SensorOutput sensorBus
        annotation (Placement(transformation(extent={{-50,-120},{-10,-80}}),
            iconTransformation(extent={{-50,-120},{-10,-80}})));
      annotation (
        defaultComponentName="ED",
        Icon(coordinateSystem(preserveAspectRatio=false, extent={{-100,-100},{100,100}})),
        Diagram(coordinateSystem(preserveAspectRatio=false, extent={{-100,-100},{100,
                100}})));
    end Partial_EventDriver;

    expandable connector SignalSubBus_ActuatorInput
      extends TRANSFORM.Examples.Interfaces.SignalSubBus_ActuatorInput;
      Real reactivity_ControlRod "Control Rod Drive Mechanism Reactivity";
      SI.Power Q_flow_liquidHeater "Pressurizer heater in the liquid phase";
      SI.MassFlowRate SGpump_m_flow "Flow rate in SG recirculation";
      SI.MassFlowRate FWpump_m_flow "Feed water flow rate";
      SI.MassFlowRate RCPpump_m_flow "Small Break LOCA";
      Real coldBreak_opening "LOCA Signal";
      Real CMT_INJ_opening "CMT";
      Real ADS123_relief_opening "ADS123";
      Real ADS4_relief_opening "ADS4";
      Real ACC_opening "Accumulator injection-path opening";
      Real MSIV_opening "Main steam isolation-valve opening";
      Real IRWST_opening "IRWST gravity-injection isolation-valve opening";
      Real PRHR_opening "Equivalent PRHR isolation-valve opening";
      annotation (
        defaultComponentName="actuatorBus",
        Icon(coordinateSystem(preserveAspectRatio=false)),
        Diagram(coordinateSystem(preserveAspectRatio=false)));
    end SignalSubBus_ActuatorInput;

    expandable connector SignalSubBus_SensorOutput
      extends TRANSFORM.Examples.Interfaces.SignalSubBus_SensorOutput;
      SI.Power Q_total "Total thermal Output of Reactor";
      SI.Temperature T_Core_Inlet "Core inlet temperature";
      SI.Temperature T_Core_Outlet "Core outlet temperature";
      SI.Pressure p_pressurizer "Pressurizer pressure";
      SI.MassFlowRate m_flow_boilerDrum "Steam flow rate from boiler drum";
      SI.MassFlowRate m_flow_feedWater "Feedwater mass flow rate";
      SI.Length CMT_Level "CMT";
      Real CMT_MassFraction(unit="1")
        "CMT current mass divided by its calculated initial water mass";
      Real ACC_MassFraction(unit="1")
        "ACC current water mass divided by its initial water mass";
      SI.PressureDifference IRWST_available_dp
        "IRWST出口压力减去DVI注入节点压力";
      annotation (defaultComponentName="sensorBus",
      Icon(coordinateSystem(preserveAspectRatio=false)), Diagram(
            coordinateSystem(preserveAspectRatio=false)));
    end SignalSubBus_SensorOutput;

    partial record Record_SubSystem_A
      extends HenryBGPlant.Record_SubSystem;
      replaceable package Medium = Modelica.Media.Water.StandardWater
        constrainedby Modelica.Media.Interfaces.PartialMedium
        "Medium at fluid ports" annotation (choicesAllMatching=true);
      /* Nominal Conditions */
      parameter TRANSFORM.Examples.Utilities.Record_fluidPorts port_a_nominal(
          redeclare package Medium = Medium, T=Medium.temperature(
            Medium.setState_ph(port_a_nominal.p, port_a_nominal.h))) "port_a"
        annotation (Dialog(tab="Nominal Conditions"));
      parameter TRANSFORM.Examples.Utilities.Record_fluidPorts port_b_nominal(
        redeclare package Medium = Medium,
        T=Medium.temperature(Medium.setState_ph(port_b_nominal.p,
            port_b_nominal.h)),
        m_flow=-port_a_nominal.m_flow) "port_b"
        annotation (Dialog(tab="Nominal Conditions"));
      /* Initialization */
      parameter TRANSFORM.Examples.Utilities.Record_fluidPorts port_a_start(
        redeclare package Medium = Medium,
        p=port_a_nominal.p,
        T=Medium.temperature(Medium.setState_ph(port_a_start.p, port_a_start.h)),
        h= port_a_nominal.h,
        m_flow=port_a_nominal.m_flow) "port_a"
        annotation (Dialog(tab="Initialization"));
      parameter TRANSFORM.Examples.Utilities.Record_fluidPorts port_b_start(
        redeclare package Medium = Medium,
        p=port_b_nominal.p,
        T=Medium.temperature(Medium.setState_ph(port_b_start.p, port_b_start.h)),
        h= port_b_nominal.h,
        m_flow=-port_a_start.m_flow) "port_b"
        annotation (Dialog(tab="Initialization"));
      /* Assumptions */
      parameter Boolean allowFlowReversal=true
        "= true to allow flow reversal, false restricts to design direction (port_a -> port_b)"
        annotation (Dialog(tab="Assumptions"), Evaluate=true);
      annotation (defaultComponentName="data",
      Icon(coordinateSystem(preserveAspectRatio=false)), Diagram(
            coordinateSystem(preserveAspectRatio=false)));
    end Record_SubSystem_A;

    block RealExpression_NoName
      "RealExpression without displaying instance name"

      Modelica.Blocks.Interfaces.RealOutput y = 0.0 "Value of Real output"
        annotation (
          Dialog(group="Time varying output signal"),
          Placement(transformation(extent={{100,-10},{120,10}})));

      annotation (
        Icon(coordinateSystem(
            preserveAspectRatio=false,
            extent={{-100,-100},{100,100}}),
          graphics={
            Rectangle(
              extent={{-100,40},{100,-40}},
              fillColor={235,235,235},
              fillPattern=FillPattern.Solid,
              borderPattern=BorderPattern.Raised),
            Text(
              extent={{-96,15},{96,-15}},
              textString="%name")}));
    end RealExpression_NoName;
  end BaseClasses;

  model Accumulator_Nitrogen
    "Finite water inventory pressurized by a nitrogen gas cushion"
    extends TRANSFORM.Fluid.Interfaces.Records.Medium_fluid;

    parameter Integer nTanks(min=1)=2
      "Number of identical accumulators represented";
    parameter SI.Volume V_total_single=56.6
      "Total internal volume of one accumulator";
    parameter SI.Volume V_water_start_single=48.1
      "Initial water volume of one accumulator";
    parameter SI.Pressure p_gas_start=4.93e6
      "Initial absolute nitrogen pressure";
    parameter SI.Temperature T_water_start=322.15
      "Initial accumulator water temperature";
    parameter Real n_polytropic(min=1, max=1.67)=1.4
      "Nitrogen polytropic exponent";
    parameter SI.Length dheight=0
      "Equivalent elevation head between water surface and outlet";
    parameter Medium.MassFraction X_start[Medium.nX]=Medium.X_default
      "Initial water composition";

    final parameter Medium.ThermodynamicState state_start=
        Medium.setState_pTX(p_gas_start, T_water_start, X_start);
    final parameter SI.Density rho_start=Medium.density(state_start)
      "Constant liquid density used by the inventory model";
    final parameter SI.SpecificEnthalpy h_start=
        Medium.specificEnthalpy(state_start);
    final parameter SI.Volume V_total=nTanks*V_total_single;
    final parameter SI.Volume V_water_start=nTanks*V_water_start_single;
    final parameter SI.Volume V_gas_start=V_total - V_water_start;
    final parameter SI.Volume V_gas_min=max(1e-4, 1e-4*V_total);
    final parameter SI.Mass m_start=rho_start*V_water_start;

    TRANSFORM.Fluid.Interfaces.FluidPort_State port(
      redeclare package Medium = Medium,
      h_outflow(start=h_start),
      p(start=p_gas_start))
      "Accumulator outlet; discharge corresponds to port.m_flow < 0"
      annotation (Placement(transformation(extent={{-10,-110},{10,-90}}),
        iconTransformation(extent={{-10,-110},{10,-90}})));

    SI.Mass m(start=m_start, fixed=true)
      "Remaining accumulator water mass";
    SI.Volume V_water "Remaining water volume";
    SI.Volume V_gas "Nitrogen gas volume";
    SI.Pressure p_gas "Nitrogen pressure";
    SI.Pressure p_outlet "Hydrostatic outlet pressure";
    Real massFraction(min=0, max=1)
      "Remaining water mass divided by initial mass";

  equation
    der(m) = port.m_flow;

    // A fixed liquid density avoids adding a stiff water energy state. The gas
    // cushion supplies the physically important pressure-inventory coupling.
    V_water = noEvent(max(0, m/rho_start));
    V_gas = noEvent(max(V_gas_min, V_total - V_water));
    p_gas = p_gas_start*(V_gas_start/V_gas)^n_polytropic;
    p_outlet = p_gas + rho_start*Modelica.Constants.g_n*dheight;
    massFraction = noEvent(max(0, min(1, m/m_start)));

    port.p = p_outlet;
    port.h_outflow = h_start;
    port.Xi_outflow = X_start[1:Medium.nXi];
    port.C_outflow = zeros(Medium.nC);

    assert(m > -0.001*m_start,
      "Accumulator water inventory is exhausted.",
      level=AssertionLevel.warning);

    annotation (
      defaultComponentName="ACC",
      Icon(coordinateSystem(preserveAspectRatio=false), graphics={
        Rectangle(
          extent={{-70,100},{70,-100}},
          lineColor={0,0,0},
          fillColor={255,255,255},
          fillPattern=FillPattern.Solid,
          radius=30),
        Rectangle(
          extent={{-66,30},{66,-96}},
          lineColor={0,127,255},
          fillColor={0,127,255},
          fillPattern=FillPattern.Solid),
        Ellipse(
          extent={{-42,82},{42,38}},
          lineColor={255,170,0},
          fillColor={255,213,79},
          fillPattern=FillPattern.Solid),
        Text(extent={{-90,24},{90,-18}}, textColor={255,255,255},
          textString="ACC"),
        Text(extent={{-58,84},{58,50}}, textColor={0,0,0},
          textString="N2")}),
      Diagram(coordinateSystem(preserveAspectRatio=false)),
      Documentation(info="<html>
<p>Reduced-order AP1000 accumulator model for SBLOCA studies. The represented
accumulators contain a finite water inventory and a nitrogen gas cushion. Gas
pressure follows <code>p*V^n = constant</code>, so pressure decreases as water
is discharged.</p>
<p>The water temperature and density are held at their initial values. This is
intentional for the first validation stage: it captures inventory depletion
without introducing an additional stiff energy balance near the water critical
region.</p>
</html>"));
  end Accumulator_Nitrogen;

  model ACCDischargePath_NoState
    "Always-aligned equivalent ACC path with a tuning orifice and two series check valves"
    extends TRANSFORM.Fluid.Interfaces.Records.Medium_fluid;

    parameter SI.PressureDifference dp_nominal(min=Modelica.Constants.small)
      "Combined running loss of the normally open MOV, orifice, piping, CV469, and CV473";
    parameter SI.MassFlowRate m_flow_nominal(min=0)
      "Combined nominal flow of the two physical ACC trains in parallel";
    parameter SI.PressureDifference dp_CV469_cracking(min=0)=0
      "Cracking pressure of the logical CV469 representing both train valves";
    parameter SI.PressureDifference dp_CV473_cracking(min=0)=0
      "Cracking pressure of the logical CV473 representing both train valves";
    parameter SI.PressureDifference dp_regularization=100
      "Regularization pressure for the forward square-root flow relation";

    TRANSFORM.Fluid.Interfaces.FluidPort_Flow port_a(
      redeclare package Medium = Medium) "Equivalent ACC outlet";
    TRANSFORM.Fluid.Interfaces.FluidPort_Flow port_b(
      redeclare package Medium = Medium) "Common DVI side";
    Modelica.Blocks.Interfaces.RealInput opening(min=0, max=1)
      "Accumulator injection-path opening command";

    SI.PressureDifference dp=port_a.p - port_b.p;
    SI.PressureDifference dp_cracking_total=
        dp_CV469_cracking + dp_CV473_cracking;
    SI.PressureDifference dp_available=
        noEvent(max(0, dp - dp_cracking_total));
    SI.MassFlowRate m_flow=port_a.m_flow
      "Positive means injection from the ACC into the DVI";
    Boolean CV469_open=dp > dp_cracking_total;
    Boolean CV473_open=dp > dp_cracking_total;

  equation
    // The MOV is normally open and locked open. CV469 and CV473 are in series;
    // therefore both must pass flow. The two complete physical ACC trains are
    // represented in parallel by m_flow_nominal and the combined inventory.
    m_flow=noEvent(
      if dp_available <= 0 or opening <= 0 then 0
      else opening*m_flow_nominal*
        (sqrt(dp_available + dp_regularization) - sqrt(dp_regularization))/
        (sqrt(dp_nominal + dp_regularization) - sqrt(dp_regularization)));
    port_a.m_flow + port_b.m_flow = 0;

    port_a.h_outflow=inStream(port_b.h_outflow);
    port_b.h_outflow=inStream(port_a.h_outflow);
    port_a.Xi_outflow=inStream(port_b.Xi_outflow);
    port_b.Xi_outflow=inStream(port_a.Xi_outflow);
    port_a.C_outflow=inStream(port_b.C_outflow);
    port_b.C_outflow=inStream(port_a.C_outflow);

    annotation (
      defaultComponentName="ACC_Valve",
      Icon(coordinateSystem(preserveAspectRatio=false), graphics={
        Line(points={{-100,0},{100,0}}, color={0,127,255}),
        Rectangle(extent={{-78,22},{-50,-22}}, lineColor={0,0,0},
          fillColor={255,255,255}, fillPattern=FillPattern.Solid),
        Text(extent={{-82,18},{-46,-18}}, textString="MOV"),
        Rectangle(extent={{-34,22},{-6,-22}}, lineColor={0,127,255},
          fillColor={255,255,255}, fillPattern=FillPattern.Solid),
        Text(extent={{-38,18},{-2,-18}}, textString="R"),
        Polygon(points={{10,24},{38,0},{10,-24},{10,24}},
          lineColor={0,0,0}, fillColor={0,0,0},
          fillPattern=FillPattern.Solid),
        Line(points={{40,26},{40,-26}}, color={0,0,0}),
        Polygon(points={{54,24},{82,0},{54,-24},{54,24}},
          lineColor={0,0,0}, fillColor={0,0,0},
          fillPattern=FillPattern.Solid),
        Line(points={{84,26},{84,-26}}, color={0,0,0}),
        Text(extent={{2,-36},{90,-62}}, textString="469   473"),
        Text(extent={{-100,62},{100,34}}, textString="ACC path"),
        Text(extent={{-100,-70},{100,-98}}, textString="%name")}));
  end ACCDischargePath_NoState;

  model SpecifiedResistance_NoState
    "Linear hydraulic resistance with an optional static-pressure offset"
    extends TRANSFORM.Fluid.Interfaces.Records.Medium_fluid;

    parameter Units.HydraulicResistance R
      "Pressure drop divided by mass flow rate";
    parameter SI.PressureDifference dp_static=0
      "Zero-flow port_a minus port_b pressure used for elevation head";

    TRANSFORM.Fluid.Interfaces.FluidPort_Flow port_a(
      redeclare package Medium = Medium)
      annotation (Placement(transformation(extent={{-110,-10},{-90,10}}),
        iconTransformation(extent={{-110,-10},{-90,10}})));
    TRANSFORM.Fluid.Interfaces.FluidPort_Flow port_b(
      redeclare package Medium = Medium)
      annotation (Placement(transformation(extent={{90,-10},{110,10}}),
        iconTransformation(extent={{90,-10},{110,10}})));
    SI.PressureDifference dp;
    SI.MassFlowRate m_flow;

  equation
    port_a.m_flow + port_b.m_flow = 0;
    m_flow = port_a.m_flow;
    dp = port_a.p - port_b.p;
    m_flow*R = dp - dp_static;

    port_a.h_outflow = inStream(port_b.h_outflow);
    port_b.h_outflow = inStream(port_a.h_outflow);
    port_a.Xi_outflow = inStream(port_b.Xi_outflow);
    port_b.Xi_outflow = inStream(port_a.Xi_outflow);
    port_a.C_outflow = inStream(port_b.C_outflow);
    port_b.C_outflow = inStream(port_a.C_outflow);

    annotation (
      defaultComponentName="res",
      Icon(coordinateSystem(preserveAspectRatio=false), graphics={
        Line(points={{-100,0},{-62,0}}, color={0,127,255}, thickness=0.5),
        Line(points={{62,0},{100,0}}, color={0,127,255}, thickness=0.5),
        Polygon(
          points={{-62,34},{0,0},{-62,-34},{-62,34}},
          lineColor={0,64,128},
          fillColor={255,255,255},
          fillPattern=FillPattern.Solid),
        Polygon(
          points={{62,34},{0,0},{62,-34},{62,34}},
          lineColor={0,64,128},
          fillColor={0,127,255},
          fillPattern=FillPattern.Solid),
        Ellipse(
          extent={{-12,12},{12,-12}},
          lineColor={0,64,128},
          fillColor={255,255,255},
          fillPattern=FillPattern.Solid),
        Text(
          extent={{-90,-42},{90,-82}},
          textColor={0,0,255},
          textString="%name")}),
      Diagram(coordinateSystem(preserveAspectRatio=false)),
      Documentation(info="<html>
<p>This component has the same linear momentum relation as
<code>SpecifiedResistance</code>, but does not construct an unused
thermodynamic state from a stream variable. It is intended for flow-reversing
connections such as the pressurizer surge line, where evaluating an arbitrary
upstream state exactly at zero flow can drive IF97 outside its valid domain
during nonlinear iterations. The optional <code>dp_static</code> represents a
fixed hydrostatic pressure offset without adding a fluid-property state.</p>
</html>"));
  end SpecifiedResistance_NoState;

  model CMT_TwoPort
    "Two-zone stratified CMT with a top PBL replacement zone and a lower cold-borated-water zone"
    extends TRANSFORM.Fluid.Interfaces.Records.Medium_fluid;

    parameter SI.Area A
      "Equivalent tank cross-sectional area";
    parameter SI.Volume V0=0
      "Inactive liquid volume below the measured level";
    parameter SI.Pressure p_start=Medium.p_default
      "Initial pressure at the top pressure-balance connection";
    parameter SI.Length level_start
      "Initial liquid level above V0/A";
    parameter SI.Temperature T_start=Medium.T_default
      "Initial liquid temperature";
    parameter SI.Length dheight_bottom=0
      "Elevation head from the CMT bottom connection to the DVI connection";
    parameter Real upperZoneVolumeFraction_start(min=0.01, max=0.25)=0.05
      "初始顶部置换区体积分数；用于避免把进入PBL的热水立即与整罐冷硼水均混";
    parameter SI.QualityFactor phaseTransitionQuality=0.01
      "顶部区从全液态体积关系平滑过渡到两相体积关系的干度范围";
    parameter SI.Pressure p_property_min=1e5
      "仅用于限制Newton临时试探值的饱和物性最低压力";
    parameter SI.Pressure p_property_max=50e6
      "仅用于限制Newton临时试探值的饱和物性最高压力";
    parameter SI.SpecificEnthalpy h_property_min=1e4
      "仅用于限制Newton临时试探值的最低比焓";
    parameter SI.SpecificEnthalpy h_property_max=3.5e6
      "仅用于限制Newton临时试探值的最高比焓";
    parameter SI.Temperature T_property_min=275
      "构造与压力匹配的IF97最低安全焓时使用的温度";
    parameter SI.Temperature T_property_max=1000
      "构造与压力匹配的IF97最高安全焓时使用的温度";
    parameter Real C_CMT_pressure(unit="kg/Pa")=1e-4
      "顶部区附加压力顺应性；缓和小置换容积与低阻PBL形成的极短时间尺度";
    parameter Boolean use_fixed_h=true
      "兼容旧修改器而保留的参数，当前两相CMT方程不再使用固定焓假设";
    parameter Boolean use_simplified_inventory_model=false
      "A/B诊断开关：用定温常密度单库存模型替代顶部两相/分层CMT方程";
    parameter Modelica.Fluid.Types.Dynamics energyDynamics=
        Modelica.Fluid.Types.Dynamics.FixedInitial
      "能量守恒方程的初始化方式";
    parameter Modelica.Fluid.Types.Dynamics massDynamics=
        Modelica.Fluid.Types.Dynamics.FixedInitial
      "Mass balance formulation";
    parameter Medium.MassFraction X_start[Medium.nX]=Medium.X_default
      "Initial liquid composition";

    final parameter Medium.ThermodynamicState state_start=
        Medium.setState_pTX(p_start, T_start, X_start);
    final parameter SI.Density rho_start=Medium.density(state_start)
      "Reduced-order liquid density";
    final parameter SI.SpecificEnthalpy h_start=
        Medium.specificEnthalpy(state_start);
    final parameter SI.Volume V_tank=V0 + A*level_start
      "均相热平衡模型所代表的CMT固定内部总容积";
    final parameter SI.Mass m_start=rho_start*V_tank
      "Initial liquid inventory";
    final parameter SI.Volume V_upper_min=
        upperZoneVolumeFraction_start*V_tank
      "顶部置换区的最小控制容积";
    final parameter SI.Mass m_cold_start=
        rho_start*(V_tank - V_upper_min)
      "下部冷硼水分层区初始质量";
    final parameter SI.SpecificInternalEnergy u_cold=
        Medium.specificInternalEnergy(state_start)
      "下部冷硼水区采用的降阶定温比内能";

    function safePropertyState_ph
      "把CMT的p-h限幅与IF97状态构造封装为不可拆分的原子计算"
      input SI.Pressure p_raw;
      input SI.SpecificEnthalpy h_raw;
      input SI.Pressure p_min;
      input SI.Pressure p_max;
      input SI.SpecificEnthalpy h_min;
      input SI.SpecificEnthalpy h_max;
      input SI.Temperature T_min;
      input SI.Temperature T_max;
      output Medium.ThermodynamicState state;
      output SI.Pressure p_safe;
      output SI.SpecificEnthalpy h_safe;
      output SI.SpecificEnthalpy h_domain_min;
      output SI.SpecificEnthalpy h_domain_max;
    algorithm
      p_safe := max(p_min, min(p_max, p_raw));
      h_domain_min := Medium.specificEnthalpy(
        Medium.setState_pT(p_safe, T_min));
      h_domain_max := Medium.specificEnthalpy(
        Medium.setState_pT(p_safe, T_max));
      h_safe := max(max(h_min, h_domain_min),
        min(min(h_max, h_domain_max), h_raw));
      state := Medium.setState_ph(p_safe, h_safe);
      annotation(Inline=false, __Dymola_InlineAfterIndexReduction=false,
        __Dymola_generateEvents=false);
    end safePropertyState_ph;

    TRANSFORM.Fluid.Interfaces.FluidPort_State port_top(
      redeclare package Medium = Medium,
      h_outflow(start=h_start),
      p(start=p_start))
      "CMT pressure-balance-line and inlet-diffuser connection"
      annotation (Placement(transformation(extent={{-10,90},{10,110}}),
        iconTransformation(extent={{-10,90},{10,110}})));
    TRANSFORM.Fluid.Interfaces.FluidPort_State port_bottom(
      redeclare package Medium = Medium,
      h_outflow(start=h_start),
      p(start=p_start + rho_start*Modelica.Constants.g_n*dheight_bottom))
      "CMT bottom discharge connection"
      annotation (Placement(transformation(extent={{-10,-110},{10,-90}}),
        iconTransformation(extent={{-10,-110},{10,-90}})));

    SI.Pressure p_upper(start=p_start)
      "由PBL/RCS水力网络决定的顶部置换区压力";
    SI.SpecificEnthalpy h_upper(start=h_start)
      "顶部PBL置换/汽相区比焓状态";
    Medium.ThermodynamicState state_upper
      "由有效域内p-h构造的顶部区热力状态";
    SI.Density rho_upper
      "顶部区混合密度";
    SI.SpecificInternalEnergy u_upper
      "顶部区比内能";
    SI.Temperature T_upper
      "顶部区温度";
    Medium.SaturationProperties sat;
    SI.SpecificEnthalpy h_lsat;
    SI.SpecificEnthalpy h_vsat;
    SI.Density rho_liquid;
    SI.Pressure p_property
      "饱和物性计算使用的有效范围压力";
    SI.SpecificEnthalpy h_property
      "顶部区物性计算使用的有效范围比焓";
    SI.SpecificEnthalpy h_property_domain_min
      "当前安全压力下由最低安全温度确定的IF97焓下限";
    SI.SpecificEnthalpy h_property_domain_max
      "当前安全压力下由最高安全温度确定的IF97焓上限";
    Real x_raw
      "顶部区未经限幅的热力学干度";
    Real phaseRatio(min=0, max=1);
    Real phaseGate(min=0, max=1)
      "全液态到两相体积关系的三次平滑权重";
    SI.QualityFactor x_abs(min=0, max=1)
      "CMT顶部PBL置换区的热力学汽相质量分数";
    SI.Mass m(start=m_start)
      "CMT内部流体总库存";
    SI.Mass m_cold(start=m_cold_start, fixed=true)
      "下部冷硼水分层区质量；底部注入优先从该区排出";
    SI.Mass m_upper
      "顶部PBL置换/汽相区质量";
    Real m_pressure_compliance(unit="kg")=
        C_CMT_pressure*(p_upper - p_start)
      "顶部区附加压力顺应性对应的等效质量变化";
    Real boratedInventoryFraction_est(min=0, max=1)
      "下部冷硼水分层区剩余比例估算值，仅用于置换诊断";
    SI.Length boratedInventoryHeight_est(min=0)
      "下部冷硼水分层区等效高度，不是差压仪表总液位";
    SI.Energy U(start=m_start*Medium.specificInternalEnergy(state_start));
    SI.Volume V_cold
      "下部冷硼水分层区体积";
    SI.Volume V_upper
      "顶部PBL置换/汽相区控制体积";
    SI.Volume V_upper_liquid
      "顶部置换区内的液相体积";
    SI.Volume V_liquid
      "根据均相干度估算的CMT液相体积";
    SI.Length level(start=level_start)
      "CMT含硼水液位";
    Real voidFraction(min=0, max=1)
      "由液相体积计算的CMT等效空泡体积分数";
    Real liquidVolumeFraction(min=0, max=1)
      "CMT真实液相体积占固定罐容积比例；用于ADS液位触发";
    SI.Pressure p_surface(start=p_start)
      "Pressure at the top pressure-balance connection";
    SI.Pressure p_bottom
      "Pressure at the bottom discharge connection";

  initial equation
    if massDynamics == Modelica.Fluid.Types.Dynamics.FixedInitial then
      m = m_start;
    elseif massDynamics == Modelica.Fluid.Types.Dynamics.SteadyStateInitial then
      der(m) = 0;
    end if;
    if not use_simplified_inventory_model then
      if energyDynamics == Modelica.Fluid.Types.Dynamics.FixedInitial then
        h_upper = h_start;
      elseif energyDynamics == Modelica.Fluid.Types.Dynamics.SteadyStateInitial then
        der(h_upper) = 0;
      end if;
    end if;

  equation
    if not use_simplified_inventory_model then
      (state_upper, p_property, h_property, h_property_domain_min,
      h_property_domain_max)=safePropertyState_ph(
      p_upper,
      h_upper,
      p_property_min,
      p_property_max,
      h_property_min,
      h_property_max,
      T_property_min,
      T_property_max);
    rho_upper=Medium.density(state_upper);
    u_upper=Medium.specificInternalEnergy(state_upper);
    T_upper=Medium.temperature(state_upper);
    sat = Medium.setSat_p(p_property);
    h_lsat = Medium.specificEnthalpy(Medium.setBubbleState(sat));
    h_vsat = Medium.specificEnthalpy(Medium.setDewState(sat));
    rho_liquid = Medium.density(Medium.setBubbleState(sat));
    x_raw=(h_property - h_lsat)/max(h_vsat - h_lsat, 1e-6);
    x_abs=noEvent(max(0, min(1, x_raw)));
    phaseRatio=noEvent(max(0, min(1, x_abs/phaseTransitionQuality)));
    phaseGate=phaseRatio*phaseRatio*(3 - 2*phaseRatio);
    V_cold = noEvent(max(0, min(V_tank - V_upper_min,
      m_cold/rho_start)));
    V_upper = V_tank - V_cold;
    m_upper = m - m_cold;
    m_upper = V_upper*rho_upper + m_pressure_compliance;
    U = m_cold*u_cold + m_upper*u_upper;

    // 底部外排首先消耗下部冷硼水区；冷硼水排尽后，后续底部外排由顶部
    // 置换区承担。底部反向流只在下部区尚未充满时补入下部区。
    der(m_cold) = noEvent(
      if port_bottom.m_flow < 0 then
        (if m_cold > 1e-6*m_cold_start then port_bottom.m_flow else 0)
      else
        (if V_cold < V_tank - V_upper_min then port_bottom.m_flow else 0));
    boratedInventoryFraction_est =
      noEvent(max(0, min(1, m_cold/m_cold_start)));
    boratedInventoryHeight_est =
      (V_tank - V_upper_min)/A*boratedInventoryFraction_est;

    if massDynamics == Modelica.Fluid.Types.Dynamics.SteadyState then
      0 = port_top.m_flow + port_bottom.m_flow;
    else
      der(m) = port_top.m_flow + port_bottom.m_flow;
    end if;
    if energyDynamics == Modelica.Fluid.Types.Dynamics.SteadyState then
      0 = port_top.m_flow*actualStream(port_top.h_outflow) +
          port_bottom.m_flow*actualStream(port_bottom.h_outflow);
    else
      der(U) = port_top.m_flow*actualStream(port_top.h_outflow) +
          port_bottom.m_flow*actualStream(port_bottom.h_outflow);
    end if;

    // PBL进入液态水时只扩大顶部置换液态区，总液位保持满罐；PBL进入蒸汽/
    // 两相流后，顶部区空泡体积增长，差压仪表所对应的总液相体积开始下降。
    V_upper_liquid = noEvent(max(0, min(V_upper,
      (1 - phaseGate)*V_upper +
      phaseGate*m_upper*(1 - x_abs)/rho_liquid)));
    V_liquid = noEvent(max(0, min(V_tank, V_cold + V_upper_liquid)));
    level = noEvent(max(0, (V_liquid - V0)/A));
    voidFraction = noEvent(max(0, min(1, 1 - V_liquid/V_tank)));
    liquidVolumeFraction = noEvent(max(0, min(1, V_liquid/V_tank)));
    p_surface = p_upper;
    port_top.p = p_surface;
    p_bottom = p_surface + Modelica.Constants.g_n*(
      rho_start*(V_cold/A + dheight_bottom) +
      rho_liquid*V_upper_liquid/A);
    port_bottom.p = p_bottom;
    // PBL必须与CMT交换质量。冷管段蒸汽到达PBL入口之前，冷管段水可由顶部
    // port_top进入CMT，同时冷硼水由底部port_bottom流向DVI，由此形成论文所述
    // 的重力自然循环。旧模型把顶部流量强制为零，使PBL退化成死端取压管，并在
    // CMT底部隔离阀开启时产生人为的水力冲击。

      port_top.h_outflow = noEvent(if x_abs > 1e-8 then h_vsat else h_upper);
      port_bottom.h_outflow = noEvent(
      if m_cold > 1e-6*m_cold_start then h_start
      else if x_abs > 1e-8 then h_lsat else h_upper);
    else
      // 性能A/B使用的旧版风格降阶：CMT只保留单一冷硼水库存、液柱静压、
      // 顶部PBL和底部DVI两个水力端口。删除逐步IF97 p-h/饱和态计算、
      // 顶部两相能量状态、相变平滑和分层区交换方程。
      state_upper = state_start;
      h_upper = h_start;
      p_property = p_start;
      h_property = h_start;
      h_property_domain_min = h_start;
      h_property_domain_max = h_start;
      rho_upper = rho_start;
      u_upper = u_cold;
      T_upper = T_start;
      sat = Medium.setSat_p(p_start);
      h_lsat = h_start;
      h_vsat = h_start;
      rho_liquid = rho_start;
      x_raw = 0;
      x_abs = 0;
      phaseRatio = 0;
      phaseGate = 0;
      m_cold = m_cold_start*m/m_start;
      m_upper = m - m_cold;
      V_cold = noEvent(max(0, min(V_tank - V_upper_min,
        m_cold/rho_start)));
      V_upper = V_tank - V_cold;
      m_upper = V_upper*rho_start + m_pressure_compliance;
      U = m*u_cold;
      boratedInventoryFraction_est = noEvent(max(0, min(1, m/m_start)));
      boratedInventoryHeight_est = level_start*boratedInventoryFraction_est;

      if massDynamics == Modelica.Fluid.Types.Dynamics.SteadyState then
        0 = port_top.m_flow + port_bottom.m_flow;
      else
        der(m) = port_top.m_flow + port_bottom.m_flow;
      end if;

      V_upper_liquid = V_upper;
      V_liquid = noEvent(max(0, min(V_tank, m/rho_start)));
      level = noEvent(max(0, (V_liquid - V0)/A));
      voidFraction = noEvent(max(0, min(1, 1 - V_liquid/V_tank)));
      liquidVolumeFraction = noEvent(max(0, min(1, V_liquid/V_tank)));
      p_surface = p_upper;
      port_top.p = p_surface;
      p_bottom = p_surface + rho_start*Modelica.Constants.g_n*
        (level + dheight_bottom);
      port_bottom.p = p_bottom;
      port_top.h_outflow = h_start;
      port_bottom.h_outflow = h_start;
    end if;
    port_top.Xi_outflow = X_start[1:Medium.nXi];
    port_bottom.Xi_outflow = X_start[1:Medium.nXi];
    port_top.C_outflow = zeros(Medium.nC);
    port_bottom.C_outflow = zeros(Medium.nC);

    assert(m > -0.001*m_start,
      "CMT liquid inventory has been depleted.",
      level=AssertionLevel.warning);
    assert(m_cold > -0.001*m_cold_start,
      "CMT lower cold-borated-water zone has been depleted.",
      level=AssertionLevel.warning);

    annotation (
      defaultComponentName="CMT",
      Icon(coordinateSystem(preserveAspectRatio=false), graphics={
        Ellipse(
          extent={{-56,100},{56,44}},
          lineColor={0,64,128},
          fillColor={255,255,255},
          fillPattern=FillPattern.Solid),
        Rectangle(
          extent={{-56,72},{56,-72}},
          lineColor={0,64,128},
          fillColor={0,127,255},
          fillPattern=FillPattern.Solid),
        Ellipse(
          extent={{-56,-44},{56,-100}},
          lineColor={0,64,128},
          fillColor={0,127,255},
          fillPattern=FillPattern.Solid),
        Rectangle(
          extent={{-52,72},{52,-6}},
          lineColor={0,127,255},
          fillColor={0,127,255},
          fillPattern=FillPattern.Solid),
        Rectangle(
          extent={{-52,70},{52,16}},
          lineColor={255,255,255},
          fillColor={255,255,255},
          fillPattern=FillPattern.Solid),
        Ellipse(
          extent={{-52,98},{52,46}},
          lineColor={255,255,255},
          fillColor={255,255,255},
          fillPattern=FillPattern.Solid),
        Ellipse(
          extent={{-52,2},{52,-50}},
          lineColor={0,127,255},
          fillColor={0,127,255},
          fillPattern=FillPattern.Solid),
        Line(points={{0,-72},{0,-100}}, color={0,127,255}),
        Text(
          extent={{-48,16},{48,-30}},
          textColor={255,255,255},
          textString="CMT"),
        Text(
          extent={{-100,-112},{100,-142}},
          textColor={0,0,255},
          textString="%name")}),
      Diagram(coordinateSystem(preserveAspectRatio=false)),
      Documentation(info="<html>
<p>用于AP1000小破口事故系统级复现的降阶CMT模型。顶部端口通过PBL与冷管段
连通并传递压力、质量和能量；底部端口连接DVI注入支路，并叠加CMT液柱及
安装高度产生的静压。</p>
<p>CMT采用移动界面的两区降阶模型：下部为定温冷硼水区，顶部为接收PBL来流
并独立计算压力、焓和汽液相态的置换区。底部注入首先降低下部冷硼水质量，同时
PBL液态水扩大顶部液态置换区，因此在蒸汽进入前总液位仍保持满罐。PBL出现蒸汽
或两相来流后，顶部区空泡体积增长，总液相体积分数和差压等效液位才下降。</p>
<p>模型仍未解析扩散器射流、连续轴向温度剖面和局部蒸汽冷凝；顶部区初始体积
比例upperZoneVolumeFraction_start是需要用CMT试验或系统参考曲线做敏感性分析的
降阶参数。ADS只使用总液相体积分数，不使用冷硼水分层界面。</p>
</html>"));
  end CMT_TwoPort;

  model CMTDischargePath_NoState
    "Final-model wrapper for two parallel isolation valves and two check valves"
    extends HenryBGPlant.CMTPath;
  end CMTDischargePath_NoState;

  model MassFlowBoundary_NoState
    "Prescribed mass-flow boundary without an internal medium state"
    extends TRANSFORM.Fluid.Interfaces.Records.Medium_fluid;

    parameter SI.SpecificEnthalpy h_outflow=Medium.h_default
      "Enthalpy used only in the unlikely event of reverse inflow";
    parameter Medium.MassFraction X_outflow[Medium.nX]=Medium.X_default;

    Modelica.Blocks.Interfaces.RealInput m_flow_in
      "Positive injects into the connected system; negative extracts";
    TRANSFORM.Fluid.Interfaces.FluidPort_Flow port(
      redeclare package Medium = Medium);

  equation
    port.m_flow = -m_flow_in;
    port.h_outflow = h_outflow;
    port.Xi_outflow = X_outflow[1:Medium.nXi];
    port.C_outflow = zeros(Medium.nC);

    annotation (Documentation(info="<html>
<p>Prescribed one-port mass-flow boundary with the same input sign convention
as <code>MassFlowSource_h</code>. It deliberately has no internal pressure,
temperature or thermodynamic state. This avoids invalid IF97 trial states when
a normally closed relief branch carries zero flow or extracts fluid from the
connected system.</p>
</html>"));
  end MassFlowBoundary_NoState;

  model PRHR_HeatSink
    "Equivalent PRHR heat removal to the initially cold IRWST"
    parameter Integer nV(min=1)=1 "Number of connected hot-leg heat ports";
    parameter SI.ThermalConductance UA=2e5
      "Effective overall PRHR conductance";
    parameter SI.Temperature T_sink=322.04
      "Initial IRWST temperature";
    Modelica.Blocks.Interfaces.RealInput opening(min=0, max=1)
      "Equivalent PRHR isolation-valve opening"
      annotation (Placement(transformation(extent={{-20,-20},{20,20}},
        rotation=180,
        origin={120,0}), iconTransformation(extent={{-20,-20},{20,20}},
        rotation=180,
        origin={120,0})));

    TRANSFORM.HeatAndMassTransfer.Interfaces.HeatPort_State ports[nV]
      annotation (Placement(transformation(extent={{-110,-10},{-90,10}}),
        iconTransformation(extent={{-110,-10},{-90,10}})));
    SI.HeatFlowRate Q_removed
      "Positive heat removal from the primary coolant";

  equation
    for i in 1:nV loop
      ports[i].Q_flow =
        opening*UA/nV*noEvent(max(0, ports[i].T - T_sink));
    end for;
    Q_removed = sum(ports.Q_flow);

    annotation (
      defaultComponentName="PRHR",
      Icon(coordinateSystem(preserveAspectRatio=false), graphics={
        Rectangle(
          extent={{-100,100},{100,-100}},
          lineColor={0,127,255},
          fillColor={235,245,255},
          fillPattern=FillPattern.Solid,
          radius=12),
        Line(points={{-76,52},{-52,-52},{-26,52},{0,-52},{26,52},{52,-52},{76,52}},
          color={238,46,47},
          thickness=2),
        Line(points={{-86,-68},{86,-68}}, color={0,127,255}, thickness=3),
        Text(extent={{-90,94},{90,62}}, textColor={0,0,0}, textString="PRHR")}),
      Diagram(coordinateSystem(preserveAspectRatio=false)),
      Documentation(info="<html>
<p>First-stage AP1000 PRHR representation. The component removes heat from
the hot-leg control volumes through an effective conductance to the initial
IRWST temperature. It preserves the primary-system mass inventory and provides
a directly calibratable <code>Q_removed</code>.</p>
<p>This is an energy-path model, not yet a resolved natural-circulation loop.
The later model should add the PRHR inlet/outlet piping, buoyancy head, pressure
loss and distributed condensation/boiling heat transfer.</p>
</html>"));
  end PRHR_HeatSink;

  model SGTubeHeatTransfer_NoViscosity
    "Robust SG primary-side heat transfer without viscosity evaluation"
    import Modelica.Units.SI;

    extends
      TRANSFORM.Fluid.ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.PartialHeatTransfer_setQ_flows;

    parameter SI.CoefficientOfHeatTransfer alpha_nominal=3.7e4
      "Primary-side coefficient at nominal single-tube flow";
    parameter SI.CoefficientOfHeatTransfer alpha_min=500
      "Residual coefficient as circulation approaches zero";
    parameter SI.MassFlowRate m_flow_single_nominal=0.757
      "Nominal mass flow represented by one SG tube";
    parameter Real flowExponent(min=0)=0.8
      "Turbulent forced-convection flow exponent";
    parameter SI.MassFlowRate m_flow_regularization=1e-4
      "Regularization for flow reversal and zero flow";

  protected
    SI.MassFlowRate m_flow_abs_regularized[nHT];
    Real flowRatio[nHT];

  equation
    for i in 1:nHT loop
      // Avoid viscosity calls near phase-property limits during depressurization.
      m_flows[i] = vs[i]*Medium.density(states[i])*crossAreas[i];
      m_flow_abs_regularized[i] =
        sqrt(m_flows[i]^2 + m_flow_regularization^2);
      flowRatio[i] = noEvent(min(
        1,
        m_flow_abs_regularized[i]/m_flow_single_nominal));
      Res[i] = 0;
      Prs[i] = 0;
      for j in 1:nSurfaces loop
        alphas[i, j] = alpha_min + (alpha_nominal - alpha_min)*
          flowRatio[i]^flowExponent;
        Nus[i, j] = 0;
      end for;
    end for;

    annotation (Documentation(info="<html>
<p>This AP1000-specific steam-generator primary-side model replaces the
Reynolds/Prandtl property correlation with a calibrated mass-flow power law.
It avoids calls to dynamic viscosity when a depressurization transient drives
the primary fluid close to phase-property limits.</p>
</html>"));
  end SGTubeHeatTransfer_NoViscosity;

  model CoreHeatTransfer_NoViscosity
    "Single-phase two-region core heat transfer with nominal viscosity"
    extends
      TRANSFORM.Fluid.ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.PartialHeatTransfer_setQ_flows;

    parameter SI.DynamicViscosity mu_nominal=1.0e-4
      "Nominal primary-water viscosity used in Reynolds and Prandtl numbers";
    SI.Density ds[nHT]=Medium.density(states);
    SI.ThermalConductivity lambdas[nHT]=Medium.thermalConductivity(states);
    SI.SpecificHeatCapacity cps[nHT]=Medium.specificHeatCapacityCp(states);

    input SI.NusseltNumber Nus_lam[nHT,nSurfaces]=
      {{4.36 for j in 1:nSurfaces} for i in 1:nHT};
    input SI.NusseltNumber Nus_turb[nHT,nSurfaces]=
      {{TRANSFORM.HeatAndMassTransfer.ClosureRelations.HeatTransfer.Functions.SinglePhase.InternalFlow.Nu_DittusBoelter(
        Res[i],
        Prs[i]) for j in 1:nSurfaces} for i in 1:nHT};
    input SI.Length L_char[nHT,nSurfaces]=
      transpose({dimensions for i in 1:nSurfaces});
    input SI.ThermalConductivity lambda[nHT,nSurfaces]=
      transpose({lambdas for i in 1:nSurfaces});

  equation
    m_flows = vs .* ds .* crossAreas;
    Res = ds .* dimensions .* abs(vs) ./ mu_nominal;
    Prs = TRANSFORM.Math.smoothMax_exponential(
      0,
      mu_nominal .* cps ./ lambdas,
      1e-8);

    for i in 1:nHT loop
      for j in 1:nSurfaces loop
        Nus[i, j] = TRANSFORM.Math.spliceTanh(
          Nus_turb[i, j],
          Nus_lam[i, j],
          Res[i] - Re_center,
          Re_width);
      end for;
    end for;
    alphas = Nus .* lambda ./ L_char;
    annotation (
      defaultComponentName="heatTransfer",
      Icon(coordinateSystem(preserveAspectRatio=false), graphics={
        Rectangle(
          extent={{-100,100},{100,-100}},
          lineColor={28,108,200},
          fillColor={230,240,255},
          fillPattern=FillPattern.Solid,
          radius=12),
        Line(points={{-78,-58},{-52,58},{-24,-58},{4,58},{32,-58},{60,58},{82,-58}},
          color={238,46,47},
          thickness=2),
        Text(
          extent={{-90,92},{90,60}},
          textColor={0,0,0},
          textString="Core HT"),
        Text(
          extent={{-90,-62},{90,-90}},
          textColor={28,108,200},
          textString="mu_nom")}),
      Diagram(coordinateSystem(preserveAspectRatio=false)));
  end CoreHeatTransfer_NoViscosity;

  model TraceMassTransfer_NoViscosity
    "Ideal trace-mass boundary without Reynolds or Schmidt property calls"

    extends
      TRANSFORM.Fluid.ClosureRelations.MassTransfer.Models.DistributedPipe_TraceMass_1D_MultiTransferSurface.PartialMassTransfer_setC(
                               final flagIdeal=1);

  equation
    for i in 1:nMT loop
      m_flows[i] = vs[i]*Medium.density(states[i])*crossAreas[i];
      Res[i] = 0;
      Scs[i, :] = zeros(nC);
      for j in 1:nSurfaces loop
        Cs_wall[i, j, :] = Cs_fluid[i, :];
        alphasM[i, j, :] = Modelica.Constants.inf*ones(nC);
        Shs[i, j, :] = Modelica.Constants.inf*ones(nC);
      end for;
    end for;

    annotation (Documentation(info="<html>
<p>The standard ideal trace-mass model evaluates viscosity even when trace
mass transfer is disabled. This equivalent boundary model removes those
unused Reynolds and Schmidt calculations for low-density SBLOCA states.</p>
</html>"));
  end TraceMassTransfer_NoViscosity;

  model AP1000_SBLOCA "Nuclear steam supply system"
    import TRANSFORM;
    extends BaseClasses.Partial_SubSystem_A(
      redeclare package Medium = Modelica.Media.Water.StandardWater,
      allowFlowReversal=system.allowFlowReversal,
      redeclare replaceable CS_Default CS,
      redeclare replaceable ED_Default ED,
      port_a_nominal(
        p=data.p_shellSide,
        h=Medium.specificEnthalpy_pT(port_a_nominal.p, data.T_inlet_shell),
        m_flow=data.m_flow_shellSide_total),
      port_b_nominal(p=data.p_shellSide, h=data.h_vsat),
      redeclare HenryBGPlant.AP1000_SmallBreak_LOCA_Formula_test.Data.Data_CMT data);
    package Medium_PHTS = Modelica.Media.Water.StandardWater
      "Primary heat transport system medium" annotation (Dialog(enable=false));
    parameter Real breakLargeWeight(min=0, max=1)=max(0, min(1,
        (data.D_break - 0.1016)/(0.1524 - 0.1016)))
      "Weight for non-break-model 6-inch plant-response adjustments";
    TRANSFORM.Nuclear.CoreSubchannels.Regions_3 coreSubchannel(
      redeclare package Medium = Medium_PHTS,
      redeclare package Material_1 = Media.Solids.UO2,
      redeclare package Material_2 = Media.Solids.Helium,
      redeclare package Material_3 = Media.Solids.ZrNb_E125,
      redeclare model FlowModel =
          HenryBGPlant.TwoPhase_Developed_2Region_NumStable_Fast
          (use_mu_nominal=true),
      specifyPower=false,
      kineticDynamics=Modelica.Fluid.Types.Dynamics.FixedInitial,
      precursorDynamics=Modelica.Fluid.Types.Dynamics.FixedInitial,
      decayheatDynamics=Modelica.Fluid.Types.Dynamics.FixedInitial,
      fissionProductDynamics=Modelica.Fluid.Types.Dynamics.FixedInitial,
      exposeState_b=true,
      nParallel=data.nAssembly,
      redeclare model Geometry =
          Nuclear.ClosureRelations.Geometry.Models.CoreSubchannels.Assembly (
          nPins=data.nRodFuel_assembly,
          nPins_nonFuel=data.nRodNonFuel_assembly,
          width_FtoF_inner=data.sizeAssembly*data.pitch_fuelRod,
          length=data.length_fuel,
          angle=1.5707963267949,
          rs_outer={data.r_pellet_fuelRod,data.r_pellet_fuelRod + data.th_gap_fuelRod,
              data.r_outer_fuelRod}),
      Ts_start_1(displayUnit="K"),
      Ts_start_2(displayUnit="K"),
      Ts_start_3(displayUnit="K"),
      p_a_start(displayUnit="Pa") = data.p_nominal,
      p_b_start(displayUnit="Pa"),
      Ts_start(displayUnit="K"),
      T_a_start(displayUnit="K") = data.T_core_inlet_nominal,
      T_b_start(displayUnit="K") = data.T_core_outlet_nominal,
      m_flow_a_start=data.m_flow_nominal,
      Q_nominal=data.Q_total_th*(1 - breakLargeWeight*(1 - data.k_core_power_large)),
      redeclare model HeatTransfer =
          HenryBGPlant.AP1000_SmallBreak_LOCA_Formula_test.CoreHeatTransfer_NoViscosity,
      T_start_1=data.T_core_avg + 400,
      T_start_2=data.T_core_avg + 130,
      T_start_3=data.T_core_avg + 30,
      redeclare record Data_DH =
          TRANSFORM.Nuclear.ReactorKinetics.Data.DecayHeat.decayHeat_11_TRACEdefault,
      redeclare record Data_FP =
          TRANSFORM.Nuclear.ReactorKinetics.Data.FissionProducts.fissionProducts_TeIXe_U235,
      SigmaF_start=1,
      rho_input=CR_reactivity.y,
      Teffref_fuel=data.T_ref_fuel,
      Teffref_coolant=data.T_ref_coolant,
      toggle_ReactivityFP=false)
                             annotation (Placement(transformation(
          extent={{-7,-6},{7,6}},
          rotation=90,
          origin={-126,-68})));
    Fluid.Volumes.SimpleVolume    core_outletPlenum(
      redeclare package Medium = Medium_PHTS,
      redeclare model Geometry =
          Fluid.ClosureRelations.Geometry.Models.LumpedVolume.Cylinder (
          length=data.length_outlet_plenum,
          crossArea=data.crossArea_outlet_plenum,
          angle=1.5707963267949),
      p_start=data.p_nominal,
      T_start=data.T_core_outlet_nominal)    annotation (Placement(transformation(
          extent={{10,-10},{-10,10}},
          rotation=-90,
          origin={-126,-22})));
    Fluid.Pipes.GenericPipe_MultiTransferSurface
                            DownComer(
      redeclare package Medium = Medium_PHTS,
      energyDynamics=system.energyDynamics,
      momentumDynamics=system.momentumDynamics,
      p_a_start(displayUnit="Pa") = data.p_nominal,
      p_b_start(displayUnit="Pa"),
      T_a_start(displayUnit="K") = data.T_core_inlet_nominal,
      T_b_start(displayUnit="K"),
      m_flow_a_start=data.m_flow_nominal,
      redeclare model Geometry =
          TRANSFORM.Fluid.ClosureRelations.Geometry.Models.DistributedVolume_1D.StraightPipe
          (
          crossArea=data.crossArea_downcomer,
          length=data.length_downcomer,
          perimeter=data.perimeter_downcomer,
          angle=-1.5707963267949))           annotation (Placement(transformation(
          extent={{-6,6},{6,-6}},
          rotation=-90,
          origin={-102,-110})));
    Fluid.FittingsAndResistances.TeeJunctionVolume
                                              PressurizerHeader(
      redeclare package Medium = Medium_PHTS,
      V=1,
      p_start(displayUnit="Pa") = data.p_nominal,
      T_start(displayUnit="K") = data.T_core_outlet_nominal)
      annotation (Placement(transformation(extent={{-74,-6},{-66,2}})));
    TRANSFORM.Fluid.FittingsAndResistances.SpecifiedResistance res_coreOutlet(
        redeclare package Medium = Medium_PHTS,
      showName=false,                           R=1*p_units/data.m_flow_nominal)
      annotation (Placement(transformation(
          origin={-126,-46.5},
          extent={{-5.5,-5},{5.5,5}},
          rotation=90)));
    TRANSFORM.Fluid.FittingsAndResistances.SpecifiedResistance res_coreInlet(
        redeclare package Medium = Medium_PHTS,
      showName=false,                           R=1*p_units/data.m_flow_nominal)
      annotation (Placement(transformation(
          extent={{-5.5,-5},{5.5,5}},
          rotation=90,
          origin={-126,-88.5})));
    TRANSFORM.Fluid.FittingsAndResistances.SpecifiedResistance res_toHeader(
        redeclare package Medium = Medium_PHTS,
      showName=false,                           R=1*p_units/data.m_flow_nominal)
      annotation (Placement(transformation(
          extent={{5,-5},{-5,5}},
          rotation=180,
          origin={-88,-2})));
    // Pressurizer spray system is kept physically present but forced closed for SBLOCA debugging.
    // The closed block prevents the spray source from participating in the late-time nonlinear
    // pressure/enthalpy iterations while preserving a clear spray-system placeholder in the diagram.
    inner Fluid.System   system(
      m_flow_start=4712,
      p_start(displayUnit="MPa") = data.p_nominal,
      energyDynamics=Modelica.Fluid.Types.Dynamics.DynamicFreeInitial,
      T_start=565.15)
      annotation (Placement(transformation(extent={{104,108},{124,128}})));
    TRANSFORM.Fluid.FittingsAndResistances.SpecifiedResistance res_SGtubeOutlet(
        redeclare package Medium = Medium_PHTS, R=1*p_units/data.m_flow_nominal)
      annotation (Placement(transformation(
          origin={52,-38.5},
          extent={{5.5,-5},{-5.5,5}},
          rotation=180)));
    TRANSFORM.Fluid.FittingsAndResistances.SpecifiedResistance res_SGtubeInlet(
        redeclare package Medium = Medium_PHTS,
      showName=false,                           R=1*p_units/data.m_flow_nominal)
      annotation (Placement(transformation(
          origin={29.25,-77.25},
          extent={{4.75,-4.75},{-4.75,4.75}},
          rotation=0)));
    TRANSFORM.Fluid.FittingsAndResistances.SpecifiedResistance res_SGshellInlet(
        redeclare package Medium = Medium, R=1*p_units/data.m_flow_shellSide_total)
      annotation (Placement(transformation(
          origin={36,-24.5},
          extent={{-5.5,-5},{5.5,5}},
          rotation=0)));
    TRANSFORM.Fluid.FittingsAndResistances.SpecifiedResistance res_SGshellOutlet(
        redeclare package Medium = Medium, R=1*p_units/data.m_flow_shellSide_total)
      annotation (Placement(transformation(
          origin={18,-21.5},
          extent={{-5.5,-5},{5.5,5}},
          rotation=90)));
    Fluid.Volumes.SimpleVolume    SG_InletPlenum(
      redeclare package Medium = Medium_PHTS,
      p_start=data.p_nominal,
      T_start=data.T_core_outlet_nominal,
      redeclare model Geometry =
          Fluid.ClosureRelations.Geometry.Models.LumpedVolume.GenericVolume (V=1))
                                             annotation (Placement(transformation(
          extent={{-6,6},{6,-6}},
          rotation=0,
          origin={14,-77.25})));
    Fluid.Volumes.SimpleVolume    SG_OutletPlenum(
      redeclare package Medium = Medium_PHTS,
      p_start=data.p_nominal,
      T_start=data.T_core_inlet_nominal,
      redeclare model Geometry =
          Fluid.ClosureRelations.Geometry.Models.LumpedVolume.GenericVolume (V=1))
                                             annotation (Placement(transformation(
          extent={{-6,6},{6,-6}},
          rotation=-90,
          origin={62,-78})));
    Fluid.Volumes.MixingVolume downcomer_SG(
      redeclare package Medium = Medium,
      energyDynamics=system.energyDynamics,
      p_start=data.p_shellSide,
      T_start=data.T_inlet_shell,
      redeclare model Geometry =
          Fluid.ClosureRelations.Geometry.Models.LumpedVolume.GenericVolume (V=
              data.volume_SG_downcomer),
      nPorts_a=1,
      nPorts_b=1) annotation (Placement(transformation(
          extent={{6,6},{-6,-6}},
          rotation=180,
          origin={50,-24.5})));
    Fluid.Sensors.Temperature          T_Core_Inlet(redeclare package Medium =
          Modelica.Media.Water.StandardWater)
      annotation (Placement(transformation(extent={{-134,-86},{-142,-94}})));
    Fluid.Sensors.Temperature          T_Core_Outlet(redeclare package Medium =
          Modelica.Media.Water.StandardWater)
      annotation (Placement(transformation(extent={{-134,-50},{-142,-42}})));
    HenryBGPlant.AP1000_SmallBreak_LOCA_Formula_test.BaseClasses.RealExpression_NoName p_pressurizer(
      y=pressurizer.drum2Phase.p)
      "pressurizer pressure"
      annotation (Placement(transformation(extent={{-132,120},{-102,140}})));
    Fluid.Volumes.SimpleVolume core_inletPlenum(
      redeclare package Medium = Medium_PHTS,
      redeclare model Geometry =
          Fluid.ClosureRelations.Geometry.Models.LumpedVolume.Cylinder (
          length=data.length_inlet_plenum,
          crossArea=data.crossArea_inlet_plenum,
          angle=1.5707963267949),
      p_start(displayUnit="Pa") = data.p_nominal,
      T_start(displayUnit="K") = data.T_core_inlet_nominal) annotation (Placement(
          transformation(
          extent={{-8,8},{8,-8}},
          rotation=90,
          origin={-126,-106})));
    TRANSFORM.Fluid.FittingsAndResistances.SpecifiedResistance res_fromHeader(
        redeclare package Medium = Medium_PHTS,
      showName=false,                           R=1*p_units/data.m_flow_nominal)
      annotation (Placement(transformation(
          extent={{5,-5},{-5,5}},
          rotation=180,
          origin={-44,-2})));
    HeatExchangers.GenericDistributed_HX    steamGenerator(
      redeclare package Material_tubeWall = Media.Solids.Inconel690,
      energyDynamics={system.energyDynamics,system.energyDynamics,system.energyDynamics},
      exposeState_b_shell=true,
      exposeState_b_tube=true,
      redeclare package Medium_shell = Medium,
      redeclare package Medium_tube = Medium_PHTS,
        redeclare model HeatTransfer_shell =
          Fluid.ClosureRelations.HeatTransfer.Models.DistributedPipe_1D_MultiTransferSurface.Alphas_TwoPhase_3Region,
        redeclare model HeatTransfer_tube =
            SGTubeHeatTransfer_NoViscosity (
              alpha_nominal=data.alpha_SGtube_nominal,
              alpha_min=data.alpha_SGtube_min*(1 + breakLargeWeight*(data.k_SGtube_alpha_min_large - 1)),
              m_flow_single_nominal=data.m_flow_SGtube_single_nominal,
              flowExponent=data.SGtube_flowExponent),
      redeclare model FlowModel_tube =
          HenryBGPlant.TwoPhase_Developed_2Region_NumStable_Fast
          (  use_mu_nominal=true),
        tube(redeclare model TraceMassTransfer =
            TraceMassTransfer_NoViscosity),
        p_a_start_shell(displayUnit="bar") = data.p_shellSide,
      p_b_start_shell(displayUnit="bar"),
      Ts_start_shell(displayUnit="K"),
      T_a_start_shell(displayUnit="K"),
      T_b_start_shell(displayUnit="K"),
      use_Ts_start_shell=false,
      p_a_start_tube(displayUnit="Pa") = data.p_nominal,
      p_b_start_tube(displayUnit="Pa"),
      T_a_start_tube=data.T_core_outlet_nominal,
      T_b_start_tube=data.T_core_inlet_nominal,
      m_flow_a_start_tube=data.m_flow_nominal,
      nParallel=data.nSG,
      m_flow_a_start_shell=data.m_flow_shellSide_total,
      h_b_start_shell=data.h_vsat - 1e5,
      h_a_start_shell=data.h_inlet_shell,
      redeclare model Geometry =
          Fluid.ClosureRelations.Geometry.Models.DistributedVolume_1D.HeatExchanger.ShellAndTubeHX
          (
          nV=20,
          nR=3,
          D_o_shell=data.diameter_inner_lowerShell,
          length_shell=data.length_lowerShell,
          nTubes=data.nTubes,
          dimension_tube=data.diameter_inner_SGtube,
          length_tube=data.length_SGtube,
          th_wall=data.th_SGtube))                    annotation (Placement(
          transformation(
          extent={{13,11},{-13,-11}},
          rotation=-90,
          origin={34,-51})));

    Blocks.RealExpression CR_reactivity
      annotation (Placement(transformation(extent={{62,106},{88,124}})));
    HenryBGPlant.AP1000_SmallBreak_LOCA_Formula_test.BaseClasses.RealExpression_NoName Q_total(y=coreSubchannel.kinetics.Q_total)
      "total thermal power"
      annotation (Placement(transformation(extent={{-132,108},{-88,128}})));
    // Three intact cold legs are retained as one equivalent parallel branch.
    // The historical component name "coldleg" is kept for result-file
    // compatibility; it now represents only the intact 3-leg group.
    Fluid.Pipes.GenericPipe_MultiTransferSurface coldleg(
      nParallel=data.nParallel_coldleg_intact,
      redeclare package Medium = Medium_PHTS,
      p_a_start(displayUnit="Pa") = data.p_nominal,
      p_b_start(displayUnit="Pa"),
      T_a_start(displayUnit="K") = data.T_core_inlet_nominal,
      T_b_start(displayUnit="K"),
      m_flow_a_start=data.m_flow_coldleg_intact_start,
      exposeState_b=true,
      redeclare model Geometry =
          Fluid.ClosureRelations.Geometry.Models.DistributedVolume_1D.StraightPipe
          (
          dimension=data.dimension_coldleg,
          length=data.length_coldleg,
          nV=2)) annotation (Placement(transformation(
          extent={{8,8},{-8,-8}},
          rotation=0,
          origin={-16,-90})));
    // One physical cold leg containing the 2-inch break.
    Fluid.Pipes.GenericPipe_MultiTransferSurface coldlegBroken(
      nParallel=data.nParallel_coldleg_broken,
      redeclare package Medium = Medium_PHTS,
      p_a_start(displayUnit="Pa") = data.p_nominal,
      p_b_start(displayUnit="Pa"),
      T_a_start(displayUnit="K") = data.T_core_inlet_nominal,
      T_b_start(displayUnit="K"),
      m_flow_a_start=data.m_flow_coldleg_broken_start,
      exposeState_b=true,
      redeclare model Geometry =
          Fluid.ClosureRelations.Geometry.Models.DistributedVolume_1D.StraightPipe
          (
          dimension=data.dimension_coldleg,
          length=data.length_coldleg,
          nV=2)) annotation (Placement(transformation(
          extent={{6,6},{-6,-6}},
          rotation=0,
          origin={-12,-106})));
    Fluid.Pipes.GenericPipe_MultiTransferSurface hotLeg(
      nParallel=data.nParallel_hotleg,
      redeclare package Medium = Medium_PHTS,
      p_a_start(displayUnit="Pa") = data.p_nominal,
      p_b_start(displayUnit="Pa"),
      T_b_start(displayUnit="K"),
      m_flow_a_start=data.m_flow_nominal,
      redeclare model FlowModel =
          HenryBGPlant.TwoPhase_Developed_2Region_NumStable_Fast,
      use_HeatTransfer=true,
      exposeState_b=true,
      redeclare model Geometry =
          Fluid.ClosureRelations.Geometry.Models.DistributedVolume_1D.StraightPipe
          (
          dimension=data.dimension_hotleg,
          length=data.length_hotleg,
          nV=2),
      T_a_start(displayUnit="K") = data.T_core_outlet_nominal)
                 annotation (Placement(transformation(
          extent={{-6,-6},{6,6}},
          rotation=0,
          origin={-20,-2})));
    PRHR_HeatSink PRHR(
      nV=hotLeg.geometry.nV,
      UA=data.UA_PRHR,
      T_sink=data.T_IRWST_start)
      "Equivalent PRHR heat removal to the initially cold IRWST"
      annotation (Placement(transformation(extent={{-7.33339,-10},{14.6666,10}},
        origin={-2.66661,28})));
    Fluid.FittingsAndResistances.TeeJunctionVolume coldLegSplit(
      redeclare package Medium = Medium_PHTS,
      V=0.05,
      p_start=data.p_nominal,
      T_start=data.T_core_inlet_nominal)
      "Small physical split volume from the equivalent four-pump discharge" annotation (Placement(transformation(
      extent={{6,-6},{-6,6}},
      rotation=0,
      origin={22,-106})));
    Fluid.FittingsAndResistances.TeeJunctionVolume coldLegMerge(
      redeclare package Medium = Medium_PHTS,
      V=0.05,
      p_start=data.p_nominal,
      T_start=data.T_core_inlet_nominal,
      showName=true)
      "Small physical merge volume for the broken and intact cold-leg branches"  annotation (Placement(transformation(
      extent={{-6,6},{6,-6}},
      rotation=-90,
      origin={-38,-96})));
    Fluid.FittingsAndResistances.SpecifiedResistance res_coldLegBroken(
        redeclare package Medium = Medium_PHTS,
      showName=false,                           R=data.R_coldleg_broken)
      "Balancing resistance for the single broken cold leg"
      annotation (Placement(transformation(
          origin={6,-106},
          extent={{-5.5,-5},{5.5,5}},
          rotation=180)));
    Fluid.FittingsAndResistances.SpecifiedResistance res_coldLegIntact(
        redeclare package Medium = Medium_PHTS,
      showName=false,                           R=data.R_coldleg_intact)
      "Balancing resistance for the three intact cold legs"
      annotation (Placement(transformation(
          origin={6,-90},
          extent={{-5.5,-5},{5.5,5}},
          rotation=180)));
    Fluid.FittingsAndResistances.SpecifiedResistance res_hotLeg(redeclare
        package Medium =
                 Medium_PHTS,
      showName=false,         R=1*p_units/data.m_flow_nominal) annotation (
        Placement(transformation(
          origin={-6,-2},
          extent={{5.5,-5},{-5.5,5}},
          rotation=180)));

  protected
    final parameter SI.Pressure p_units = 1;
      //============================CMT=======================================
      // ===== CMT  =====

    // CMT  PBL
    // CMT.p_surface /ADS
    // coldBreak_Junction  IF97
    // CMT
  public
    Fluid.FittingsAndResistances.TeeJunctionVolume Mix_INJ_Junction(
      redeclare package Medium = Medium_PHTS,
      V=5,
      p_start=data.p_nominal,
      T_start=data.T_core_inlet_nominal) annotation (Placement(transformation(
          extent={{4,-4},{-4,4}},
          rotation=0,
          origin={-80,-96})));

    // One combined component represents both physical CMT trains. Its top port
    // uses one upstream cold-leg node as the representative PBL boundary.
    // Each hydraulic resistance below is the parallel equivalent of two trains.
    CMT_TwoPort CMT(
      redeclare package Medium = Medium_PHTS,
      A=data.crossArea_CMT_equiv,
      V0=0,
      p_start=data.p_CMT_top_start,
      level_start=data.length_CMT,
      T_start=data.T_CMT_start,
      massDynamics=Modelica.Fluid.Types.Dynamics.FixedInitial,
      use_fixed_h=true,
      C_CMT_pressure=data.C_CMT_pressure_equiv,
      dheight_bottom=data.dheight_CMT_to_DVI)
      annotation (Placement(transformation(
          extent={{-8,-8},{8,8}}, origin={-100,-34})));
    SpecifiedResistance_NoState CMT_PBL(
      redeclare package Medium = Medium_PHTS,
      R=data.R_CMT_PBL,
      dp_static=data.dp_CMT_PBL_static)
      annotation (Placement(transformation(
          extent={{-9,-9},{9,9}}, rotation=90, origin={-7,-63})));
    SpecifiedResistance_NoState CMT_InletDiffuser(
      redeclare package Medium = Medium_PHTS,
      R=data.R_CMT_inlet_diffuser)
      annotation (Placement(transformation(
          extent={{4,-4},{-4,4}}, rotation=90, origin={-100,-16})));
    CMTDischargePath_NoState CMT_OUT_Equivalent(
      redeclare package Medium = Medium_PHTS,
      dp_isolation_nominal=data.dp_CMT_nominal,
      m_flow_isolation_nominal=data.m_flow_CMT_isolationValve_nominal,
      R_injection=data.R_CMT_injection,
      R_CV016=data.R_CMT_check,
      R_CV017=data.R_CMT_check)
      annotation (Placement(transformation(
          extent={{-10.5,-8.5},{10.5,8.5}},
                                  rotation=-90, origin={-100,-61.5})));
    HenryBGPlant.AP1000_SmallBreak_LOCA_Formula_test.BaseClasses.RealExpression_NoName CMT_Level(
      y=CMT.level) "Equivalent CMT level"
      annotation (Placement(transformation(extent={{-148,78},{-118,98}})));
    HenryBGPlant.AP1000_SmallBreak_LOCA_Formula_test.BaseClasses.RealExpression_NoName CMT_MassFraction(
      y=CMT.liquidVolumeFraction)
      "Equivalent liquid-volume fraction used for ADS actuation"
      annotation (Placement(transformation(extent={{-148,66},{-118,86}})));
    HenryBGPlant.AP1000_SmallBreak_LOCA_Formula_test.BaseClasses.RealExpression_NoName ACC_MassFraction(
      y=ACC.massFraction)
      "Finite accumulator remaining-water fraction"
      annotation (Placement(transformation(extent={{-148,54},{-118,74}})));
    HenryBGPlant.AP1000_SmallBreak_LOCA_Formula_test.BaseClasses.RealExpression_NoName IRWST_AvailableDp(
      y=IRWST_Valve.port_a.p - IRWST_Valve.port_b.p)
      "IRWST重力压头相对DVI注入节点的可用压差";

    // ============================
    // ACC finite-inventory injection model
    // ============================
    // The two paper accumulators are represented by one equivalent component.
    // Water inventory is finite and nitrogen pressure follows a polytropic law.

    // CMT, ACC, and IRWST share one safety injection connection.
    // ports_b[1]: two-train equivalent CMT injection branch
    // ports_b[2]: ACC injection branch
    // ports_b[3]: IRWST gravity-injection branch
    // port_a    : common injection point to the original CMT_INJ_Junction
    TRANSFORM.Fluid.FittingsAndResistances.MultiPort SI_MultiPort(
      redeclare package Medium = Medium_PHTS, nPorts_b=3)
      annotation (Placement(transformation(
          extent={{-4,-8},{4,8}},
          rotation=90,
          origin={-80,-82})));

    Accumulator_Nitrogen ACC(
      redeclare package Medium = Medium_PHTS,
      nTanks=data.nACC_equiv,
      V_total_single=data.V_ACC_total_single,
      V_water_start_single=data.V_ACC_water_start_single,
      p_gas_start=data.p_ACC_start,
      T_water_start=data.T_ACC_start,
      n_polytropic=data.n_ACC_polytropic,
      dheight=data.dheight_ACC)
      annotation (Placement(transformation(
          extent={{-6,-6},{6,6}},
          rotation=0,
          origin={-80,-30})));

    ACCDischargePath_NoState ACC_Valve(
      redeclare package Medium = Medium_PHTS,
      dp_nominal=data.dp_ACC_nominal,
      m_flow_nominal=data.m_flow_ACC_nominal,
      dp_CV469_cracking=data.dp_ACC_CV469_cracking,
      dp_CV473_cracking=data.dp_ACC_CV473_cracking)
      annotation (Placement(transformation(
          extent={{-8,8},{8,-8}},
          rotation=-90,
          origin={-80,-60})));

    HenryBGPlant.FixedEnthalpyIRWST IRWST(
      redeclare package Medium = Medium_PHTS,
      A=data.A_IRWST,
      V0=0,
      p_start=data.p_IRWST_surface,
      p_surface=data.p_IRWST_surface,
      level_start=data.level_IRWST_start,
      T_start=data.T_IRWST_start,
      allowFlowReversal=false,
      dheight=data.dheight_IRWST)
      "Finite atmospheric IRWST inventory with gravity head"
      annotation (Placement(transformation(
          extent={{-6,-6},{6,6}},
          rotation=0,
          origin={-66,-32})));

    TRANSFORM.Fluid.Valves.ValveIncompressible IRWST_Valve(
      redeclare package Medium = Medium_PHTS,
      allowFlowReversal=false,
      checkValve=true,
      dp_nominal=data.dp_IRWST_nominal,
      m_flow_nominal=data.m_flow_IRWST_nominal,
      rho_nominal=Medium_PHTS.density(
        Medium_PHTS.setState_pT(
          data.p_IRWST_surface,
          data.T_IRWST_start)))
      "Equivalent parallel IRWST isolation and check-valve paths"
      annotation (Placement(transformation(
          extent={{-4,4},{4,-4}},
          rotation=-90,
          origin={-66,-54})));

  //=============================ADS4==================================
    TRANSFORM.Fluid.Valves.ValveCompressible ADS4_Valve(
      redeclare package Medium = Medium_PHTS,
      CvData=Modelica.Fluid.Types.CvTypes.Av,
      Av=data.Av_ADS4,
      allowFlowReversal=false,
      checkValve=true,
      dp_nominal=data.dp_ADS4_nominal,
      m_flow_nominal=data.m_flow_ADS4_nominal,
      p_nominal=data.p_nominal,
      filteredOpening=true,
      riseTime=data.ADS4_riseTime + breakLargeWeight*(data.ADS4_riseTime_large -
          data.ADS4_riseTime),
      leakageOpening=data.ADS4_leakageOpening + breakLargeWeight*(data.ADS4_leakageOpening_large
           - data.ADS4_leakageOpening)) annotation (Placement(transformation(
          extent={{-6,6},{6,-6}},
          rotation=90,
          origin={-30,48})));

    Modelica.Fluid.Sources.Boundary_pT containment_ADS_sink(
      redeclare package Medium = Medium_PHTS,
      p=101325,
      T=data.T_CMT_start,
      nPorts=1)
      annotation (Placement(transformation(
          extent={{6,-6},{-6,6}},
          rotation=90,
          origin={-30,80})));

    // CMT  actuatorBus.CMT_INJ_opening PBL
    Fluid.FittingsAndResistances.SpecifiedResistance res_downcomer(redeclare
        package Medium = Medium_PHTS,
      showName=false,                 R=1*p_units/data.m_flow_nominal)
      annotation (Placement(transformation(
          origin={-56,-96.5},
          extent={{-5.5,-5},{5.5,5}},
          rotation=180)));
    Fluid.Sensors.MassFlowRate massFlowRate(redeclare package Medium = Medium)
      annotation (Placement(transformation(extent={{-6,6},{6,-6}},
          rotation=90,
          origin={88,-6})));
    Fluid.Volumes.BoilerDrum drum(
      redeclare package Medium = Medium,
      p_vapor_start=data.p_shellSide,
      cp_wall=600,
      Twall_start=data.sat.Tsat,
      redeclare model Geometry =
          TRANSFORM.Fluid.ClosureRelations.Geometry.Models.TwoVolume_withLevel.Cylinder
          (
          length=data.length_upperShell,
          th_wall=data.th_shell,
          r_inner=data.r_outer_upperShell_eff),
      d_wall=7000)
      annotation (Placement(transformation(extent={{26,-10},{52,18}})));
    Fluid.FittingsAndResistances.SpecifiedResistance           res_SGshellOutlet1(
        redeclare package Medium = Medium, R=1*p_units/data.m_flow_shellSide_total)
      annotation (Placement(transformation(
          origin={80,14.5},
          extent={{5.5,-5},{-5.5,5}},
          rotation=180)));
    Fluid.Sensors.MassFlowRate massFlowRate1(redeclare package Medium = Medium)
      annotation (Placement(transformation(extent={{96,8},{108,20}})));
    TRANSFORM.Fluid.Valves.ValveLinear MSIV_Valve(
      redeclare package Medium = Medium,
      dp_nominal=1e3,
      m_flow_nominal=data.m_flow_shellSide_total)
      "Equivalent main steam isolation valve"
      annotation (Placement(transformation(extent={{112,8},{124,20}})));
    Fluid.Machines.Pump_SimpleMassFlow pump_SimpleMassFlow(
      redeclare package Medium = Medium,
      m_flow_nominal=data.m_flow_shellSide_total,
      use_input=true)                                 annotation (Placement(
          transformation(
          extent={{8,8},{-8,-8}},
          rotation=90,
          origin={66,-16})));
    TRANSFORM.Fluid.Machines.Pump_SimpleMassFlow pump_SimpleMassFlow1(redeclare
        package Medium = Medium,
      use_input=true,
      m_flow_nominal=data.m_flow_shellSide_total)
                                                 annotation (Placement(
          transformation(
          extent={{-10,10},{10,-10}},
          rotation=90,
          origin={88,-26})));
    HenryBGPlant.Pump_nParallel Pump(
      redeclare package Medium = Medium_PHTS,
      use_input=true,
      m_flow_single_nominal=data.m_flow_single_nominal,
      nParallel=data.nParallel_pump)
      annotation (Placement(transformation(extent={{56,-116},{36,-96}})));
    Modelica.Blocks.Routing.RealPassThrough RCP_flow_command
      "Read the requested RCP flow from the expandable actuator bus";
    HenryBGPlant.AP1000_SmallBreak_LOCA_Formula_test.BaseClasses.RealExpression_NoName RCP_flow_suction_limited(
      y=max(
        RCP_flow_command.y,
        data.RCP_suction_flow_floor_frac*data.m_flow_single_nominal)*noEvent(min(
        1,
        max(
          0,
          (SG_OutletPlenum.medium.p - data.p_RCP_suction_min)/
          data.dp_RCP_suction_band))))
      "Smoothly suppress prescribed RCP flow as suction pressure approaches vacuum"  annotation (Placement(transformation(
      extent={{22,-9},{-22,9}},
      rotation=0,
      origin={134,-89})));
    // ============================
    // Cold leg small break model
    // ============================

    Fluid.FittingsAndResistances.TeeJunctionVolume coldBreak_Junction(
      redeclare package Medium = Medium_PHTS,
      V=5,
      p_start=data.p_nominal,
      T_start=data.T_core_inlet_nominal)
      annotation (Placement(transformation(extent={{4,4},{-4,-4}},
          rotation=0,
          origin={-28,-106})));

    // The cold-leg junction now discharges exclusively through the HF-RBF break.
    HenryBGPlant.AP1000_SmallBreak_LOCA_Formula_test.BaseClasses.RealExpression_NoName coldLegBrokenFlowUpstream(
      y=coldlegBroken.port_a.m_flow)
      "Flow entering the single broken cold leg"
      annotation (Placement(transformation(extent={{-205,-108},{-175,-92}})));
    HenryBGPlant.AP1000_SmallBreak_LOCA_Formula_test.BaseClasses.RealExpression_NoName coldLegBrokenFlowToDowncomer(
      y=-coldBreak_Junction.port_2.m_flow)
      "Flow remaining in the broken leg after break discharge"
      annotation (Placement(transformation(extent={{-205,-130},{-175,-114}})));
    HenryBGPlant.AP1000_SmallBreak_LOCA_Formula_test.BaseClasses.RealExpression_NoName coldLegIntactFlowTotal(
      y=coldleg.port_a.m_flow)
      "Total flow through the three intact cold legs"
      annotation (Placement(transformation(extent={{-205,-78},{-175,-62}})));
    HenryBGPlant.AP1000_SmallBreak_LOCA_Formula_test.BaseClasses.RealExpression_NoName coldLegPerLegFlowDifference(
      y=coldleg.port_a.m_flow/data.nParallel_coldleg_intact +
        coldBreak_Junction.port_2.m_flow/data.nParallel_coldleg_broken)
      "Intact per-leg flow minus broken-leg downstream flow"
      annotation (Placement(transformation(extent={{-205,-90},{-175,-74}})));
    TRANSFORM.Fluid.Valves.ValveLinear pzrLiquidSurgeValve(
        redeclare package Medium = Medium_PHTS,
        allowFlowReversal=true,
      showName=false,
      dp_nominal=100000,
        m_flow_nominal=1e5) annotation (Placement(
          transformation(
          extent={{5,-5},{-5,5}},
          rotation=90,
          origin={-76,25})));
    TRANSFORM.Fluid.Valves.ValveLinear pzrVaporEqualizationValve(
        redeclare package Medium = Medium_PHTS,
        allowFlowReversal=true,
      showName=false,
      dp_nominal=100000,
        m_flow_nominal=2e4)
      "Vapor-space pressure communication after the liquid surge inventory is depleted"
      annotation (Placement(transformation(
          extent={{5,-5},{-5,5}},
          rotation=90,
          origin={-60,25})));
    TRANSFORM.Fluid.FittingsAndResistances.MultiPort pzrPhaseSelector(
      redeclare package Medium = Medium_PHTS,
      nPorts_b=2)
      "Combines the mutually complementary liquid and vapor pressurizer paths"
      annotation (Placement(transformation(
          extent={{-3,-7.5},{3,7.5}},
          rotation=90,
          origin={-68.5,9})));
    TRANSFORM.Fluid.Volumes.Pressurizer_withWall
                                   pressurizer(
      cp_wall=600,
      redeclare package Medium = Medium_PHTS,
      redeclare model BulkEvaporation =
          TRANSFORM.Fluid.Volumes.BaseClasses.BaseDrum.Evaporation.ConstantTimeDelay
          (tau=15),
      redeclare model BulkCondensation =
          TRANSFORM.Fluid.Volumes.BaseClasses.BaseDrum.Condensation.ConstantTimeDelay
          (tau=15),
      redeclare model MassTransfer_VL =
          TRANSFORM.Fluid.Volumes.BaseClasses.BaseDrum.PhaseInterface.ConstantMassTransportCoefficient
          (alphaD0=0.001),
      redeclare model HeatTransfer_VL =
          TRANSFORM.Fluid.Volumes.BaseClasses.BaseDrum.PhaseInterface.ConstantHeatTransferCoefficient
          (alpha0=100),
      redeclare model HeatTransfer_WL =
          TRANSFORM.Fluid.Volumes.BaseClasses.BaseDrum.HeatTransfer.ConstantHeatTransferCoefficient,
      redeclare model HeatTransfer_WV =
          TRANSFORM.Fluid.Volumes.BaseClasses.BaseDrum.HeatTransfer.ConstantHeatTransferCoefficient,
      redeclare model DrumType =
          TRANSFORM.Fluid.Volumes.BaseClasses.BaseDrum.DrumTypes.SimpleCylinder
          ( r_1=0.5*data.dimension_pzr, h_1=data.length_pzr),
      V_wall=Modelica.Constants.pi*((0.5*data.dimension_pzr + data.th_pzr)^2 - (0.5
          *data.dimension_pzr)^2)*data.length_pzr,
      rho_wall=7000,
      Vfrac_liquid_start=data.Vfrac_liquid_pzr,
      p_start(displayUnit="Pa") = data.p_nominal)
      annotation (Placement(transformation(extent={{-82,36},{-70,50}})));

    TRANSFORM.HeatAndMassTransfer.BoundaryConditions.Heat.Temperature
                                                            Temp_walLiquid(T=data.T_core_avg)
      annotation (Placement(transformation(extent={{-48,39},{-56,47}})));
    TRANSFORM.HeatAndMassTransfer.BoundaryConditions.Heat.HeatFlow
                                                         liquidHeater(use_port=true)
                annotation (Placement(transformation(extent={{-96,32},{-90,38}})));
    Modelica.Blocks.Sources.Constant vaporHeaterSource(k=0)
      annotation (Placement(transformation(extent={{-108,42},{-99,51}})));
    TRANSFORM.HeatAndMassTransfer.BoundaryConditions.Heat.HeatFlow
                                                         vaporHeater(use_port=true)
                annotation (Placement(transformation(extent={{-96,44},{-90,50}})));
    Modelica.Fluid.Sources.MassFlowSource_h spray(
      h=400e3,
      m_flow=0,
      redeclare package Medium = Medium_PHTS,
      use_m_flow_in=false,
      nPorts=1)
      annotation (Placement(transformation(extent={{-4,-4},{4,4}},
          rotation=-90,
          origin={-84,80})));
    TRANSFORM.Fluid.Valves.ValveLinear PZR_sprayBlockValve(
      redeclare package Medium = Medium_PHTS,
      showName=false,
      dp_nominal=100000,
      m_flow_nominal=1e-3)
      "Numerically closed isolation valve for the pressurizer spray line"
      annotation (Placement(transformation(
          extent={{-4,4},{4,-4}},
          rotation=-90,
          origin={-84,63})));
    Modelica.Blocks.Sources.Constant PZR_spray_closed(k=1e-6)
      "Near-zero command signal: keep pressurizer spray valve numerically closed without singular zero opening"
      annotation (Placement(transformation(extent={{-104,59},{-96,68}})));
    TRANSFORM.Fluid.Valves.ValveCompressible ADS123_Valve(
      redeclare package Medium = Medium_PHTS,
      showName=false,
      CvData=Modelica.Fluid.Types.CvTypes.Av,
      Av=data.Av_ADS123,
      allowFlowReversal=false,
      checkValve=true,
      p_nominal=data.p_nominal,
      dp_nominal=data.dp_ADS123_nominal,
      m_flow_nominal=data.m_flow_ADS123_valve_nominal,
      filteredOpening=true,
      riseTime=10,
      leakageOpening=1e-5)
      annotation (Placement(transformation(extent={{4,-4},{-4,4}},
          rotation=-90,
          origin={-70,64})));
    Modelica.Fluid.Sources.Boundary_pT IRWST_ADS_sink(
      redeclare package Medium = Medium_PHTS,
      p=data.p_IRWST_surface,
      T=data.T_IRWST_start,
      nPorts=1)
      "Low-pressure sink for ADS-1/2/3 discharge"
      annotation (Placement(transformation(
          extent={{5,-5},{-5,5}},
          rotation=90,
          origin={-70,80})));
    final parameter SI.Mass pzr_m_liquid_initial=data.V_water_pzr_nominal*
        Medium_PHTS.bubbleDensity(Medium_PHTS.setSat_p(data.p_nominal));
    HenryBGPlant.AP1000_SmallBreak_LOCA_Formula_test.BaseClasses.RealExpression_NoName pzrLiquidInventoryFraction(
      y=noEvent(pressurizer.drum2Phase.m_liquid/pzr_m_liquid_initial))
      annotation (Placement(transformation(extent={{-205,96},{-175,112}})));
    HenryBGPlant.AP1000_SmallBreak_LOCA_Formula_test.BaseClasses.RealExpression_NoName pzrLiquidGuardRaw(
      y=noEvent(max(0, min(1,
        (pzrLiquidInventoryFraction.y - data.pzr_liquid_guard_close_frac)/
        (data.pzr_liquid_guard_open_frac - data.pzr_liquid_guard_close_frac)))))
      annotation (Placement(transformation(extent={{-205,82},{-175,98}})));
    HenryBGPlant.AP1000_SmallBreak_LOCA_Formula_test.BaseClasses.RealExpression_NoName pzrLiquidSurgeOpening(
      y=pzrLiquidGuardRaw.y*pzrLiquidGuardRaw.y*
        (3 - 2*pzrLiquidGuardRaw.y))
      annotation (Placement(transformation(extent={{-120,18},{-90,34}})));
    HenryBGPlant.AP1000_SmallBreak_LOCA_Formula_test.BaseClasses.RealExpression_NoName pzrVaporGuardRaw(
      y=noEvent(max(0, min(1,
        (data.pzr_vapor_guard_open_frac - pzrLiquidInventoryFraction.y)/
        (data.pzr_vapor_guard_open_frac - data.pzr_vapor_guard_full_frac)))))
      annotation (Placement(transformation(extent={{-205,68},{-175,84}})));
    HenryBGPlant.AP1000_SmallBreak_LOCA_Formula_test.BaseClasses.RealExpression_NoName pzrVaporEqualizationOpening(
      y=pzrVaporGuardRaw.y*pzrVaporGuardRaw.y*
        (3 - 2*pzrVaporGuardRaw.y))
      annotation (Placement(transformation(extent={{-120,7},{-90,23}})));
    HenryBGPlant.H1970_TimeResponse_Formula.AdaptiveH1Break breakmodel(
      redeclare package Medium = Medium_PHTS,
      diameter=data.D_break,
      length=data.L_break,
      K_entry=data.K_break,
      epsilon=data.epsilon_break,
      Cd=data.Cd_break,
      m_flow_offset=data.m_flow_offset_break,
      p_down=101325,
      limitInputs=true) annotation (Placement(transformation(rotation=0, extent
            ={{-84,-164},{-60,-140}})));
  equation

    connect(coreSubchannel.port_a, res_coreInlet.port_b)
      annotation (Line(points={{-126,-75},{-126,-84.65}},
                                                        color={0,127,255}));
    connect(PressurizerHeader.port_1, res_toHeader.port_b)
      annotation (Line(points={{-74,-2},{-84.5,-2}}, color={0,127,255}));
    // Pressurizer spray system closed for this SBLOCA debug configuration.
    connect(PressurizerHeader.port_2, res_fromHeader.port_a)
      annotation (Line(points={{-66,-2},{-47.5,-2}}, color={0,127,255}));
    connect(coreSubchannel.port_b, res_coreOutlet.port_a)
      annotation (Line(points={{-126,-61},{-126,-50.35}},
                                                        color={0,127,255}));
    connect(core_outletPlenum.port_a, res_coreOutlet.port_b)
      annotation (Line(points={{-126,-28},{-126,-42.65}},
                                                       color={0,127,255}));
    connect(res_coreInlet.port_a, core_inletPlenum.port_b)
      annotation (Line(points={{-126,-92.35},{-126,-101.2}}, color={0,127,255}));
    connect(core_outletPlenum.port_b, res_toHeader.port_a) annotation (Line(
          points={{-126,-16},{-126,-2},{-91.5,-2}},color={0,127,255}));
    connect(res_fromHeader.port_b, hotLeg.port_a)
      annotation (Line(points={{-40.5,-2},{-26,-2}},color={0,127,255}));
    connect(res_SGshellOutlet1.port_a, drum.steamPort) annotation (Line(points={{76.15,
            14.5},{52,14.5},{52,14.64},{48.1,14.64}},
                                        color={0,127,255}));
    connect(drum.riserPort, res_SGshellOutlet.port_b) annotation (Line(points={{29.9,
            -7.2},{29.9,-10},{18,-10},{18,-17.65}},  color={0,127,255}));
    connect(pump_SimpleMassFlow.port_a, drum.downcomerPort)
      annotation (Line(points={{66,-8},{66,-7.2},{48.1,-7.2}},
                                                        color={0,127,255}));
    connect(massFlowRate.port_b, drum.feedwaterPort)
      annotation (Line(points={{88,0},{88,4},{52,4}},     color={0,127,255}));
    connect(res_SGshellOutlet1.port_b, massFlowRate1.port_a) annotation (Line(
          points={{83.85,14.5},{84.925,14.5},{84.925,14},{96,14}},
                                                   color={0,127,255}));
    connect(massFlowRate1.port_b, MSIV_Valve.port_a)
      annotation (Line(points={{108,14},{112,14}}, color={0,127,255}));
    connect(MSIV_Valve.port_b, port_b) annotation (Line(points={{124,14},{128,14},
            {128,40},{122,40}}, color={0,127,255}));
    connect(actuatorBus.MSIV_opening, MSIV_Valve.opening);
    connect(massFlowRate.port_a, pump_SimpleMassFlow1.port_b)
      annotation (Line(points={{88,-12},{88,-16}},color={0,127,255}));
    connect(pump_SimpleMassFlow1.port_a, port_a)
      annotation (Line(points={{88,-36},{88,-40},{120,-40}},
                                                    color={0,127,255}));
    connect(SG_InletPlenum.port_b, res_SGtubeInlet.port_b) annotation (Line(
          points={{17.6,-77.25},{25.925,-77.25}},                        color={0,
            127,255}));
    connect(downcomer_SG.port_a[1], res_SGshellInlet.port_b) annotation (Line(
          points={{46.4,-24.5},{39.85,-24.5}},        color={0,127,255}));
    connect(res_SGshellInlet.port_a, steamGenerator.port_a_shell) annotation (
        Line(points={{32.15,-24.5},{32.15,-24},{28.94,-24},{28.94,-38}},
                                                                    color={0,127,255}));
    connect(SG_OutletPlenum.port_a, res_SGtubeOutlet.port_b) annotation (Line(
          points={{62,-74.4},{62,-38.5},{55.85,-38.5}},                  color={0,
            127,255}));
    connect(steamGenerator.port_b_tube, res_SGtubeOutlet.port_a) annotation (Line(
          points={{34,-38},{42.075,-38},{42.075,-38.5},{48.15,-38.5}},
                                                                     color={0,127,
            255}));
    connect(res_hotLeg.port_b, SG_InletPlenum.port_a) annotation (Line(points={{-2.15,
            -2},{4,-2},{4,-77.25},{10.4,-77.25}},                   color={0,127,255}));
    connect(T_Core_Inlet.port, res_coreInlet.port_b) annotation (Line(points={{-138,
            -86},{-134,-86},{-134,-84.65},{-126,-84.65}},
                                                       color={0,127,255}));
    connect(SG_OutletPlenum.port_b, Pump.port_a) annotation (Line(points={{62,-81.6},
            {62,-106},{56,-106}}, color={0,127,255}));
    connect(Pump.port_b, coldLegSplit.port_1)
      annotation (Line(points={{36,-106},{28,-106}}, color={0,127,255}));
    connect(coldLegSplit.port_2, res_coldLegBroken.port_a)
      annotation (Line(points={{16,-106},{9.85,-106}},
        color={0,127,255}));
    connect(res_coldLegBroken.port_b, coldlegBroken.port_a)
      annotation (Line(points={{2.15,-106},{-6,-106}},  color={0,127,255}));
    connect(coldlegBroken.port_b, coldBreak_Junction.port_1)
      annotation (Line(points={{-18,-106},{-24,-106}},
        color={0,127,255}));
    connect(coldLegSplit.port_3, res_coldLegIntact.port_a)
      annotation (Line(points={{22,-100},{22,-90},{9.85,-90}},
        color={0,127,255}));
    connect(res_coldLegIntact.port_b, coldleg.port_a)
      annotation (Line(points={{2.15,-90},{-8,-90}},  color={0,127,255}));

    connect(Mix_INJ_Junction.port_2, DownComer.port_a) annotation (Line(points={{-84,-96},
            {-102,-96},{-102,-104}},     color={0,127,255}));
    connect(coldleg.port_b, coldLegMerge.port_1)
      annotation (Line(points={{-24,-90},{-38,-90}},
        color={0,127,255}));
    connect(coldBreak_Junction.port_2, coldLegMerge.port_2)
      annotation (Line(points={{-32,-106},{-38,-106},{-38,-102}},
        color={0,127,255}));
    connect(coldLegMerge.port_3, res_downcomer.port_a)
      annotation (Line(points={{-44,-96},{-48,-96},{-48,-96.5},{-52.15,-96.5}},
        color={0,127,255}));
    connect(steamGenerator.port_a_tube, res_SGtubeInlet.port_a) annotation (Line(
          points={{34,-64},{34,-78},{32.575,-78},{32.575,-77.25}},
                                                          color={0,127,255}));
    connect(coldBreak_Junction.port_3, breakmodel.port_b) annotation (Line(
          points={{-28,-110},{-28,-151.76},{-61.65,-151.76}}, color={0,127,255}));
    connect(Mix_INJ_Junction.port_1, res_downcomer.port_b) annotation (Line(
          points={{-76,-96},{-62.925,-96},{-62.925,-96.5},{-59.85,-96.5}},
                                                                     color={0,127,
            255}));

    connect(Temp_walLiquid.port,pressurizer. heatTransfer_wall)
      annotation (Line(points={{-56,43},{-70,43}},          color={191,0,0}));
    connect(pressurizer.surgePort,pzrLiquidSurgeValve.port_a)
      annotation (Line(points={{-76,36},{-76,30}},   color={0,127,255}));
    connect(vaporHeater.port,pressurizer. vaporHeater) annotation (Line(points={{-90,47},
            {-85,47},{-85,45.8},{-82,45.8}},     color={191,0,0}));
    connect(liquidHeater.port,pressurizer. liquidHeater) annotation (Line(points={{-90,35},
            {-88,35},{-88,38},{-82,38},{-82,40.2}},          color={191,0,0}));
    connect(PZR_sprayBlockValve.port_b,pressurizer. sprayPort) annotation (Line(points={{-84,59},
            {-84,52.5},{-79.6,52.5},{-79.6,50}},
                                            color={0,127,255}));
    connect(pressurizer.reliefPort, ADS123_Valve.port_a)
      annotation (Line(points={{-72.4,50},{-72.4,56},{-70,56},{-70,60}},
        color={0,127,255}));
    connect(ADS123_Valve.port_b, IRWST_ADS_sink.ports[1])
      annotation (Line(points={{-70,68},{-70,75}},
        color={0,127,255}));
    connect(vaporHeaterSource.y,vaporHeater. Q_flow_ext) annotation (Line(points={{-98.55,
            46.5},{-98.55,47},{-94.2,47}},                 color={0,0,127}));
    connect(PZR_spray_closed.y, PZR_sprayBlockValve.opening)
      annotation (Line(points={{-95.6,63.5},{-88,63.5},{-88,63},{-87.2,63}},
                                                       color={0,0,127}));
    connect(pzrLiquidSurgeValve.port_b, pzrPhaseSelector.ports_b[1])
      annotation (Line(points={{-76,20},{-76,12},{-67.75,12}},
        color={0,127,255}));
    connect(pressurizer.reliefPort, pzrVaporEqualizationValve.port_a)
      annotation (Line(points={{-72.4,50},{-60,50},{-60,30}},
        color={0,127,255}));
    connect(pzrVaporEqualizationValve.port_b, pzrPhaseSelector.ports_b[2])
      annotation (Line(points={{-60,20},{-60,12},{-69.25,12}},
        color={0,127,255}));
    connect(pzrPhaseSelector.port_a, PressurizerHeader.port_3)
      annotation (Line(points={{-68.5,6},{-68.5,4},{-70,4},{-70,2}},
                                                  color={0,127,255}));
    connect(hotLeg.port_b, res_hotLeg.port_a)
      annotation (Line(points={{-14,-2},{-9.85,-2}},color={0,127,255}));
    connect(hotLeg.heatPorts[:, 1], PRHR.ports)
      annotation (Line(points={{-20,1},{-20,28},{-10,28}},
        color={191,0,0}));
    connect(actuatorBus.PRHR_opening, PRHR.opening)
      annotation (Line(points={{30.1,100.1},{30.1,100},{148,100},{148,28},{14.2,
            28}},
        color={111,216,99}, pattern=LinePattern.Dash, thickness=0.5));
    connect(containment_ADS_sink.ports[1], ADS4_Valve.port_b)
      annotation (Line(points={{-30,74},{-30,54}},
                                                 color={0,127,255}));
    connect(SI_MultiPort.port_a, Mix_INJ_Junction.port_3)
      annotation (Line(points={{-80,-86},{-80,-92}}, color={0,127,255}));
    connect(ACC.port, ACC_Valve.port_a)
      annotation (Line(points={{-80,-36},{-80,-50}}, color={0,127,255}));
    connect(actuatorBus.ACC_opening, ACC_Valve.opening);
    connect(ACC_Valve.port_b, SI_MultiPort.ports_b[2]) annotation (Line(points={{-80,-58},
            {-80,-78}},                  color={0,127,255}));
    connect(IRWST.port, IRWST_Valve.port_a)
      annotation (Line(points={{-66,-37.04},{-66,-50}},
                                                     color={0,127,255}));
    connect(IRWST_Valve.port_b, SI_MultiPort.ports_b[3])
      annotation (Line(points={{-66,-58},{-66,-78},{-81.0667,-78}},
        color={0,127,255}));
    connect(res_SGshellOutlet.port_a, steamGenerator.port_b_shell) annotation (
        Line(points={{18,-25.35},{18,-64},{28.94,-64}}, color={0,127,255}));
    connect(downcomer_SG.port_b[1], pump_SimpleMassFlow.port_b) annotation (Line(
          points={{53.6,-24.5},{53.6,-24},{66,-24}}, color={0,127,255}));
    connect(actuatorBus.FWpump_m_flow, pump_SimpleMassFlow1.in_m_flow)
      annotation (Line(
        points={{30.1,100.1},{148,100.1},{148,-26},{95.3,-26}},
        color={111,216,99},
        pattern=LinePattern.Dash,
        thickness=0.5));
    connect(RCP_flow_suction_limited.y, Pump.in_m_flow) annotation (Line(
        points={{109.8,-89},{109.8,-90},{46,-90},{46,-98.7}},
        color={111,216,99},
        pattern=LinePattern.Dash,
        thickness=0.5));
    connect(actuatorBus.SGpump_m_flow, pump_SimpleMassFlow.in_m_flow) annotation (
       Line(
        points={{30.1,100.1},{30.1,100},{148,100},{148,-16},{71.84,-16}},
        color={111,216,99},
        pattern=LinePattern.Dash,
        thickness=0.5));
    connect(actuatorBus.reactivity_ControlRod, CR_reactivity.u) annotation (Line(
        points={{30.1,100.1},{59.4,100.1},{59.4,115}},
        color={111,216,99},
        pattern=LinePattern.Dash,
        thickness=0.5));

    connect(actuatorBus.ADS123_relief_opening, ADS123_Valve.opening) annotation (Line(
        points={{30.1,100.1},{-56,100.1},{-56,64},{-66.8,64}},
        color={111,216,99},
        pattern=LinePattern.Dash,
        thickness=0.5));
    connect(actuatorBus.ADS4_relief_opening, ADS4_Valve.opening) annotation (Line(
        points={{30.1,100.1},{148,100.1},{148,48},{-25.2,48}},
        color={111,216,99},
        pattern=LinePattern.Dash,
        thickness=0.5));
    connect(actuatorBus.coldBreak_opening, breakmodel.opening) annotation (Line(
        points={{30.1,100.1},{30.1,100},{-158,100},{-158,-152},{-82.65,-152}},
        color={111,216,99},
        pattern=LinePattern.Dash,
        thickness=0.5));

    connect(sensorBus.p_pressurizer, p_pressurizer.y) annotation (Line(
        points={{-29.9,100.1},{-29.9,130},{-100.5,130}},
        color={239,82,82},
        pattern=LinePattern.Dash,
        thickness=0.5));
    connect(sensorBus.Q_total, Q_total.y) annotation (Line(
        points={{-29.9,100.1},{-30,100.1},{-30,118},{-85.8,118}},
        color={239,82,82},
        pattern=LinePattern.Dash,
        thickness=0.5));
    connect(sensorBus.T_Core_Inlet, T_Core_Inlet.T) annotation (Line(
        points={{-29.9,100.1},{-150,100.1},{-150,-90},{-140.4,-90}},
        color={239,82,82},
        pattern=LinePattern.Dash,
        thickness=0.5));
    connect(sensorBus.T_Core_Outlet, T_Core_Outlet.T) annotation (Line(
        points={{-29.9,100.1},{-150,100.1},{-150,-46},{-140.4,-46}},
        color={239,82,82},
        pattern=LinePattern.Dash,
        thickness=0.5));
    connect(sensorBus.CMT_Level, CMT_Level.y) annotation (Line(
        points={{-29.9,100.1},{-110,100.1},{-110,88},{-116.5,88}},
        color={239,82,82},
        pattern=LinePattern.Dash,
             thickness=0.5));
    connect(sensorBus.CMT_MassFraction, CMT_MassFraction.y)
      annotation (Line(points={{-29.9,100.1},{-110,100.1},{-110,76},{-116.5,76}},
        color={239,82,82}, pattern=LinePattern.Dash, thickness=0.5));
    connect(sensorBus.ACC_MassFraction, ACC_MassFraction.y)
      annotation (Line(points={{-29.9,100.1},{-110,100.1},{-110,64},{-116.5,64}},
        color={239,82,82}, pattern=LinePattern.Dash, thickness=0.5));
    connect(sensorBus.IRWST_available_dp, IRWST_AvailableDp.y);
    connect(sensorBus.m_flow_boilerDrum, massFlowRate1.m_flow) annotation (Line(
        points={{-29.9,100.1},{156,100.1},{156,26},{102,26},{102,16.16}},
        color={239,82,82},
        pattern=LinePattern.Dash,
        thickness=0.5));
    connect(sensorBus.m_flow_feedWater, massFlowRate.m_flow) annotation (Line(
        points={{-29.9,100.1},{156,100.1},{156,-6},{90.16,-6}},
        color={239,82,82},
        pattern=LinePattern.Dash,
        thickness=0.5));
    connect(spray.ports[1], PZR_sprayBlockValve.port_a)
      annotation (Line(points={{-84,76},{-84,67}}, color={0,127,255}));
    connect(ADS4_Valve.port_a, hotLeg.port_a) annotation (Line(points={{-30,42},{-30,
            -2},{-26,-2}},                          color={0,127,255}));
    connect(pzrLiquidSurgeValve.opening, pzrLiquidSurgeOpening.y) annotation (
        Line(points={{-80,25},{-82,25},{-82,26},{-88.5,26}}, color={0,0,127}));
    connect(pzrVaporEqualizationValve.opening, pzrVaporEqualizationOpening.y)
      annotation (Line(points={{-64,25},{-64,24},{-70,24},{-70,14},{-88.5,14},{-88.5,
            15}}, color={0,0,127}));
    connect(actuatorBus.Q_flow_liquidHeater, liquidHeater.Q_flow_ext) annotation (
       Line(
        points={{30.1,100.1},{-158,100.1},{-158,35},{-94.2,35}},
        color={111,216,99},
        pattern=LinePattern.Dash,
        thickness=0.5));
    connect(actuatorBus.RCPpump_m_flow, RCP_flow_command.u);
    connect(DownComer.port_b, core_inletPlenum.port_a) annotation (Line(points={{-102,
            -116},{-102,-124},{-126,-124},{-126,-110.8}}, color={0,127,255}));
    connect(actuatorBus.IRWST_opening, IRWST_Valve.opening) annotation (Line(
        points={{30.1,100.1},{22,100.1},{22,100},{-158,100},{-158,-54},{-69.2,-54}},
        color={111,216,99},
        pattern=LinePattern.Dash,
        thickness=0.5));

    connect(T_Core_Outlet.port, res_coreOutlet.port_a) annotation (Line(points={{-138,
            -50},{-132,-50},{-132,-50.35},{-126,-50.35}}, color={0,127,255}));

    connect(CMT.port_bottom, CMT_OUT_Equivalent.port_a)
      annotation (Line(points={{-100,-42},{-100,-51}}, color={0,127,255}));
    connect(CMT_OUT_Equivalent.port_b, SI_MultiPort.ports_b[1]) annotation (
        Line(points={{-100,-72},{-100,-78},{-78.9333,-78}},
                                                         color={0,127,255}));
    connect(CMT_InletDiffuser.port_b, CMT.port_top)
      annotation (Line(points={{-100,-20},{-100,-26}}, color={0,127,255}));
    connect(CMT_PBL.port_a, coldlegBroken.port_a) annotation (Line(points={{-7,-72},
            {-4,-72},{-4,-106},{-6,-106}},      color={0,127,255}));
    connect(CMT_PBL.port_b, CMT_InletDiffuser.port_a) annotation (Line(points={{-7,-54},
            {-7,-12},{-100,-12}},          color={0,127,255}));
    connect(actuatorBus.CMT_INJ_opening, CMT_OUT_Equivalent.opening)
      annotation (Line(
        points={{30.1,100.1},{30.1,100},{-158,100},{-158,-61.5},{-91.5,-61.5}},
        color={111,216,99},
        pattern=LinePattern.Dash,
        thickness=0.5));

    annotation (
      defaultComponentName="PHS",
      Diagram(coordinateSystem(preserveAspectRatio=false, extent={{-240,-160},{160,
              140}})),
      Icon(coordinateSystem(extent={{-240,-160},{160,140}}), graphics={
          Text(
            extent={{-94,82},{94,74}},
            lineColor={0,0,0},
            lineThickness=1,
            fillColor={255,255,237},
            fillPattern=FillPattern.Solid,
            textString="AP1000 Primary Loop"),
          Rectangle(
            extent={{-0.492602,1.39701},{17.9804,-1.39699}},
            lineColor={0,0,0},
            origin={-28.0196,32.603},
            rotation=180,
            fillColor={230,0,0},
            fillPattern=FillPattern.HorizontalCylinder),
          Rectangle(
            extent={{0.9,1.1334},{12.3937,-1.1334}},
            lineColor={0,0,0},
            origin={-45.8666,30.3395},
            rotation=90,
            fillColor={230,0,0},
            fillPattern=FillPattern.HorizontalCylinder),
          Rectangle(
            extent={{-1.81827,5.40665},{66.3684,-5.40665}},
            lineColor={0,0,0},
            origin={-22.5933,-44.1817},
            rotation=90,
            fillColor={240,215,26},
            fillPattern=FillPattern.HorizontalCylinder),
          Rectangle(
            extent={{-1.54667,5},{56.453,-5}},
            lineColor={0,0,0},
            origin={-26.453,41},
            rotation=0,
            fillColor={230,0,0},
            fillPattern=FillPattern.HorizontalCylinder),
          Rectangle(
            extent={{-1.28,5},{46.7196,-5}},
            lineColor={0,0,0},
            origin={-16.7196,-41},
            rotation=0,
            fillColor={240,215,26},
            fillPattern=FillPattern.HorizontalCylinder),
          Polygon(
            points={{-2,38},{-6,34},{10,34},{6,38},{-2,38}},
            lineColor={0,0,255},
            pattern=LinePattern.None,
            fillColor={0,0,0},
            fillPattern=FillPattern.VerticalCylinder),
          Ellipse(
            extent={{-4,48},{8,36}},
            lineColor={0,0,0},
            fillPattern=FillPattern.Sphere,
            fillColor={0,100,199}),
          Polygon(
            points={{0,45},{0,39},{4,42},{0,45}},
            lineColor={0,0,0},
            pattern=LinePattern.None,
            fillPattern=FillPattern.HorizontalCylinder,
            fillColor={255,255,255}),
          Rectangle(
            extent={{-57,64},{-35,41}},
            lineColor={0,0,0},
            fillColor={175,175,175},
            fillPattern=FillPattern.Solid),
          Rectangle(
            extent={{-55,61},{-38,51}},
            pattern=LinePattern.None,
            fillColor={255,255,255},
            fillPattern=FillPattern.Solid,
            lineColor={0,0,0}),
          Rectangle(
            extent={{-55,51},{-38,43}},
            fillColor={0,128,255},
            fillPattern=FillPattern.Solid,
            pattern=LinePattern.None),
          Rectangle(
            extent={{-1.17337,6},{42.8266,-6}},
            lineColor={0,0,0},
            origin={-22,3.17337},
            rotation=90,
            fillColor={230,0,0},
            fillPattern=FillPattern.HorizontalCylinder),
          Ellipse(
            extent={{-46,-24},{2,-32}},
            lineColor={0,0,0},
            fillPattern=FillPattern.HorizontalCylinder,
            fillColor={240,215,26}),
          Ellipse(
            extent={{-46,16},{2,8}},
            lineColor={0,0,0},
            fillPattern=FillPattern.HorizontalCylinder,
            fillColor={230,0,0}),
          Rectangle(
            extent={{-46,12},{2,-28}},
            lineColor={0,0,0},
            fillColor={200,0,0},
            fillPattern=FillPattern.Solid),
          Rectangle(
            extent={{-40,12},{-38,-28}},
            lineColor={0,0,0},
            fillColor={135,135,135},
            fillPattern=FillPattern.Solid),
          Rectangle(
            extent={{-32,12},{-30,-28}},
            lineColor={0,0,0},
            fillColor={135,135,135},
            fillPattern=FillPattern.Solid),
          Rectangle(
            extent={{-24,12},{-22,-28}},
            lineColor={0,0,0},
            fillColor={135,135,135},
            fillPattern=FillPattern.Solid),
          Rectangle(
            extent={{-16,12},{-14,-28}},
            lineColor={0,0,0},
            fillColor={135,135,135},
            fillPattern=FillPattern.Solid),
          Rectangle(
            extent={{-8,12},{-6,-28}},
            lineColor={0,0,0},
            fillColor={135,135,135},
            fillPattern=FillPattern.Solid),
          Line(points={{-58,48},{-50,48},{-52,46},{-50,44},{-58,44}}, color={0,0,0}),
          Rectangle(
            extent={{-13,4},{13,-4}},
            lineColor={0,0,0},
            fillPattern=FillPattern.HorizontalCylinder,
            fillColor={230,0,0},
            origin={28,33},
            rotation=-90),
          Rectangle(
            extent={{-20,3},{20,-3}},
            lineColor={0,0,0},
            fillColor={95,95,95},
            fillPattern=FillPattern.Forward,
            origin={35,0},
            rotation=-90),
          Rectangle(
            extent={{-20,4},{20,-4}},
            lineColor={0,0,0},
            fillPattern=FillPattern.HorizontalCylinder,
            fillColor={0,128,255},
            origin={42,0},
            rotation=-90),
          Rectangle(
            extent={{-0.693333,3.99999},{25.307,-4}},
            lineColor={0,0,0},
            origin={28,-45.307},
            rotation=90,
            fillColor={240,215,26},
            fillPattern=FillPattern.HorizontalCylinder),
          Rectangle(
            extent={{38,46},{76,34}},
            lineColor={0,0,0},
            fillColor={66,200,200},
            fillPattern=FillPattern.HorizontalCylinder),
          Rectangle(
            extent={{-13,4},{13,-4}},
            lineColor={0,0,0},
            fillColor={66,200,200},
            fillPattern=FillPattern.HorizontalCylinder,
            origin={42,33},
            rotation=90),
          Rectangle(
            extent={{-15,6},{15,-6}},
            lineColor={0,0,0},
            fillPattern=FillPattern.HorizontalCylinder,
            fillColor={0,0,255},
            origin={61,-40},
            rotation=360),
          Rectangle(
            extent={{-13,4},{13,-4}},
            lineColor={0,0,0},
            fillPattern=FillPattern.HorizontalCylinder,
            fillColor={0,0,255},
            origin={42,-33},
            rotation=-90),
          Rectangle(
            extent={{-20,4},{20,-4}},
            lineColor={0,0,0},
            fillPattern=FillPattern.HorizontalCylinder,
            fillColor={255,136,0},
            origin={28,0},
            rotation=-90)}),
      experiment(
        StopTime=10000,
        __Dymola_NumberOfIntervals=100,
        __Dymola_Algorithm="Esdirk45a"));
  end AP1000_SBLOCA;



  model CS_SBLOCA_Stage2
    extends BaseClasses.Partial_ControlSystem;

    import Modelica.Units.SI;

    Data.Data_CMT data
      annotation (Placement(transformation(extent={{-10,-90},{10,-70}})));

    // ============================================================
    // Enable switches
    // ============================================================
    parameter Boolean use_CR_control = true;
    parameter Boolean use_SGpump_control = true;
    parameter Boolean use_PZRheater_control = false;
    parameter Boolean use_SG_coastdown=false
      "Enable SG recirculation-pump coastdown after S signal";
    parameter Boolean use_FW_isolation=true
      "Enable gradual feedwater reduction after S signal";

    // ============================================================
    // Accident timing
    // ============================================================
    parameter SI.Time t_break = 400
      "Cold leg break opening time";
    parameter SI.Time FW_close_time = 120
      "Equivalent feedwater coastdown time used by the verified baseline";
    parameter Real FW_flow_frac_min=0
      "Minimum feedwater-flow fraction after the equivalent isolation ramp";
    parameter SI.Time break_open_time = 1
      "Near-instantaneous break opening used by the RELAP5 accident setup";
    parameter SI.Time CMT_delay_after_S = 15
      "CMT isolation-valve actuation delay after the S signal from the paper";
    parameter SI.Time CMT_open_time = 1
      "CMT isolation-valve opening time";
    parameter SI.Time PRHR_delay_after_S = 15
      "PRHR isolation-valve actuation delay after the S signal from the paper";
    parameter SI.Time PRHR_open_time = 20
      "Equivalent PRHR isolation-valve opening time";
    parameter SI.Time ADS1_low_level_delay=32
      "Delay from the CMT 67.5% low-1 signal to ADS-1 actuation";
    parameter Boolean use_S_time_debug=false
      "Use a time-triggered S signal while the stable break model is being calibrated";
    parameter SI.Time t_S_debug=650
      "Debug S-signal time; disable use_S_time_debug for pressure-only actuation";

    parameter SI.Time RCP_delay_after_S = 6
      "RCP coastdown delay after the S signal from the paper";

    parameter SI.Time FW_delay_after_S = 2.0
      "Feedwater isolation delay after S signal";

    parameter Boolean use_MS_isolation=true
      "Enable main steam isolation on the low pressurizer-pressure signal";
    parameter SI.Time MSIV_delay_after_low_PZR=6
      "Delay from the low pressurizer-pressure signal to the start of MSIV closure";
    parameter SI.Time MSIV_close_time=5
      "Equivalent mechanical travel time from fully open to the minimum opening";
    parameter Real MSIV_opening_min(min=0, max=1)=0.0002
      "Small residual opening retained to avoid a numerically hard steam-side disconnection";

    parameter SI.Time coastdown_tau = 20
      "RCP coastdown time constant";
    parameter Real RCP_flow_frac_min=0.15
      "Residual forced-flow fraction retained by the current simplified pump model";
    parameter SI.Time SG_coastdown_time=60
      "Secondary-side recirculation pump ramp time after S signal";

    // ============================================================
    // Protection setpoints
    // ============================================================
    parameter SI.Pressure p_trip=12.41e6
      "Low pressurizer pressure reactor trip setpoint";
    parameter SI.Time trip_delay=2
      "Reactor trip delay after the low pressurizer-pressure signal";
    parameter SI.Pressure p_S=11.72e6
      "Low pressurizer pressure S-signal setpoint from the paper";

    // ============================================================
    // Steady-state biases
    // ============================================================
    parameter Real reactivity_bias = 1.85e-3;
    parameter SI.MassFlowRate SGpump_bias =
        2.5*data.m_flow_shellSide_total;
    parameter SI.MassFlowRate FWpump_bias =
        data.m_flow_shellSide_total;
    parameter SI.HeatFlowRate PZRheater_bias = 5e4;

    // ============================================================
    // Setpoints
    // ============================================================
    parameter SI.Power Q_set = data.Q_total_th;
    parameter SI.Temperature Tavg_set =
        0.5*(data.T_core_inlet_nominal + data.T_core_outlet_nominal);
    parameter SI.Pressure p_pzr_set = data.p_nominal;

    // ============================================================
    // Controller gains
    // ============================================================
    parameter Real K_CR = 2e-3;
    parameter Real K_SG = 40;
    parameter Real K_PZRheater = 0.5;

    // ============================================================
    // Output limits
    // ============================================================
    parameter Real reactivity_min = -0.08;
    parameter Real reactivity_max = 3.2e-3;

    parameter Real shutdown_reactivity = -0.03
      "Negative reactivity insertion after reactor trip";
    parameter SI.Time shutdown_reactivity_ramp_time = 0
      "Time used to ramp the post-trip reactivity insertion; zero preserves the original step insertion";

    parameter SI.MassFlowRate SGpump_min =
        1.5*data.m_flow_shellSide_total;

    parameter SI.MassFlowRate SGpump_max =
        3.0*data.m_flow_shellSide_total;

    parameter SI.MassFlowRate FWpump_min = 0;
    parameter SI.MassFlowRate FWpump_max =
        1.5*data.m_flow_shellSide_total;

    parameter SI.HeatFlowRate PZRheater_min = 0;
    parameter SI.HeatFlowRate PZRheater_max = 1.5e6;
    // ============================
    // ADS simplified depressurization model
    // ============================
    // ADS-1/2/3 equivalent path:
    //   pressurizer relief/vapor space -> ADS123_Valve -> res_ADS123 -> IRWST_ADS_sink
    // ADS-4 equivalent path:
    //   hot leg -> ADS4_Valve -> res_ADS4 -> containment_ADS_sink
    // The time trigger is only for debugging before the CMT level logic is fully calibrated.
    parameter Boolean use_ADS_time_debug=false
      "Use time trigger to debug ADS before final CMT level triggering";
    parameter SI.Time t_ADS123_debug=650
      "Debug opening time for ADS-1/2/3 equivalent valve";
    parameter SI.Time t_ADS4_debug=760
      "Debug opening time for ADS-4 equivalent valve";
    parameter SI.Time ADS_open_time=5
      "Opening ramp time for each equivalent ADS stage";
    parameter SI.Time ADS4_open_time=30
      "Opening ramp time for the equivalent ADS-4 path";
    parameter SI.Time ADS2_delay_after_ADS1=148
      "ADS-2 actuation delay after ADS-1";
    parameter SI.Time ADS3_delay_after_ADS2=20
      "ADS-3 actuation delay after ADS-2";
    parameter SI.Time ADS4_delay_after_ADS3=149
      "Minimum ADS-3 operating time before ADS-4 is permitted";
    parameter Boolean use_ADS4_physical=true
      "Enable the CMT-inventory and ADS-3-delay ADS-4 trigger";
    parameter Boolean use_IRWST_time_debug=false
      "Open only the IRWST isolation path at a prescribed debug time";
    parameter SI.Time t_IRWST_debug=1300
      "IRWST-only debug opening time";
    parameter Boolean use_IRWST_pressure_driven=true
      "安全信号后打开IRWST隔离通路，由止回阀两侧压差决定实际注入时刻";
    parameter SI.Time IRWST_delay_after_ADS4=315
      "旧定时模式中ADS-4动作到IRWST通路开启的延迟，仅用于回归对照";
    parameter SI.Time IRWST_open_time=60
      "Opening ramp for the equivalent IRWST gravity-injection path";

    // ============================================================
    // Local measured inputs
    // ============================================================
    Modelica.Blocks.Routing.RealPassThrough Q_total_bus
      "Read Q_total from sensorBus"
      annotation (Placement(transformation(extent={{-72,70},{-52,90}})));

    Modelica.Blocks.Routing.RealPassThrough T_Core_Inlet_bus
      "Read core inlet temperature from sensorBus"
      annotation (Placement(transformation(extent={{-72,52},{-52,72}})));

    Modelica.Blocks.Routing.RealPassThrough T_Core_Outlet_bus
      "Read core outlet temperature from sensorBus"
      annotation (Placement(transformation(extent={{-72,34},{-52,54}})));

    Modelica.Blocks.Routing.RealPassThrough p_pressurizer_bus
      "Read pressurizer pressure from sensorBus"
      annotation (Placement(transformation(extent={{-72,16},{-52,36}})));

    Modelica.Blocks.Routing.RealPassThrough CMT_level_bus
      "Read CMT level from sensorBus"
      annotation (Placement(transformation(extent={{-72,-2},{-52,18}})));
    Modelica.Blocks.Routing.RealPassThrough CMT_mass_frac_bus
      "Read robust CMT remaining-mass fraction from sensorBus"
      annotation (Placement(transformation(extent={{-72,-20},{-52,0}})));
    Modelica.Blocks.Routing.RealPassThrough ACC_mass_frac_bus
      "Read finite ACC remaining-mass fraction from sensorBus"
      annotation (Placement(transformation(extent={{-72,-38},{-52,-18}})));
    Modelica.Blocks.Routing.RealPassThrough IRWST_available_dp_bus
      "读取IRWST出口相对DVI注入节点的可用压差";
    // ============================================================
    // Internal signals
    // ============================================================
    Modelica.Blocks.Sources.RealExpression Tavg_meas(
      y=0.5*(T_Core_Inlet_bus.y + T_Core_Outlet_bus.y))
      annotation (Placement(transformation(extent={{-36,42},{-16,58}})));

    Boolean breakSignal;
    discrete Boolean trip_low_pressure_signal(start=false, fixed=true);
    discrete Boolean tripSignal(start=false, fixed=true);
    discrete Boolean S_signal(start=false, fixed=true);

    discrete SI.Time t_trip_low_pressure_actual(start=1e99, fixed=true);
    discrete SI.Time t_trip_actual(start=1e99, fixed=true);
    discrete SI.Time t_S_actual(start=1e99, fixed=true);
    discrete Boolean ACC_signal(start=false, fixed=true);
    discrete SI.Time t_ACC_actual(start=1e99, fixed=true);
    discrete Boolean ADS1_signal(start=false, fixed=true);
    discrete SI.Time t_ADS1_actual(start=1e99, fixed=true);
    discrete Boolean ADS1_low_level_signal(start=false, fixed=true);
    discrete SI.Time t_ADS1_low_level(start=1e99, fixed=true);
    discrete Boolean ADS4_signal(start=false, fixed=true);
    discrete SI.Time t_ADS4_actual(start=1e99, fixed=true);
    discrete Boolean IRWST_pressure_signal(start=false, fixed=true)
      "IRWST可用压差首次转正后锁存";
    discrete SI.Time t_IRWST_pressure_actual(start=1e99, fixed=true)
      "IRWST压力驱动条件首次满足时刻";

    SI.Time time_after_S;
    SI.Time time_after_trip_low_pressure;
    Real ADS123_mass_frac_effective(min=0, max=1)
      " ADS123  CMT ";
    Real ADS4_mass_frac_effective(min=0, max=1)
      " ADS4  CMT ";
    SI.Time ADS2_delay_after_ADS1_effective
      " ADS-2  ADS-1 ";
    SI.Time ADS3_delay_after_ADS2_effective
      " ADS-3  ADS-2 ";
    SI.Time ADS4_delay_after_ADS3_effective
      " ADS-4  ADS-3 ";
    SI.Time IRWST_delay_after_ADS4_effective
      " IRWST  ADS-4 ";
    parameter SI.Time break_open_time_effective=break_open_time
      "Common cold-leg break opening time for every break diameter";

    // ============================================================
    // Command expressions
    // ============================================================

    Modelica.Blocks.Sources.RealExpression coldBreak_opening_cmd(y=if time <
          t_break then 0 else min(1, (time - t_break)/break_open_time_effective))
      annotation (Placement(transformation(extent={{20,76},{42,92}})));

    Modelica.Blocks.Sources.RealExpression reactivity_cmd(
      y=if tripSignal then
          (if shutdown_reactivity_ramp_time <= 0 then
             shutdown_reactivity
           else
             max(shutdown_reactivity,
               reactivity_bias + (shutdown_reactivity - reactivity_bias)*
               min(1, (time - t_trip_actual)/shutdown_reactivity_ramp_time)))
        else
          min(
            reactivity_max,
            max(
              1.50e-3,
              reactivity_bias
              + (if use_CR_control then
                   K_CR*(Q_set - Q_total_bus.y)/Q_set
                 else
                   0))))
      annotation (Placement(transformation(extent={{20,64},{42,80}})));

    Modelica.Blocks.Sources.RealExpression SGpump_cmd(
      y=if S_signal and use_SG_coastdown then
          SGpump_bias*(1 - 0.8*min(1, time_after_S/SG_coastdown_time))
        else
          min(
            SGpump_max,
            max(
              SGpump_min,
              SGpump_bias
              + (if use_SGpump_control then
                   K_SG*(Tavg_meas.y - Tavg_set)
                 else
                   0))))
      annotation (Placement(transformation(extent={{20,52},{42,68}})));

    Modelica.Blocks.Sources.RealExpression FWpump_cmd(y=if
          use_FW_isolation and S_signal and
          time_after_S >= FW_delay_after_S then FWpump_bias*(1 -
          (1 - FW_flow_frac_min)*min(1, (time_after_S -
          FW_delay_after_S)/FW_close_time)) else min(FWpump_max,
          max(FWpump_min, FWpump_bias)))
      annotation (Placement(transformation(extent={{20,40},{42,56}})));

    Modelica.Blocks.Sources.RealExpression MSIV_opening_cmd(
      y=if use_MS_isolation and trip_low_pressure_signal and
          time_after_trip_low_pressure >= MSIV_delay_after_low_PZR then
          MSIV_opening_min + (1 - MSIV_opening_min)*max(0,
            1 - (time_after_trip_low_pressure - MSIV_delay_after_low_PZR)/
              MSIV_close_time)
        else 1)
      "MSIV starts closing 6 s after the low pressurizer-pressure signal";

    Modelica.Blocks.Sources.RealExpression RCPpump_cmd(y=if S_signal and
          time_after_S >= RCP_delay_after_S then data.m_flow_single_nominal*max(
          RCP_flow_frac_min, exp(-(time_after_S - RCP_delay_after_S)/coastdown_tau))
           else data.m_flow_single_nominal)
      annotation (Placement(transformation(extent={{20,28},{42,44}})));

    Modelica.Blocks.Sources.RealExpression PZRheater_cmd(
      y=if S_signal then
          0
        else
          min(
            PZRheater_max,
            max(
              PZRheater_min,
              PZRheater_bias
              + (if use_PZRheater_control and p_pressurizer_bus.y < p_pzr_set then
                   K_PZRheater*(p_pzr_set - p_pressurizer_bus.y)
                 else
                   0))))
      annotation (Placement(transformation(extent={{20,16},{42,32}})));

    parameter Real CMT_opening_before_ADS1(min=0, max=1)=1
      "CMT outlet isolation valves are fully open after the safety-signal ramp";
    parameter Real CMT_opening_max=1
      "Fully open CMT injection path after ADS-1 depressurization begins";
    Modelica.Blocks.Sources.RealExpression CMT_INJ_opening_cmd(
      y=if not S_signal or time_after_S < CMT_delay_after_S then
          0
        else
          (if ADS1_signal then CMT_opening_max else CMT_opening_before_ADS1)*
          noEvent(min(1, max(0,
            (time_after_S - CMT_delay_after_S)/CMT_open_time))))
      "CMT injection valves remain open after actuation; flow ends hydraulically or by inventory depletion"
      annotation (Placement(transformation(extent={{20,8},{42,24}})));

    Modelica.Blocks.Sources.RealExpression PRHR_opening_cmd(
      y=if not S_signal or time_after_S < PRHR_delay_after_S then
          0
        else
          min(1, (time_after_S - PRHR_delay_after_S)/PRHR_open_time))
      annotation (Placement(transformation(extent={{20,-4},{42,12}})));

    Modelica.Blocks.Sources.RealExpression ACC_opening_cmd(
      y=if ACC_signal then 1 else 0)
      "Accumulator path opens without additional delay at the 4.83 MPa permissive";

    Modelica.Blocks.Sources.RealExpression ADS123_relief_opening_cmd(
      y=noEvent(
          if use_ADS_time_debug and S_signal and time >= t_ADS123_debug then
            (1.0/3.0)*(
              min(1, (time - t_ADS123_debug)/ADS_open_time) +
              min(1, max(0, (time - t_ADS123_debug -
                ADS2_delay_after_ADS1_effective)/ADS_open_time)) +
              min(1, max(0, (time - t_ADS123_debug -
                ADS2_delay_after_ADS1_effective - ADS3_delay_after_ADS2_effective)/
                ADS_open_time)))
          else if ADS1_signal then
            (1.0/3.0)*(
              min(1, (time - t_ADS1_actual)/ADS_open_time) +
              min(1, max(0, (time - t_ADS1_actual -
                ADS2_delay_after_ADS1_effective)/ADS_open_time)) +
              min(1, max(0, (time - t_ADS1_actual -
                ADS2_delay_after_ADS1_effective - ADS3_delay_after_ADS2_effective)/
                ADS_open_time)))
          else 0))
      "Staged ADS-1/2/3 equivalent valve opening"
      annotation (Placement(transformation(extent={{20,-36},{42,-20}})));
    Modelica.Blocks.Sources.RealExpression ADS4_opening_cmd(
      y=if ADS4_signal then
          noEvent(min(1, max(0, (time - t_ADS4_actual)/ADS4_open_time)))
        else 0)
      "ADS-4 valve opening after both inventory and ADS-3 delay permissives"
      annotation (Placement(transformation(extent={{20,-48},{42,-32}})));
    Modelica.Blocks.Sources.RealExpression IRWST_opening_cmd(
      y=if use_IRWST_time_debug and time >= t_IRWST_debug then
          noEvent(min(1, max(0, (time - t_IRWST_debug)/IRWST_open_time)))
        else if use_IRWST_pressure_driven and IRWST_pressure_signal then
          noEvent(min(1, max(0,
            (time - t_IRWST_pressure_actual)/IRWST_open_time)))
        else if not use_IRWST_pressure_driven and ADS4_signal and
            time >= t_ADS4_actual + IRWST_delay_after_ADS4_effective then
          noEvent(min(1, max(0,
            (time - t_ADS4_actual - IRWST_delay_after_ADS4_effective)/IRWST_open_time)))
        else 0)
      "IRWST隔离通路；默认由安全信号开启，实际注入由止回阀压差决定"
      annotation (Placement(transformation(extent={{20,-60},{42,-44}})));

  equation
    // Sensor bus connections
    connect(sensorBus.Q_total, Q_total_bus.u)
      annotation (Line(points={{-29.9,-99.9},{-84,-99.9},{-84,80},{-74,80}},
        color={255,204,51}, pattern=LinePattern.Dash));
    connect(sensorBus.T_Core_Inlet, T_Core_Inlet_bus.u)
      annotation (Line(points={{-29.9,-99.9},{-84,-99.9},{-84,62},{-74,62}},
        color={255,204,51}, pattern=LinePattern.Dash));
    connect(sensorBus.T_Core_Outlet, T_Core_Outlet_bus.u)
      annotation (Line(points={{-29.9,-99.9},{-84,-99.9},{-84,44},{-74,44}},
        color={255,204,51}, pattern=LinePattern.Dash));
    connect(sensorBus.p_pressurizer, p_pressurizer_bus.u)
      annotation (Line(points={{-29.9,-99.9},{-84,-99.9},{-84,26},{-74,26}},
        color={255,204,51}, pattern=LinePattern.Dash));
    connect(sensorBus.CMT_Level, CMT_level_bus.u)
      annotation (Line(points={{-29.9,-99.9},{-50,-99.9},{-50,8},{-74,8}},
                                                  color={255,204,51},
        pattern=LinePattern.Dash));
    connect(sensorBus.CMT_MassFraction, CMT_mass_frac_bus.u)
      annotation (Line(points={{-29.9,-99.9},{-74,-99.9},{-74,-10}},
        color={255,204,51}, pattern=LinePattern.Dash));
    connect(sensorBus.ACC_MassFraction, ACC_mass_frac_bus.u)
      annotation (Line(points={{-29.9,-99.9},{-74,-99.9},{-74,-28}},
        color={255,204,51}, pattern=LinePattern.Dash));
    connect(sensorBus.IRWST_available_dp, IRWST_available_dp_bus.u);
    // Accident logic
    breakSignal = time >= t_break;

    when breakSignal and not pre(trip_low_pressure_signal) and
        (p_pressurizer_bus.y <= p_trip or
         (use_S_time_debug and time >= t_S_debug)) then
      trip_low_pressure_signal = true;
      t_trip_low_pressure_actual = time;
    end when;

    when not pre(tripSignal) and trip_low_pressure_signal and
        time >= t_trip_low_pressure_actual + trip_delay then
      tripSignal = true;
      t_trip_actual = time;
    end when;

    when breakSignal and
        (p_pressurizer_bus.y <= p_S or (use_S_time_debug and time >= t_S_debug)) then
      S_signal = true;
      t_S_actual = time;
    end when;

    when breakSignal and not pre(ACC_signal) and
        p_pressurizer_bus.y <= data.p_ACC_injection_start then
      ACC_signal = true;
      t_ACC_actual = time;
    end when;

    when S_signal and not pre(ADS1_low_level_signal) and
        CMT_mass_frac_bus.y <= ADS123_mass_frac_effective then
      ADS1_low_level_signal = true;
      t_ADS1_low_level = time;
    end when;

    when not pre(ADS1_signal) and S_signal and ADS1_low_level_signal and
        time >= t_ADS1_low_level + ADS1_low_level_delay then
      ADS1_signal = true;
      t_ADS1_actual = time;
    end when;

    when not pre(ADS4_signal) and S_signal and (
        (use_ADS4_physical and ADS1_signal and
         time >= t_ADS1_actual + ADS2_delay_after_ADS1_effective +
           ADS3_delay_after_ADS2_effective + ADS4_delay_after_ADS3_effective and
         CMT_mass_frac_bus.y <= ADS4_mass_frac_effective) or
        (use_ADS_time_debug and time >= t_ADS4_debug)) then
      ADS4_signal = true;
      t_ADS4_actual = time;
    end when;

    when not pre(IRWST_pressure_signal) and use_IRWST_pressure_driven and
        ADS4_signal and IRWST_available_dp_bus.y >= 0 then
      IRWST_pressure_signal = true;
      t_IRWST_pressure_actual = time;
    end when;

    time_after_S = if S_signal then time - t_S_actual else 0;
    time_after_trip_low_pressure = if trip_low_pressure_signal then
      time - t_trip_low_pressure_actual else 0;
    ADS123_mass_frac_effective = data.ADS123_mass_frac;
    ADS4_mass_frac_effective = data.ADS4_mass_frac;
    ADS2_delay_after_ADS1_effective = ADS2_delay_after_ADS1;
    ADS3_delay_after_ADS2_effective = ADS3_delay_after_ADS2;
    ADS4_delay_after_ADS3_effective = ADS4_delay_after_ADS3;
    IRWST_delay_after_ADS4_effective = IRWST_delay_after_ADS4;

    // Actuator bus connections
    connect(coldBreak_opening_cmd.y, actuatorBus.coldBreak_opening)
      annotation (Line(points={{43.1,84},{90,84},{90,-99.9},{30.1,-99.9}},
        color={0,0,127}, pattern=LinePattern.Dash));
    connect(reactivity_cmd.y, actuatorBus.reactivity_ControlRod)
      annotation (Line(points={{43.1,72},{90,72},{90,-99.9},{30.1,-99.9}},
        color={0,0,127}, pattern=LinePattern.Dash));
    connect(SGpump_cmd.y, actuatorBus.SGpump_m_flow)
      annotation (Line(points={{43.1,60},{90,60},{90,-99.9},{30.1,-99.9}},
        color={0,0,127}, pattern=LinePattern.Dash));
    connect(FWpump_cmd.y, actuatorBus.FWpump_m_flow)
      annotation (Line(points={{43.1,48},{90,48},{90,-99.9},{30.1,-99.9}},
        color={0,0,127}, pattern=LinePattern.Dash));
    connect(MSIV_opening_cmd.y, actuatorBus.MSIV_opening);
    connect(RCPpump_cmd.y, actuatorBus.RCPpump_m_flow)
      annotation (Line(points={{43.1,36},{90,36},{90,-99.9},{30.1,-99.9}},
        color={0,0,127}, pattern=LinePattern.Dash));
    connect(PZRheater_cmd.y, actuatorBus.Q_flow_liquidHeater)
      annotation (Line(points={{43.1,24},{90,24},{90,-99.9},{30.1,-99.9}},
        color={0,0,127}, pattern=LinePattern.Dash));
    connect(CMT_INJ_opening_cmd.y, actuatorBus.CMT_INJ_opening)
      annotation (Line(points={{43.1,16},{30.1,16},{30.1,-99.9}},
        color={0,0,127}, pattern=LinePattern.Dash));
    connect(PRHR_opening_cmd.y, actuatorBus.PRHR_opening)
      annotation (Line(points={{43.1,4},{30.1,4},{30.1,-99.9}},
        color={0,0,127}, pattern=LinePattern.Dash));
    connect(ACC_opening_cmd.y, actuatorBus.ACC_opening);
    connect(ADS123_relief_opening_cmd.y, actuatorBus.ADS123_relief_opening)
      annotation (Line(points={{43.1,-28},{30.1,-28},{30.1,-99.9}},
        color={0,0,127}, pattern=LinePattern.Dash));
    connect(ADS4_opening_cmd.y, actuatorBus.ADS4_relief_opening)
      annotation (Line(points={{43.1,-40},{30.1,-40},{30.1,-99.9}},
        color={0,0,127}, pattern=LinePattern.Dash));
    connect(IRWST_opening_cmd.y, actuatorBus.IRWST_opening)
      annotation (Line(points={{43.1,-52},{30.1,-52},{30.1,-99.9}},
        color={0,0,127}, pattern=LinePattern.Dash));
  annotation (
    defaultComponentName="PHS_CS",
    Icon(coordinateSystem(extent={{-100,-100},{100,100}}),
      graphics={
        Text(
          extent={{-90,30},{90,-30}},
          textString="CS SBLOCA Stage2")}),
    Diagram(coordinateSystem(extent={{-100,-100},{100,100}})));
  end CS_SBLOCA_Stage2;

  annotation (Documentation(info="<html>
<p>AP1000 small-break LOCA development package with numerically robust
low-pressure steam-generator closure models.</p>
</html>"));
end AP1000_SmallBreak_LOCA_Formula_test;
