# TRANSFORM attribution and project changes

The AP1000 package uses [TRANSFORM v1.0](https://github.com/ORNL-Modelica/TRANSFORM-Library/tree/v1.0) as an external dependency. The upstream library carries the following notice.

Copyright 2017, UT-Battelle, LLC

The upstream code is licensed under the [Apache License, Version 2.0](LICENSE-TRANSFORM.txt). The enclosed license covers TRANSFORM material. It does not assign a license to the entire research repository.

## Local extensions

- `TwoPhase_Developed_2Region_NumStable_Fast.mo` adapts the TRANSFORM distributed pressure-loss equations. It evaluates the required density and viscosity properties and retains the nominal-property options. The base momentum balance is referenced by its qualified TRANSFORM name.
- `Pump_nParallel.mo` specifies total mass flow from the single-pump command and number of parallel pumps.
- `FixedEnthalpyIRWST.mo` specializes the one-port tank balance for the study's fixed-enthalpy water inventory, fixed initial level and hydrostatic head. It covers the pure-water case used here.
- `prepare_transform.py` applies the riser-enthalpy event suppression in the reader's private copy of `Fluid/Volumes/BoilerDrum.mo`. It verifies the original file before making the change.

The two AP1000 packages reference the local extensions through the `HenryBGPlant` namespace. The TRANSFORM source tree is obtained separately.

Greenwood, M. S. *TRANSFORM – TRANsient Simulation Framework of Reconfigurable Models*. USDOE, 2017. [doi:10.11578/dc.20171025.2022](https://doi.org/10.11578/dc.20171025.2022).
