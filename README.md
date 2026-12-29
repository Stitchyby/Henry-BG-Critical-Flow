# Henry–BG critical flow and AP1000 small-break simulations

English · [简体中文](README.zh-CN.md)

Code for *Critical flow modeling for PWR LOCAs: A modified Henry model incorporating a bubble growth timescale and its neural network surrogate*.

This repository contains the Henry–BG solver, a trained MLP, the Modelica primary-circuit model, two synthetic input examples and [original AP1000 results](Results/). Experimental measurements, training and test datasets and third-party comparison curves are excluded. Evaluation is limited to the conditions studied in the paper.

## Python setup

Use Python 3.12 in a virtual environment. From the repository root run `python -m pip install -r requirements.txt`. The version pins record the paper environment. The MLP supports CPU inference. The original training run used PyTorch with CUDA 13.0.

## Henry–BG · Sections 2 and 5

From the repository root, try the [Henry–BG input example](Henry_BG/inlet_example.csv).

```powershell
python Henry_BG/henry_bg.py Henry_BG/inlet_example.csv flow.csv
```

The solver reads three synthetic cases and creates `flow.csv` in the current directory. All three should return `accepted=True`. Both Python programs protect existing output files. On subsequent runs, choose a different output name or move the previous output.

Each row requires `P0_Pa` (absolute upstream pressure), `T0_K` (liquid temperature), `D_m` (diameter), `L_m` (length), `K_entry` (dimensionless entrance loss) and `epsilon_m` (roughness). Optional columns are `Pb_Pa` (default 101325 Pa), `proposal_index` and `saturated` (1 for an explicitly saturated liquid at its IF97 saturation temperature). Use SI units. The solver requires 700 Pa < Pb < P0 < 16.5 MPa.

The solver rebuilds its IF97 property interpolation in memory. It uses the 1/e residual-superheat criterion, N₀ = 8.2702 × 10¹⁰ m⁻³ and 24-point axial quadrature. Check `accepted`, `solver_status` and `category` before using `Gc_kg_m2_s` or `Pc_Pa`. Rejected cases have blank predictions. The internal `solver` modules supply the hydraulic, property and root-search routines.

## MLP · Sections 4 and 5.4

The [MLP input example](MLP/features_example.csv) uses the same three synthetic cases as Henry–BG. The upstream specific enthalpies were calculated from the corresponding pressures and temperatures using IAPWS-IF97. No measurements were used to construct either example.

```powershell
python MLP/predict.py MLP/features_example.csv predictions.csv
```

Use `proposal_index` to match the rows in `predictions.csv` and `flow.csv`. Compare `Gc_pred_kg_m2_s` and `Pc_pred_Pa` with `Gc_kg_m2_s` and `Pc_Pa`, respectively.

The six required columns are `P0_Pa,h0_J_kg,D_m,L_m,K_entry,epsilon_m`. Use absolute pressure and specific enthalpy in J/kg. The training backpressure was 101325 Pa. The outputs are critical mass flux in kg/(m²·s) and critical pressure in Pa.

`MLP/Henry_BG_MLP.pt` contains the selected epoch 994 network and its scaling parameters. The two 64-unit tanh layers and output layer contain 4,738 fitted parameters. The same weights are stored as Modelica constants in `H1970_TimeResponse_MLP_B1/Data.mo`.

To retrain, run `python MLP/train.py /path/to/splits /path/to/new_run` with a new output directory. Provide `train.csv` (8,400 rows) and `validation.csv` (1,800 rows). The required header in order is

```text
proposal_index,P0_Pa,h0_J_kg,D_m,L_m,K_entry,epsilon_m,Gc_kg_m2_s,Pc_Pa
```

Use distinct proposal indices across the splits. The training code fits scalers on the training split and selects the minimum validation loss. Python inference uses the bundled checkpoint by default. Pass `--checkpoint` to evaluate another run. Retraining leaves the Modelica constants unchanged.

## AP1000 · Section 5.5

Use the [official TRANSFORM v1.0 release](https://github.com/ORNL-Modelica/TRANSFORM-Library/tree/v1.0) at commit `0f097b4a170e20fe6e9c5e747189ff301c8df334`. The development branch has different dependencies. The paper environment used Dymola 2023x, Modelica Standard Library 4.0.0 and a supported C compiler on 64-bit Windows.

### One-time setup

1. Download the [v1.0 source ZIP](https://github.com/ORNL-Modelica/TRANSFORM-Library/archive/refs/tags/v1.0.zip) and extract it at a short path. Locate the directory containing both `LICENSE.txt` and the `TRANSFORM` folder.
2. From this repository's root, run the following command with Python 3.9 or newer. Substitute the extracted directory and a **new** working directory outside both repositories.

```powershell
python AP1000/prepare_transform.py C:/work/TRANSFORM-Library-1.0 C:/work/bg-run
```

The helper uses the Python standard library. It makes a private working copy of TRANSFORM, checks the upstream boiler drum source and applies the study's one-line `noEvent` change to that copy. The change suppresses repeated events at zero riser flow. The original download stays unchanged. The three additional plant components are part of `HenryBGPlant`. See [component provenance](THIRD_PARTY.md).

### Run a case

Start a fresh Dymola session. Use **Run Script** on one of the following files in the new working directory. The generated scripts load the prepared library and this repository's plant package, apply the paper parameters and write outputs in separate case directories. Run the setup again if you move the source folders.

| Generated script | Break | Discharge model |
| --- | --- | --- |
| `run_MLP_2in.mos` | 2 in | MLP |
| `run_BG_2in.mos` | 2 in | Henry–BG |
| `run_MLP_4in.mos` | 4 in | MLP |

For manual use, load the working copy's `TRANSFORM/package.mo` and then `AP1000/HenryBGPlant/package.mo`. Run the corresponding script under `AP1000` from a writable working directory. The bare top-level models have different defaults. Both break models are implemented in Modelica. They require no Python packages, checkpoint file, training data or external pressure histories at runtime.

The break opens at 400 s. All cases stop at 500 s with ESDIRK45a and relative tolerance 0.0003. Check `dslog.txt` for successful termination at 500 s. Inspect `inputClamped` and `unsupportedSubcritical` in the MLP component. Compare results on a common time grid because numerical event times can vary. Reference pressure tables and comparison curves are omitted.

## Original simulation results · Section 5.5

[Results](Results/) contains selected outputs from the original Dymola runs used in the paper. These CSV files preserve every recorded time point from 0 to 500 s, including repeated times at events. They contain no experimental or third-party comparison data. Reruns with the public package can differ from the archived trajectories.

| Case | CSV | Discharged mass from 400 to 500 s |
| --- | --- | ---: |
| 2 in · Henry–BG | [AP1000_2inch_Henry_BG.csv](Results/AP1000_2inch_Henry_BG.csv) | 18,102.82 kg |
| 2 in · MLP | [AP1000_2inch_MLP.csv](Results/AP1000_2inch_MLP.csv) | 18,089.13 kg |
| 4 in · MLP | [AP1000_4inch_MLP.csv](Results/AP1000_4inch_MLP.csv) | 43,295.13 kg |

`simulation_time_s` is the Dymola clock. `time_from_break_s` subtracts 400 s, so the break starts opening at zero. The other columns give pressurizer pressure (MPa), core thermal power (MW), break mass flow (kg/s), peak cladding temperature (K) and critical pressure (Pa). Use the post-opening interval for critical-pressure comparisons.

To reproduce the discharged masses, integrate `break_mass_flow_kg_s` over 0–100 s of `time_from_break_s` with the trapezoidal rule, retaining all rows in their original order. For the paper's pointwise comparison, use the last record at each half-second from 400.5 to 500 s.

[Computational_performance.csv](Results/Computational_performance.csv) reports CPU time for the two 2-inch cases, measured from the first record at 400 s to the last at 500 s. The MLP speedup was 22.20× in the paper environment. Timings depend on hardware and solver settings.
