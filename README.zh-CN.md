# Henry–BG 临界流模型与 AP1000 小破口事故仿真

[English](README.md) · 简体中文

本仓库提供论文《压水堆失水事故临界流建模：引入气泡生长时间尺度的改进 Henry 模型及其神经网络代理模型》的配套代码。

仓库包含 Henry–BG 求解器、训练好的多层感知机（MLP）、用 Modelica 构建的 AP1000 一回路模型、两份自拟输入示例和[论文原始仿真结果](Results/)。仓库未收录实验测量数据、训练集、测试集或第三方对比曲线。模型的评估范围限于论文所研究的工况。

## Python 环境配置

建议使用 Python 3.12 创建虚拟环境，在仓库根目录运行 `python -m pip install -r requirements.txt`。依赖文件列出了论文研究所用的软件包版本。MLP 支持在 CPU 上推理。论文中的训练采用 PyTorch 和 CUDA 13.0。

## Henry–BG 求解器（论文第 2 节和第 5 节）

在仓库根目录运行以下命令，即可试算 [Henry–BG 示例文件](Henry_BG/inlet_example.csv) 中的三组自拟工况。

```powershell
python Henry_BG/henry_bg.py Henry_BG/inlet_example.csv flow.csv
```

程序会在当前目录新建 `flow.csv`。正常情况下，三行结果的 `accepted` 列均为 `True`。Henry–BG 和 MLP 都会保护已有输出文件。再次运行时，可将输出文件改名，例如把 `flow.csv` 换成 `flow_2.csv`，或先移走上次生成的文件。

输入文件每行对应一个工况。各列均采用国际单位制。

| 必填列 | 含义 | 单位 |
| --- | --- | --- |
| `P0_Pa` | 上游绝对压力 | Pa |
| `T0_K` | 液体温度 | K |
| `D_m` | 通道直径 | m |
| `L_m` | 通道长度 | m |
| `K_entry` | 入口局部阻力系数 | 无量纲 |
| `epsilon_m` | 绝对粗糙度 | m |

可选列包括背压 `Pb_Pa`（默认值为 101325 Pa）、样本编号 `proposal_index` 和饱和液体标志 `saturated`。若入口为饱和液体，且温度等于 IF97 给出的对应压力下的饱和温度，可将 `saturated` 设为 1。压力须满足 700 Pa < Pb < P0 < 16.5 MPa。

求解器在内存中重建 IF97 物性插值表，以剩余过热度降至初始值的 1/e 为判据，取有效气泡数密度 N₀ = 8.2702 × 10¹⁰ m⁻³，并采用 24 点轴向数值积分。

使用临界质量通量 `Gc_kg_m2_s` 和临界压力 `Pc_Pa` 前，请检查 `accepted`、`solver_status` 和 `category`。未通过验收的工况，其预测值留空。内部模块 `solver` 负责水力计算、物性计算和数值求根。

## MLP 代理模型（论文第 4 节和第 5.4 节）

### 预测

[MLP 示例文件](MLP/features_example.csv) 与 Henry–BG 示例采用相同的三组自拟工况。入口比焓由对应的压力和温度按 IAPWS-IF97 计算得到。两个示例都未使用实验测量值。

```powershell
python MLP/predict.py MLP/features_example.csv predictions.csv
```

程序会新建 `predictions.csv`。按 `proposal_index` 将它与 `flow.csv` 中的工况一一对应，即可将 MLP 的 `Gc_pred_kg_m2_s`、`Pc_pred_Pa` 分别与 Henry–BG 的 `Gc_kg_m2_s`、`Pc_Pa` 比较。

输入文件需包含六列 `P0_Pa,h0_J_kg,D_m,L_m,K_entry,epsilon_m`。压力采用绝对压力，比焓 `h0_J_kg` 的单位为 J/kg。训练时的背压为 101325 Pa。模型输出临界质量通量（kg/(m²·s)）和临界压力（Pa）。

`MLP/Henry_BG_MLP.pt` 保存了训练至第 994 轮时选定的网络及其标准化参数。网络包含两个各有 64 个神经元的 tanh 隐藏层和一个输出层，共有 4,738 个拟合参数。相同的权重也以 Modelica 常量形式保存在 `H1970_TimeResponse_MLP_B1/Data.mo` 中。

### 重新训练

运行 `python MLP/train.py /path/to/splits /path/to/new_run`。第一个路径为数据目录，第二个路径为尚不存在的输出目录。请在数据目录下提供 `train.csv`（8,400 行）和 `validation.csv`（1,800 行）。两个文件的表头顺序均应如下。

```text
proposal_index,P0_Pa,h0_J_kg,D_m,L_m,K_entry,epsilon_m,Gc_kg_m2_s,Pc_Pa
```

训练集和验证集的样本编号不得重复。训练代码仅用训练集拟合标准化参数，并选取验证损失最低的网络。Python 推理默认加载仓库附带的模型文件。如需评估其他训练结果，可通过 `--checkpoint` 指定模型文件。重新训练不会自动更新 Modelica 中的常量。

## AP1000 仿真（论文第 5.5 节）

请使用 [TRANSFORM 官方 v1.0 版本](https://github.com/ORNL-Modelica/TRANSFORM-Library/tree/v1.0)，对应提交为 `0f097b4a170e20fe6e9c5e747189ff301c8df334`。开发分支的依赖项有所不同。论文采用的仿真环境为 64 位 Windows、Dymola 2023x、Modelica 标准库 4.0.0 和 Dymola 支持的 C 编译器。

### 首次配置

1. 下载 [v1.0 源码压缩包](https://github.com/ORNL-Modelica/TRANSFORM-Library/archive/refs/tags/v1.0.zip)，解压到较短的路径下。找到同时包含 `LICENSE.txt` 和 `TRANSFORM` 文件夹的目录。
2. 在本仓库根目录下，使用 Python 3.9 或更高版本运行以下命令。第一个路径替换为上一步找到的目录，第二个路径指定为两个仓库之外的**新工作目录**。

```powershell
python AP1000/prepare_transform.py C:/work/TRANSFORM-Library-1.0 C:/work/bg-run
```

准备脚本只使用 Python 标准库。它会核对官方汽包模型源码，创建 TRANSFORM 的本地工作副本，并在副本中加入本研究使用的一行 `noEvent` 修改，以抑制上升管流量过零时反复触发的事件。下载的原始文件保持不变。三个新增组件已包含在 `HenryBGPlant` 中，详见[组件来源与修改说明](THIRD_PARTY.md)。

### 运行算例

新启动一个 Dymola 会话，通过 **Run Script** 运行新工作目录中生成的任一脚本。脚本会加载准备好的库和本仓库的一回路模型，设置论文所用的工况参数，并将结果分别写入各算例的目录。如果移动了源文件夹，请重新执行配置步骤。

| 生成的脚本 | 破口直径 | 破口流量模型 |
| --- | --- | --- |
| `run_MLP_2in.mos` | 2 英寸 | MLP |
| `run_BG_2in.mos` | 2 英寸 | Henry–BG |
| `run_MLP_4in.mos` | 4 英寸 | MLP |

若手动运行，请先加载工作副本中的 `TRANSFORM/package.mo`，再加载 `AP1000/HenryBGPlant/package.mo`。随后切换到可写的工作目录，运行 `AP1000` 下对应的脚本。直接运行顶层模型时，默认参数与论文算例不同。

两种破口模型都用 Modelica 实现。仿真运行期间无需 Python 软件包、神经网络检查点文件、训练数据或外部压力时程数据。

破口在 400 s 时开启，所有算例均在 500 s 时结束。积分方法为 ESDIRK45a，相对容差为 0.0003。请查看 `dslog.txt`，确认仿真成功运行至 500 s。使用 MLP 时，还应检查组件中的 `inputClamped` 和 `unsupportedSubcritical` 标志。由于数值计算中的事件触发时刻可能略有差异，请在相同的时间网格上比较结果。仓库未附参考压力表及对比曲线。

## 论文原始仿真结果（第 5.5 节）

[Results 文件夹](Results/) 收录了论文原始 Dymola 仿真中的主要输出变量。三个 CSV 文件保留了 0–500 s 的全部记录点，包括事件发生时的重复时间戳。文件中没有实验数据或第三方对比数据。使用公开版模型重新仿真时，结果可能与归档曲线略有差异。

| 算例 | 结果文件 | 400–500 s 累计排放质量 |
| --- | --- | ---: |
| 2 英寸 · Henry–BG | [AP1000_2inch_Henry_BG.csv](Results/AP1000_2inch_Henry_BG.csv) | 18,102.82 kg |
| 2 英寸 · MLP | [AP1000_2inch_MLP.csv](Results/AP1000_2inch_MLP.csv) | 18,089.13 kg |
| 4 英寸 · MLP | [AP1000_4inch_MLP.csv](Results/AP1000_4inch_MLP.csv) | 43,295.13 kg |

`simulation_time_s` 为 Dymola 仿真时间。`time_from_break_s` 为仿真时间减去 400 s，以破口开始开启的时刻为零点。其余各列依次为稳压器压力（MPa）、堆芯热功率（MW）、破口质量流量（kg/s）、峰值包壳温度（K）和临界压力（Pa）。比较临界压力时，请使用破口开启后的数据。

复算累计排放质量时，选取 `time_from_break_s` 在 0–100 s 内的全部记录，保留原始行序和重复时刻，用梯形法对 `break_mass_flow_kg_s` 随时间积分。复现论文的逐点比较时，在仿真时间 400.5–500 s 内每隔 0.5 s 取值，同一时刻有多行时取最后一行。

[Computational_performance.csv](Results/Computational_performance.csv) 给出两个 2 英寸算例的 CPU 耗时。计时起点为 400 s 的第一条记录，终点为 500 s 的最后一条记录。在论文使用的计算环境下，MLP 的加速比为 22.20 倍。实际耗时会随硬件和求解器设置而变化。
