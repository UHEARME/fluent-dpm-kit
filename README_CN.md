<div align="center">

# Fluent DPM Kit

**Ansys Fluent 液滴–气相两相流（Euler–Lagrange DPM）仿真工作流与集成验证工具包**

*参数化网格生成 · 标准两相 C UDF 模板 · PyFluent 25.1/26.1 跨版本适配 · 离线 `.dat.h5` 后处理 · 集成静态分析与守恒验证*

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)](pyproject.toml)
[![CI](https://github.com/UHEARME/fluent-dpm-kit/actions/workflows/ci.yml/badge.svg)](https://github.com/UHEARME/fluent-dpm-kit/actions/workflows/ci.yml)
[![Ansys Fluent](https://img.shields.io/badge/Ansys_Fluent-2025_R1_%7C_2026_R1-FFB71B?logo=ansys&logoColor=black)](#整体架构与通用用途)

[English](README.md) · **简体中文**

</div>

---

## 项目简介

**Fluent DPM Kit** 是一套面向 **Ansys Fluent 欧拉–拉格朗日（Euler–Lagrange DPM）液滴–气相两相瞬态仿真** 的模块化 Python 与 C 工具包，适用于喷淋冷却、液滴输运、气液双向热质耦合等科研与工程仿真场景。

项目覆盖从**前处理建模、跨版本 PyFluent 自动化、离线 HDF5 后处理到集成验证**的完整流程。所有网格生成、C UDF 静态分析、`.dat.h5` 数据提取、守恒核算与诊断绘图模块均可**离线运行，不占用 Fluent 商业许可证**。

<p align="center">
  <img src="assets/diagnostic-dashboard.png" alt="Fluent DPM Kit 两相守恒与收敛集成验证四联图报告" width="100%"/>
  <em><code>fluent-dpm gate --plot</code> 生成的四联图验证报告：逐物理步残差、拉格朗日液滴质量收支、双向 DPM 换热能量一致性及气相质量与总能闭合情况。</em>
</p>

---

## 整体架构与通用用途

| 流程阶段 | 模块 / CLI 命令 | 通用功能说明 |
| :--- | :--- | :--- |
| **1. 前处理与建模** | `mesh_builder.py`（`make-mesh`）<br>`templates/udf/*.c` | 纯 Python 参数化生成 Fluent ASCII `.msh` 基准网格（2D 通道、3D 六面体腔室、3D 四面体）；提供 3 套 MPI 兼容的标准两相 C UDF 模板。 |
| **2. 求解自动化与兼容层** | `pyfluent_compat.py` | 封装 Fluent 25.1 / 26.1（PyFluent 0.35–0.42+）跨版本兼容接口，统一 `execute_on_demand` 调用探测、UDM/Hook 注册回读校验、标量场提取与静水压力初始化。 |
| **3. 离线后处理分析** | `h5_audit.py`（`audit-h5`） | 免许可证直接解析 Fluent 原生 CFF `.dat.h5` 文件：提取各喷嘴颗粒包统计、索特平均直径 $D_{32}$、局部液相体积分数 $\alpha_d$，支持导出 `.npz` 粒子云数据。 |
| **4. 集成验证与诊断** | `udf_lint.py`（`lint-udf`）<br>`conservation_gate.py`（`check-transcript` / `gate`）<br>`diagnostics_plot.py` | 提供编译前 C UDF 静态规范检查、逐物理步日志收敛解析、质量与双向能量守恒门控校验以及四联图 PNG 诊断报告输出。 |

---

## 核心模块详解

### 1. 参数化基准网格与标准 C UDF 模板
- **纯 Python 网格生成器（`fluent-dpm make-mesh`）**：无需外部 CAD 软件，直接输出满足 Fluent 右手内向法线约定的 2D 通道、3D 六面体腔室与 3D 四面体 ASCII `.msh` 文件，便于搭建可复现的验证算例。
- **标准两相 C UDF 参考模板（`templates/udf/`）**：
  - [`dpm_enthalpy_safe_property.c`](templates/udf/dpm_enthalpy_safe_property.c)：温度相关液滴比热 $C_p(T)$ 与显焓积分（`tp->enthalpy`）同步赋值模板，保障气液双向热源一致。
  - [`dpm_retrack_safe_capture.c`](templates/udf/dpm_retrack_safe_capture.c)：支持非定常内迭代重追踪隔离与跨进程归约的 MPI 并行壁面捕集记录模板。
  - [`dpm_volume_displacement_skeleton.c`](templates/udf/dpm_volume_displacement_skeleton.c)：基于 UDM 的液滴有效占相体积源项与单步历史更新骨架模板。

### 2. PyFluent 跨版本兼容层（`fluent_dpm_kit.pyfluent_compat`）
- **`OnDemandBridge`**：自动探测 `scheme-string` 与 `tui-quoted-string` 两种 `execute_on_demand` 路由并校验新鲜 JSON 回执。
- **`register_and_verify_udf_hooks`**：同时适配 Fluent 26.1 Settings API 与 Fluent 25.1 `rp_vars`/TUI 接口，并在写入后执行原生状态回读确认。
- **`read_scalar_field_compat`**：兼容 PyFluent 0.42+（`ScalarFieldDataRequest`）与旧版场数据接口，并校验有限性。
- **`compute_hydrostatic_ideal_gas`**：计算离散体积加权静水压力与理想气体密度初场，满足目标平均压力精度。

### 3. 离线 CFF `.dat.h5` 后处理（`fluent-dpm audit-h5`）
- 按喷嘴汇总活跃颗粒包数量、悬浮液相质量、算术平均直径 $D_{10}$、**索特平均直径 $D_{32}$** 与液滴温度分布。
- 读取气相耦合源项与浓度场（`SV_DPMS_CONCENTRATION`、`SV_DPMS_ENERGY`、`SV_DPMS_XMOM`），核验最高局部液相体积分数 $\alpha_{d,\max}$ 是否处于稀疏 DPM 适用区间，并检测动量与热耦合源项的一致性。
- 核算拉格朗日质量收支闭合（活跃 + 捕集 + 逸出 vs 累计注入），支持将粒子云数据压缩导出为 `.npz`。

### 4. 集成验证套件（静态分析 · 日志核验 · 守恒门控）
- **C UDF 静态检查（`fluent-dpm lint-udf`）**：在编译前检查 6 项工程规范——`DPM001`（`DEFINE_DPM_PROPERTY` 比热函数显焓赋值完整性）、`UDF001`（Linux `udf_names.c` 多行宏声明规范）、`DPM002`（非定常重追踪迭代隔离）、`MPI001`（面循环 `PRINCIPAL_FACE_P` 保护）、`MPI002`（`#if RP_NODE` 归约保护）与 `IO001`（跨平台相对路径规范）。
- **逐物理步日志解析（`fluent-dpm check-transcript`）**：严格基于每物理步的新鲜残差表判定收敛，排除跨步重复打印的收敛提示干扰，并识别退出码为 0 但日志含求解器报错的异常运行。
- **守恒门控与诊断绘图（`fluent-dpm gate`）**：对残差、粒子时钟同步、气相质量漂移、液滴库存闭合、双向 DPM 能量一致性和气相总能闭合执行逐步与阶段积分校验，并支持通过 `--plot` 输出四联图验证报告。

---

## 快速开始

```bash
git clone https://github.com/UHEARME/fluent-dpm-kit.git
cd fluent-dpm-kit
pip install -e .

# 1. 生成 3D 喷淋腔室参数化基准网格
fluent-dpm make-mesh 3d-box outputs/spray_box.msh --nx 10 --ny 10 --nz 16

# 2. 对 Fluent C UDF 执行编译前静态规范检查
fluent-dpm lint-udf templates/udf/*.c

# 3. 离线分析 Fluent .dat.h5 数据文件（免许可证）
fluent-dpm audit-h5 case_t1.00.dat.h5 --rho-d 997 --mdot 0.025 --captured 0.014

# 4. 核验 Fluent 求解日志逐物理步收敛状态
fluent-dpm check-transcript solver.trn

# 5. 运行守恒验证并生成四联图诊断报告
fluent-dpm gate monitor.csv --dt 0.01 --plot outputs/dashboard.png
```

### 离线单元测试与示例复现

```bash
python -m unittest discover -s tests -v
python examples/run_offline_showcase.py
```

---

## 免责声明与开源协议

本项目为独立开源工具，与 Ansys, Inc. 无隶属或背书关系。连接实时 PyFluent 会话需具备有效的 Ansys Fluent 安装与许可；所有网格生成、UDF 静态分析、`.dat.h5` 后处理、守恒验证与诊断绘图功能均可**完全离线运行**。

本项目基于 **[MIT License](LICENSE)** 开源。
