<div align="center">

# Fluent DPM Kit · Ansys Fluent 液滴–气相两相流 CFD 工程防坑与验证工具箱

**面向 Euler–Lagrange（DPM 液滴 + 连续气相）两相瞬态仿真的工业级检验、兼容与参考库**

*C UDF 静态排雷 · 免许可证离线 `.dat.h5` 液滴与守恒审计 · 反假收敛逐步门控 · PyFluent 25.1/26.1 跨版本兼容层 · 两相 UDF 标准模板*

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)](pyproject.toml)
[![CI](https://github.com/UHEARME/fluent-dpm-kit/actions/workflows/ci.yml/badge.svg)](https://github.com/UHEARME/fluent-dpm-kit/actions/workflows/ci.yml)
[![Ansys Fluent](https://img.shields.io/badge/Ansys_Fluent-2025_R1_%7C_2026_R1-FFB71B?logo=ansys&logoColor=black)](#核心功能模块)

[English](README.md) · **简体中文**

</div>

---

> **做 Fluent 喷淋 / 液滴–气相双向耦合仿真时，最致命的错误往往“残差全绿、程序退出码为 0”，直到后处理才发现物理全错：**
> - **`DEFINE_DPM_PROPERTY` 隐形零换热陷阱**：只 `return cp` 漏写 `tp->enthalpy = ∫ Cp dθ`，液滴温度看起来在变，气相 `SV_DPMS_ENERGY` 却全程恒为 `0`！
> - **Linux `udf_names.c` 单行注册崩溃**：Windows 编译通过的单行 `DEFINE_SOURCE`，在 Linux 超算上导致注册表解析失败、节点缺库！
> - **非定常双向 DPM 内迭代重追踪重复捕集**：在 `DEFINE_DPM_BC` 里直接 `+=` 累加液滴捕集质量，导致同一步内迭代重复记账与废轨迹残留！
> - **日志“假收敛”错计**：Fluent 会在下一步残差表开头重复打印上一步的 `solution is converged`，直接统计出现次数会虚报收敛步数！
> - **PyFluent 25.1 / 26.1 跨版本 API 断裂**：`execute_on_demand` 裸符号传参、UDM/Hook 注册接口与 `ScalarFieldDataRequest` 在 0.35 与 0.42+ 间行为不一致！
>
> **Fluent DPM Kit** 将这些高价值工程经验沉淀为一套**免 Fluent 许可证即可离线运行**的 CLI 工具、Python 模块与标准 C UDF 模板库。

<p align="center">
  <img src="assets/diagnostic-dashboard.png" alt="Fluent 液滴气相两相守恒与收敛门控四联图仪表盘" width="100%"/>
  <em><code>fluent-dpm gate --plot</code> 自动生成的四联图诊断面板：逐物理步残差、液滴质量收支闭合、双向 DPM 热耦合对齐（DPM001 守卫）与气相质量/总能闭合。</em>
</p>

---

## 核心功能模块

1. **C UDF 静态排雷器（`fluent-dpm lint-udf`）**：编译前秒级扫出 6 类高频致命陷阱——`DPM001`（漏写 `tp->enthalpy` 零热反馈）、`UDF001`（单行 `DEFINE_*` 破坏 Linux `udf_names.c`）、`DPM002`（未按 `N_TIME`/`N_ITER` 隔离的重追踪捕集累加）、`MPI001`（`begin_f_loop` 漏写 `PRINCIPAL_FACE_P` 导致并行边界双计）、`MPI002`（未保护的 `PRF_GR*` 归约）与 `IO001`（硬编码绝对路径）。
2. **免许可证离线 CFF `.dat.h5` 液滴–气相审计器（`fluent-dpm audit-h5`）**：直接读取 Fluent 原生 HDF5 数据文件，统计各喷嘴活跃颗粒包数、悬浮质量、**索特平均直径 $D_{32}$**、算术平均直径 $D_{10}$、最高局部液相体积分数 $\alpha_{d,\max}$（检验稀疏 DPM 适用上限）、质量库存闭合误差，并自动报警**“动量非零但 `SV_DPMS_ENERGY` 全零”**的隐形热耦合故障。
3. **反假收敛日志解析与逐步守恒门控（`check-transcript` / `gate`）**：严格按每物理步新鲜残差行判定收敛（剔除重复收敛横幅干扰），拦截退出码为 0 但含 `Error Object` / `Divergence` 的隐性失败；支持逐步与阶段积分双重守恒门槛及一键输出四联图诊断 PNG。
4. **PyFluent 25.1 / 26.1 跨版本兼容层（`pyfluent_compat`）**：自动探测 `scheme-string` / `tui-quoted-string` 并强制核验新鲜回执的 `OnDemandBridge`、兼容 Settings API 与 `rp_vars` 回读校验的 UDM/Hook 注册器、跨版本场数据读取、`ScalarFieldDataRequest` 适配与离散体积加权静水压力初始化（`compute_hydrostatic_ideal_gas`）。
5. **纯 Python 参数化 Fluent ASCII `.msh` 生成器（`make-mesh`）**：零 CAD 依赖生成 2D 通道、3D 六面体喷淋腔室与满足 Fluent 右手内向法线约定的 3D 四面体基准网格。
6. **可直接复用的标准两相 C UDF 参考模板（`templates/udf/`）**：涵盖显焓积分安全 `DEFINE_DPM_PROPERTY`、MPI 并行重追踪安全捕集账本 `DEFINE_DPM_BC` 与单次提交防双倍源项的 UDM 有效占相骨架。

---

## 快速开始

```bash
git clone https://github.com/UHEARME/fluent-dpm-kit.git
cd fluent-dpm-kit
pip install -e .

# 1. 静态扫描你的 Fluent 两相 C UDF
fluent-dpm lint-udf templates/udf/*.c

# 2. 免许可证离线审计 Fluent .dat.h5 检查点
fluent-dpm audit-h5 case_t1.00.dat.h5 --rho-d 997 --mdot 0.025 --captured 0.014

# 3. 核验 Fluent 日志真实逐物理步收敛状态
fluent-dpm check-transcript solver.trn

# 4. 运行守恒门控并生成四联图诊断看板 PNG
fluent-dpm gate monitor.csv --dt 0.01 --plot outputs/dashboard.png

# 5. 纯 Python 生成 3D 喷淋腔室基准网格
fluent-dpm make-mesh 3d-box outputs/spray_box.msh --nx 10 --ny 10 --nz 16
```

## 开源协议

本项目采用 **[MIT License](LICENSE)** 开源（与 Ansys 官方无隶属关系；所有静态扫描、HDF5 审计、门控校验、诊断绘图与基准网格生成均可 100% 离线免许可证运行）。
