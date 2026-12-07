# 浮式液晶 RIS 跨介质光无线通信仿真与延迟预测工程

本仓库围绕 **水下—海面—空中（W-A）浮式液晶 RIS 跨介质光通信**，构建了从海浪六自由度水动力仿真、调相延迟因果预测、前参数直接最优调相到实测水池数据外部验证的完整 MATLAB 工程。

## 核心架构（主线 + 外部验证支线）

```text
【主线：完整物理闭环仿真】
  sea_wave (Neumann 方向海浪谱)
    ├─> RIS_float (1m 玻璃+浮框 6-DOF 水动力) ──> m_sim(t) ──> RIS_delay 因果预测 ──> RIS_dynamic 直接最优调相 & 复光场/MC
    └─> rd_surface + rd_direct_mc (同源粗糙海面) ──────────> 无 RIS 直穿粗糙海面 MC 对照

【支线：OneDrive 真实水池数据外部验证】
  date_set/OneDrive/LCS_DesignPretension/IrregularWaves (仅读 Time + 6-DOF，跳过重复 WaveProbe)
    ──> rd_motion_onedrive ──> rd_validate_onedrive (Operative + Extreme 100年重现期极端波)
```

## 目录说明

| 目录 | 作用 |
|---|---|
| `RIS_dynamic/` | **总控入口**（`main_ris_dynamic.m`）：99.9% 入射光斑单元截取、前参数直接最优宽度/调相、逐高度 RX 服务角锥、延迟预测对比与粗糙海面直达对照 |
| `RIS_delay/` | 硬件时延链（15.2 / 42.0 / 68.9 ms）、$\mathrm{SO}(3)$ 李代数因果位姿预测（`hold`/`cv`/`ca`/`ar`/`vff_ar`/`harmonic`/`auto`）、固定接收面雅可比与新息驱动等效抖动安全阀 |
| `sea_wave/` | 定向 Neumann 海浪谱与 1×1 m 浮框玻璃 RIS（29.871 kg）六自由度水动力求解器 |
| `RIS_phase/` | 分层折射、BSF/复光场、离散量化 LC 相位与联合海洋/大气湍流链路指标底层库 |
| `W_RIS/` | RIS 下表面入射场与蒙特卡洛光子传输底层库 |
| `RIS_model/` | 40×40 液晶 RIS 器件参数与设计说明 |
| `date_set/OneDrive/` | Niosi (2025) 1:96 半潜平台水池 6-DOF 实测数据（运行不规则波与极端波），用作外部去模型依赖泛化验证 |
| `yimiao/` | 水下蒙特卡洛光子追迹底层模块 |
| `毕设论文/` | 电子科技大学学位论文 LaTeX 工程 |

## 快速运行与验证

在 MATLAB R2024b 中：

```matlab
% 1. 运行 RIS_delay 与 RIS_dynamic 全部单元测试
r1 = runtests('RIS_delay/tests/RdlDelayTest.m'); table(r1)
r2 = runtests('RIS_dynamic/tests/RdPhysicsTest.m'); table(r2)

% 2. 运行 RIS_dynamic 快速冒烟流程（输出到 RIS_dynamic/results/smoke）
addpath('RIS_dynamic/algorithm','RIS_dynamic/plots');
R = rd_run(rd_config('smoke'));
plot_ris_dynamic('RIS_dynamic/results/smoke/ris_dynamic.mat');

% 3. 运行 OneDrive 实测运行波 & 极端波外部验证
%    默认按 Froude 1:96 相似律换算到原型尺度（主结果：onedrive_delay_validation.csv 与 fig10）
%    传 runModelStress=true 可额外生成模型尺度高频压力测试（fig10b）
out = rd_validate_onedrive(rd_config('smoke'), struct('runModelStress', true));
```

仓库同步脚本与大文件排除说明见 [REPO_NOTES.md](REPO_NOTES.md)。
