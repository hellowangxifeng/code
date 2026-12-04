# RIS_delay：调相延迟与 RIS 位姿预测

RIS_dynamic 在冻结时刻用**真实位姿**设计相位，默认相位可以瞬时生效。实际系统中，从位姿采样到液晶相位稳定要经过以下延迟：

| 环节 | 时间 |
|---|---|
| 位姿采集 | 5–10 ms |
| 相位计算 | 1–5 ms |
| 驱动通信 | 1–5 ms |
| 液晶响应 | 10–60 ms |

本目录给出延迟链模型、位姿预测算法和等效抖动的计算，供 RIS_dynamic 等其他算法调用。完整的方案与分析见 `RIS_dynamic/最优调相与延迟预测方案.md` 第 3 节。

## 运行

在 MATLAB（R2020a 及以上）中运行：

```matlab
cd RIS_delay
r = runtests('tests/RdlDelayTest.m'); table(r)   % 先跑单元测试
main_ris_delay                                    % 延迟表、预测回测、等效抖动
```

`main_ris_delay` 默认通过 `RIS_dynamic/rd_motion` 调用 `sea_wave/RIS_float` 生成 60 s 的六自由度运动，海况和种子与 RIS_dynamic 相同，采样步长 0.01 s。缓存写到 `RIS_delay/results/cache`，不会覆盖 RIS_dynamic 的缓存。如果只想快速检查流程，设置 `c.motion.useSynthetic = true`，改用合成谐波运动。

## 文件

| 文件 | 作用 |
|---|---|
| `rdl_config` | 延迟、传感器、预测器和几何参数（延迟取 min/nominal/max 三组） |
| `rdl_latency` | 计算驱动延迟、LC $t_{50}$、更新周期 $T_u$、预测时长 $h$ 和生效窗口 |
| `rdl_lc_response` | LC 阶跃响应：一阶或线性，由 10–90% 时间换算 |
| `rdl_predict` | **核心**：由历史位姿预测未来位姿，可选 `hold` / `cv` / `ca` / `ar` / `harmonic` / `auto` |
| `rdl_step` | **实时接口**：给出相位应针对的预测位姿、下发时刻、生效窗口和等效抖动 |
| `rdl_jacobian` | 位姿误差到接收面光斑偏移的 2×6 Jacobian（载波落点模型） |
| `rdl_effective_jitter` | 等效抖动 $\Sigma_{\mathrm{eff}}=\sigma_p^2I+J\Sigma_{\mathrm{pred}}J^{\mathsf T}+\tfrac{T_u^2}{12}J\Sigma_{\dot x}J^{\mathsf T}$ |
| `rdl_backtest` | 在运动记录上回测各方法、各预测时长的误差和协方差 |
| `rdl_motion`、`rdl_synthetic_motion` | 运动来源：RIS_float，或合成的替代运动 |
| `rdl_sensor`、`rdl_pose_at` | 带噪声的位姿采样，以及真实位姿的插值 |
| `rdl_so3_exp`、`rdl_so3_log` | 旋转向量与旋转矩阵的相互转换 |
| `tests/RdlDelayTest.m` | 单元测试 |

## 其他算法如何调用

```matlab
addpath('…/RIS_delay'); c = rdl_config();
% hist: 已到达的位姿样本 t(1xN), p(3xN), R(3x3xN)
out = rdl_step(c, hist, 'nominal');            % out.pose.R, out.pose.p, out.tTarget
J   = rdl_jacobian(c, out.pose.R, out.pose.p, 30);
L   = rdl_latency(c);
bt  = rdl_backtest(c, m, L(2).horizonS, {'auto'});   % 离线得到 poseCov（m = rdl_motion(c, U)）
out = rdl_step(c, hist, 'nominal', J, bt.cov(:,:,1,1), bt.rateCov);
sigmaEff = out.jitter.sigmaIsoM;               % 代替 sigma_p 选择鲁棒光斑宽度
```

**误差约定**：$\mathbf e=[\hat{\mathbf p}-\mathbf p;\ \log(R^{\mathsf T}\hat R)]$，即位置以 m、姿态以 rad（板体坐标）表示。`rdl_jacobian` 的列顺序与之相同。

## 说明

- 默认的延迟数值见 `rdl_config`。`computeMs` 应换成实测的相位计算时间，例如用 `tic/toc` 测量 `rd_phase`。
- 代码尚未在 MATLAB 中运行。预测器和 Jacobian 的数值已用 Python 镜像检查，结果见方案文档第 3 节。首次使用请先跑单元测试。
