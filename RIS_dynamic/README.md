# RIS_dynamic：动态粗糙海面下的浮动 RIS 直接最优调相、延迟预测与直达链路对比（v5）

算法公式、模块分工、输出表格与每张图的仿真条件见 **[算法与图件说明.md](算法与图件说明.md)**；四项核心机制的实现与 MATLAB 实测验证见 **[最优调相与延迟预测方案.md](最优调相与延迟预测方案.md)**。本文件说明运行方式与目录结构。

## 核心特性（v5）

1. **99.9% 入射光斑覆盖单元动态截取**（`rd_active_tiles`，配置项 `c.array.spotCoverage = 0.999`）：从 40×40 = 1600 个物理单元中动态筛选覆盖 99.9% 入射弹道功率的最小单元集合（约 226–247 个单元），外围暗单元置零梯度，省去约 85% 的分层射线反解与复光场子光束传播开销，并在 `designs.csv` 中同时记录预测位姿覆盖率与真实位姿覆盖率。
2. **由链路预算前置参数直接求解最优调相**（`rd_link_budget` → `rd_spot_model` → `rd_optimal_width` → `rd_design_direct`）：根据信噪比裕量、截断 PCHIP 湍流衰落查找表、子光束展宽与等效抖动直接算出连续最优光斑宽度 $w^\ast(P_t)$ 并闭式生成量化 LC 相位（单次 `rd_phase` 约 1.9–2.9 ms），经无漂移中位点聚类取代原有的 19 候选网格枚举。
3. **接入 `/RIS_delay` 的严格因果位姿预测与等效抖动**（`rd_delay` 调用 `rdl_*`、`rd_apply_program`）：60 s 运动记录（`c.ris.duration = 60`、`c.sea.freezeTimeS = 55`、`c.ris.dt = 0.01 s`），严格截断 `m.t <= t_meas` 历史数据，在前后各约 23.4 s 的独立窗口上以 0.25 s / 0.20 s 稀疏步长完成方法选择与样本外协方差估计；预测位姿加载到真实位姿时同步平移单元参考常相位，并按固定世界接收平面高度 $z_{\mathrm{eff}}$ 折算等效抖动 $\Sigma_{\mathrm{eff}}$。
4. **逐高度精确求解的 RX 适用范围**（`rd_service_region`）：在每个接收高度 $z$ 上精确数值求解自适应最优功率与固定宽度惩罚 $\Delta P_{\mathrm{fixed-}w}\le0.5\ \mathrm{dB}$、位置损耗 $\Delta P_{\mathrm{loc}}\le3.0\ \mathrm{dB}$ 及动态海况可用率 $\Omega_{0.99}/\Omega_{0.95}$。

## 运行

在 MATLAB（R2022a 及以上，需 Statistics and Machine Learning Toolbox 与 Signal Processing Toolbox）中打开 `main_ris_dynamic.m`，按 F5 运行。

| 开关 / 配置 | 作用 |
|---|---|
| `profile = 'smoke'` | 快速端到端验证（1 种风速 × 2 个高度），结果写入 `results/smoke` |
| `profile = 'production'` | 论文完整配置（3 种风速 × 4 个高度），结果写入 `results` |
| `doCompute = false` | 不重新计算，只读取已保存的 `ris_dynamic.mat` 重绘全部图件 |
| `c.array.spotCoverage = 0.999` | 入射光斑弹道能量截取比例（默认 99.9%） |
| `c.delay.profile = 'nominal'` | 延迟档位：`'ideal'` (0 ms) / `'min'` (15.2 ms) / `'nominal'` (42.0 ms) / `'max'` (68.9 ms) |
| `c.delay.predictor = 'auto'` | 位姿预测器：`'ideal'` / `'hold'` / `'cv'` / `'ca'` / `'ar'` / `'harmonic'` / `'auto'` |
| `c.rx.coneAnchor = 'edge'` | 公共 RX 锚点：`'edge'`（靠法向边缘 + 余量）或 `'center'`（全海况鲁棒中心） |
| `c.run.parallel = true` | 自动检测 Parallel Computing Toolbox 并对候选程序启用 `parfor` |

- **断点续算**：运动轨迹、每个“风速 × 高度”条件及每个 RIS 程序均按输入参数与源码（含 `RIS_delay`）SHA-256 生成独立 checkpoint（`results/cache`），中断后重跑自动续算；只修改湍流、功率网格或绘图选项不会触发光学重算。

## 目录

```text
RIS_dynamic/
├─ main_ris_dynamic.m              一键入口（参数 → 计算 → 画图）
├─ README.md                       运行与目录说明
├─ 算法与图件说明.md                 v5 完整算法公式、模块说明与 Fig1–Fig9 图件说明
├─ 最优调相与延迟预测方案.md         直接最优调相、适用范围、延迟预测与正/逆对比报告
├─ algorithm/                      核心算法（不画图）
│   rd_config / rd_check / rd_run / rd_setup
│   rd_active_tiles                99.9% 入射光斑覆盖单元截取与入射波前预计算
│   rd_delay                       调用 ../RIS_delay (rdl_*) 的严格因果桥接与分窗协方差评估
│   rd_link_budget / rd_spot_model 链路预算前置参数汇总与圆孔径卷积光斑模型
│   rd_optimal_width               闭式初值 + PCHIP/Brent 最优光斑宽度直接求解
│   rd_design_direct               端到端直接最优调相生成（含可选一步割线校核）
│   rd_phase / rd_apply_program    向量化分层 Fermat 反解量化与预测→真实位姿常相位同步加载
│   rd_rx_direction                99.9% 覆盖单元的可达方向锥与公共 RX 出射方向
│   rd_service_region              逐高度精确求解的动态海况固定 RX 适用范围分析
│   rd_scene / rd_condition / rd_candidate   冻结场景、直接合成方案与复光场/MC 校验
│   rd_wave / rd_pixel_intensity   弹道复光场（Fresnel/CZT）+ 邻圈像素相干 + 散射晕
│   rd_ris_packets                 RIS 链路独立全 MC 光子包生成
│   rd_direct_mc / rd_surface / rd_crossing / rd_to_plane   无 RIS 粗糙海面直达 MC
│   rd_receiver / rd_capture / rd_compress / rd_map         有限倾斜孔径捕获与光强图
│   rd_link_metrics / rd_select / rd_rank / rd_evaluate / rd_tables   通信指标与导出
│   rd_cached / rd_cache_valid / rd_code_hash / rd_physical / rd_transport
├─ plots/                          画图模块（只读 ris_dynamic.mat）
│   plot_ris_dynamic / rd_plot_options / rd_fig_*.m（Fig1–Fig9）
├─ tests/RdPhysicsTest.m           19 项物理记账、严格因果防泄漏与 v5 算法单元测试
└─ results/                        运行输出：ris_dynamic.mat、6 张 CSV 表、figures/、cache/
```

`RIS_phase`、`RIS_delay`、`W_RIS`、`sea_wave`、`yimiao/fig3-7` 只被调用；所有 `RIS_dynamic` 缓存与结果均保存在 `RIS_dynamic/results` 下。

## 输出文件

| 文件 | 内容 |
|---|---|
| `results/ris_dynamic.mat` | 轻量结果结构体 `R`：位姿、等效抖动、五条链路曲线、直接宽度轨迹、RX 适用范围、延迟统计表、光强图 |
| `results/designs.csv` | 各条件下直接合成 RIS 程序的光斑统计、预测/真实覆盖率、单次合成耗时、复光场与 MC 增益对比 |
| `results/validation.csv` | 设计功率（30 dBm）下选中方案的复光场与独立 MC 对比 |
| `results/ranking.csv` | 达到 ABER/OP $=10^{-3}$ 所需的发射功率、最优方案与领先幅度 |
| `results/curves.csv` | 主湍流下五条链路的 ABER、OP、平均接收功率及对应程序编号 |
| `results/service_region.csv` | 逐高度计算的 99%/95% 可用立体角、等效半角、水平面积、固定宽度最大惩罚及推荐 RX 坐标 |
| `results/delay_summary.csv` | `min`/`nominal`/`max` 延迟档位下 6 种预测器的样本外位姿误差、等效抖动与功率代价 |
| `results/figures/fig1…fig9` | 9 幅 PNG 与可编辑 FIG 图件（见 `算法与图件说明.md` 第 4 节） |

## 单元测试

```matlab
cd RIS_dynamic
r = runtests('tests/RdPhysicsTest.m'); table(r)   % 19 项测试
```
