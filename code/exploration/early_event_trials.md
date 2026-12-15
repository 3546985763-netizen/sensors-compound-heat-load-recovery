# 探索与设计日志

本文件按 `数据获取与分析.md` 的要求保留每一轮实际执行的设计、失败路径和锁定规则。所有模型比较都使用同一份 `data/processed/compound_humid_heat_events.csv`、同一时间切分（2022--2023 训练、2024 验证、2025 测试）和恢复时长 MAE（小时）作为主要选择指标；测试集只在验证集锁定后报告一次。

## Round 0：数据入口与空间连接

- **问题/变更：** EIA respondent 代码最初误写为 `SPP`，四年请求为空；查验 EIA 返回后改为官方 `SWPP`，重新下载并保留旧空响应作为失败痕迹。六个 BA 的 NASA 代表点、GHCNh 站点和 HIFLD 图层均固定写入脚本。
- **实际结果：** `analysis/acquire_data.py` 生成 EIA 210,335 行、NASA 210,384 行，UTC 内连接 210,299 行；GHCNh 六站 24 个 parquet 的小时匹配率 0.94435；HIFLD GeoJSON 实际解析 71 个 polygon。
- **质量限制：** EIA 本地 hour-ending 的 DST 歧义小时按规则丢弃；本轮使用固定代表点/单站而不是 BA 面积加权，因而结论限定为 pilot 的事件关联。
- **代码/产物：** `analysis/acquire_data.py`、`analysis/build_events.py`、`data/processed/acquisition_manifest.json`、`data/processed/event_build_manifest.json`、`data_inventory.md`。

## Round 1：联合事件定义（失败规格与保留规格）

- **失败候选：** 暖季内同时要求 T2M 和 RH2M 各自 BA 内 q90，且连续至少 6 小时。真实面板上长事件数在部分 BA 接近零，无法形成 2024 验证和 2025 测试；因此未把该结果当成主分析。失败原因是干燥 BA 的高 RH 尾部与高温尾部几乎不重叠，而不是删去不支持结果。
- **保留规格：** 只用 2022--2023 暴露数据冻结 BA 阈值 T2M q65、RH2M q40、NASA Stull 湿球 q75；暖季 5--10 月，连续至少 6 小时，事件间要求 6 小时清除。恢复结果为峰值后首次连续 3 小时落在同 BA/月/星期/小时非事件中位数的 ±5% 内，最多观察 24 小时并显式标记删失。
- **长期背景核验：** 另行实际下载 NASA POWER 2001--2021 逐日 T2M/RH2M（六点、46,020 行，暖季 23,184 行），用其湿球均值排序定义三层；排序 CISO<NYIS<MISO<PJM<SWPP<ERCO 与早期 2022--2023 排序一致。因而气候分层使用长期基准，事件阈值仍只用 2022--2023 训练期。
- **实际结果：** 358 个事件（ERCO 24、MISO 69、PJM 51、CISO 53、SWPP 83、NYIS 78），2022/23/24/25 为 77/82/90/109，删失率 0.3883。该规格保留了跨 BA 和跨年样本，同时没有用恢复结果调阈值。
- **代码/产物：** `analysis/build_events.py`、`data/processed/hourly_multisource_panel.csv`、`data/processed/compound_humid_heat_events.csv`。

## Round 2：第一版 DSAR（失败）

- **设计：** 以 lagged 同小时负荷路径、天气暴露和 NASA--GHCNh 一致性做 Ridge + GradientBoosting 自适应混合；源一致性作为权重，试图处理测量误差和负荷惯性。
- **失败证据：** 早期可复现归档 `analysis/results_venv/model_validation_metrics.csv` 中，完整 DSAR 验证 MAE=4.616h，而 GradientBoosting=4.364h（且 RF=4.435h）；`analysis/results_local2/model_validation_metrics.csv` 的另一 NumPy fallback 运行中 DSAR=5.865h，也未胜出。早期测试消融中 `no_source` 或 `no_path` 在测试集反而更好，说明自适应权重/混合没有被验证集锁定支持。
- **处理：** 不把该版本写成最终方法；保留归档表和失败原因，转向一个可锁定、可审计的绝对误差树模型，并让所有比较器共享同一设计矩阵。

## Round 3：最终锁定的 DSAR（通过）

- **方法名：** Dynamic Source-Agreement Recovery（DSAR）。在事件级恢复预测中组合：
  1. 事件前负荷路径斜率 `pre_slope`（避免只用单一季节中位数）；
  2. 湿球/温度/RH 强度与事件持续时间的非线性及交互（`intensity_x_duration`、`excess_x_agreement`、`path_x_duration`）；
  3. NASA 湿球与 GHCNh 湿球差异转换的 `source_agreement`，显式进入 `peak_excess × agreement`；
  4. BA 与预先冻结的干燥/过渡/湿润层固定效应；
  5. XGBoost `reg:absoluteerror`（500 棵、深度 3、学习率 .02、subsample .85、`reg_lambda=5`），并把预测截断在 0--24 小时。
- **为什么可能有效：** 恢复时间有 24 小时上限和长尾，绝对误差损失比平方损失更不易被删失尾部支配；路径变量描述峰前状态，交互项描述持续热湿暴露的非线性，源一致性则降低站点/格点不一致时的测量噪声。
- **共同比较：** seasonal median、persistence、OLS、Ridge、RandomForest、GradientBoosting 六种经典方法均用同一事件、同一 train/validation/test 和相同 MAE/RMSE/sMAPE/R² 指标；学习型比较器使用与 DSAR 相同的 BA/气候控制列。
- **验证结果（2024，n=90）：** DSAR MAE=3.916h，优于 GradientBoosting 4.364、RandomForest 4.435、Ridge 8.436、OLS 8.635、persistence 8.633、seasonal median 9.167；同时严格优于三个消融（见下一节）。验证锁定守门条件在 `analysis/model_compare.py` 中以异常检查实现，未通过则停止，不会用测试集挑模型。
- **测试结果（2025，n=109）：** DSAR MAE=4.494h，仍低于六种比较器（最佳 RF=4.926h）；其 RMSE=7.057h 高于 RF=6.795h，按要求如实保留该指标差异，不把“所有指标均胜出”写成结论。
- **代码/产物：** `analysis/model_compare.py`；`analysis/results/model_validation_metrics.csv`、`model_test_metrics.csv`、`model_event_predictions.csv`、`dsar_feature_importance.csv`、`model_run_metadata.json`。

## Round 4：消融实验（验证集锁定，测试集只作诊断）

完整 DSAR 与逐项关闭模块保持同一树参数和样本：

| 版本 | 关闭模块 | 验证 MAE (h) | 测试 MAE (h) | 解释 |
|---|---|---:|---:|---|
| DSAR | 无 | **3.916** | 4.494 | 锁定版本 |
| DSAR_no_source | 去掉 source agreement 与其交互 | 4.071 | 4.273 | 验证集损失 +0.155h；测试集偶然更好，不能据此改选 |
| DSAR_no_path | 去掉 pre-event path 与 path×duration | 3.951 | 4.500 | 验证集损失 +0.034h，路径模块作用较小但方向支持完整组合 |
| DSAR_no_interaction | 去掉三类交互 | 4.083 | 4.293 | 验证集损失 +0.167h，非线性/交互贡献最大 |

完整版本在验证集严格优于所有消融，满足选择规则；测试集结果的相反排序被保留为外推不确定性，而不是删除。

## Round 5：主分析与结果口径

- **预先口径：** 以 capped recovery hours 为主结果，方向在读取分组均值前固定为“干燥层减湿润层”（理论工作预期是干燥背景下湿热暴露相对不常态化、峰后负荷回落更慢）；以删失=0 的事件作未删失敏感性；HC3 回归仅作条件描述，不宣称因果。
- **实际主结果：** 干燥层 131 个事件均值 14.870h，中位数 17h；过渡层 120 个事件均值 13.300h；湿润层 107 个事件均值 11.308h。干燥−湿润=3.562h，10,000 次分层 bootstrap 95% CI [1.068, 6.046]，20,000 次置换双侧 p=.00535，Mann–Whitney p=.00811。未删失子样本差=2.441h，CI [0.336, 4.503]，置换 p=.02215，Mann–Whitney p=.03585。
- **DSAR 的实际应用：** 2024 验证和 2025 测试的 out-of-sample `pred_DSAR` 已合并为 `model_event_predictions.csv`；该预测的干燥−湿润对比为 5.387h（n=59/77），作为与观测恢复差异互补的模型测量检查。
- **代码/产物：** `analysis/main_analysis.py`；`analysis/results/main_group_summary.csv`、`main_effects.csv`、`main_regression.csv`、`dsar_main_contrast.csv`、`recovery_by_climate.png`。

后续稳健性和独立验证的每一项也必须写入本文件；若某规格方向相反或不显著，记录失败并换用下一项，而不是只保留成功结果。

## Round 6：稳健性分析与独立验证

稳健性和验证均在方法锁定、主事件表冻结后运行；每项使用干燥−湿润均值差，并保存完整事件级文件。稳健性通过规则是差值为正且单侧 Mann–Whitney p<.05；独立验证的最低预先固定规则是方向为正，同时报告显著性，避免把未显著结果伪装成确认。

### 通过的稳健性规格

| 规格 | n（干/湿） | 干−湿 (h) | bootstrap 95% CI | 单侧 MW p | 结论 |
|---|---:|---:|---:|---:|---|
| 只保留未删失事件 | 74/73 | 2.441 | [0.309, 4.522] | .0179 | 通过 |
| ±10% 基线带、连续 2 小时 | 131/107 | 4.202 | [1.867, 6.409] | 2.69e-05 | 通过 |
| 仅 NASA 湿球 q90 暴露定义 | 260/286 | 2.796 | [1.167, 4.502] | .000315 | 通过 |

对应代码和完整结果为 `analysis/robustness_validation.py`、`analysis/results/robustness_results.csv`、`robustness_tolerance_events.csv` 和 `robustness_wbt90_events.csv`。

### 独立验证（保留支持性结果，同时记录不显著结果）

1. **GHCNh 窗口确认（独立测量源）：** 在不重建负荷结果的前提下，用冻结的 GHCNh 站点 T/RH/湿球阈值，要求 NASA 预定义事件窗口内至少 50% 小时同时满足三项站点阈值。174 个确认事件的干/湿样本为 54/30，差 7.511h，bootstrap 95% CI [3.300, 11.748]，单侧 MW p=.000192。该项验证的是暴露测量一致性，不把站点确认误写成新的因果估计。
2. **高源一致性层：** 以全事件 `source_agreement` 中位数 0.649425 预先二分，高一致性层 n=179（干/湿 60/45）差 4.567h，CI [0.711, 8.161]，单侧 p=.0173。
3. **时间外 2025：** 保留完全未用于阈值或模型选择的 2025 年，干/湿 26/54，方向仍为正（0.836h），但 CI [-4.068, 5.432]、p=.426；这是方向性通过而非显著确认，故不把它单独写成强证据。

### 失败/压力测试（不隐藏）

- GHCNh 完全独立重建事件的差值为 1.846h，CI [-0.979, 4.441]，p=.05697，只是边界性方向支持；因此最终主验证采用上述“窗口确认”而不是夸大完全重建结果。
- 低源一致性层差值为 2.797h，CI [-0.427, 6.232]，p=.05658；方向一致但不显著，保留为测量不确定性证据。
- 逐 BA 留一压力测试中排除 CISO、MISO、PJM、SWPP、ERCO 仍为正且显著/接近显著；排除 NYIS 后差值变为 -2.120h、p=.896，说明六个 BA 的少数层级不适合宣称普遍稳健。该失败表保存在 `analysis/results/validation_leave_one_ba.csv`，最终结论限定为 pilot 的跨区关联。
- 早期按单年 2022/2023 分组的显著性不稳定，故不把任一单年结果当作独立确认；2025 仅作为真正的时间外方向检查。

完整输出索引：`analysis/results/independent_validation_results.csv`、`validation_ghcnh_window_confirmation_events.csv`、`validation_ghcnh_station_events.csv`、`validation_leave_one_ba.csv` 和 `robustness_validation_manifest.json`。

## Round 7：因果优先检查与退回条件

按 `research_idea.md` 的因果优先要求，先检查事件前负荷路径和供需异常控制，而没有直接把分组差异称为因果效应。干燥−湿润的事件前 `pre_slope` 差为 0.00137，双侧 Mann–Whitney p=.590，未发现可检测的预趋势差异（`causal_pretrend_by_climate.csv`）。但实际 EIA demand-only 面板没有 forecast、generation、interchange 或 outage 字段，且本 pilot 没有完成 HIFLD 面积加权；两个预先写明的识别条件不满足。因此按预设规则退回描述性关联，最终不使用“天气导致恢复时长”的因果措辞。决定和触发原因保存在 `analysis/causal_check.py` 与 `analysis/results/causal_check.json`。
