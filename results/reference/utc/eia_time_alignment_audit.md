# EIA 小时时间对齐复核

复核日期为 2026 年 12 月 1 日。本文档保存校正复核的关键输出。原始数据、历史实验产物及论文图件保留原有版本。

## 问题与复现

- [EIA API 频率定义](https://api.eia.gov/v2/electricity/rto/region-data/?api_key=DEMO_KEY) 将 `hourly` 标为 `hourly (UTC)`，定义为 `One data point for each hour in UTC time.`。 `local-hourly` 是单独的频率。
- [原采集脚本](../../../code/acquire_data.py) 请求 `frequency=hourly`，随后在 `tidy_eia` 以各区当地时区定位时间后转为 UTC。该操作将已是 UTC 的需求记录推迟了 4 至 8 小时，并在夏令时切换中丢弃了 48 条合法记录。辅助供需面板也采用了原时间转换。
- 在临时目录中保留原分析子目录结构。使用缓存的 [EIA 与 NASA POWER 原始文件和 GHCNh 站点文件](../../../data/raw)，复制 [长期气候背景汇总](../../../data/reference/common/climate_baseline_2001_2021_summary.csv)。将 `tidy_eia` 中给 `frame["period"]` 赋值的一行改成 `frame["period"] = local.dt.tz_localize("UTC")`。
- 用项目的 `.analysis_venv` 按顺序运行 `analysis/acquire_data.py`、`analysis/build_events.py`、`analysis/main_analysis.py`、`analysis/model_compare.py` 和 `analysis/robustness_validation.py`，均使用默认参数。模型流程触发预定验证约束时停止，现象复核可独立继续。
- 正文中原版预测表逐格核对了 110 个统计量。原主图的输入与 `main_group_summary.csv` 及 `main_contrasts.csv` 相符。主文中随机森林绝对误差中位数根据 `model_test_predictions.csv` 修订为 3.114 小时。

## 校正复核输出

| 记录 | 原分析 | UTC 对齐复核 |
| --- | ---: | ---: |
| EIA 整理后的小时记录 | 210335 | 210383 |
| NASA POWER 小时记录 | 210384 | 210384 |
| EIA 和 NASA POWER 匹配记录 | 210299 | 210383 |
| 复合湿热事件 | 358 | 358 |

主比较的干燥、过渡和湿润组分别有 131、120 和 107 个事件，平均恢复时长分别为 15.099237、12.908333 和 11.373832 小时。校正后双侧置换检验 p = 0.00314984，双侧 Mann–Whitney p = 0.00258027，输出见复现生成的 `main_contrasts.csv`。

| 分析 | 总事件数 | 干燥减湿润均值差（小时） | 事件 bootstrap 95% CI（小时） |
| --- | ---: | ---: | --- |
| 主比较 | 358 | 3.725405 | [1.297840, 6.083493] |
| 仅未删失 | 223 | 2.534247 | [0.698288, 4.479452] |
| 放宽恢复定义 | 358 | 4.107370 | [1.813512, 6.229600] |
| 湿球第 90 百分位重建 | 765 | 2.758042 | [1.139161, 4.429100] |
| 仅 2025 年 | 109 | 2.210826 | [-2.501567, 6.733761] |
| GHCNh 独立阈值重建 | 370 | 2.244540 | [-0.408642, 5.015539] |
| GHCNh 原事件窗口确认 | 174 | 7.381481 | [3.347963, 11.326204] |
| 高源一致性 | 179 | 5.111111 | [1.404583, 8.655556] |
| 低源一致性 | 179 | 2.691731 | [-0.438749, 5.991106] |
| 剔除 NYIS | 280 | -1.336096 | [-4.099872, 1.423091] |

校正复核保留了全样本正向组差。仅 2025 年以及站点独立重建的区间跨零。剔除 NYIS 后点估计反向。该比较的样本内解释仍受平衡区构成约束。

模型复核保存了原验证规则报出的平均绝对误差，单位为小时。

```text
RuntimeError: {'DSAR_validation_guard_failed': {'full': 4.7106194496154785, 'best_comparator': 4.847270401576475, 'ablations': {'no_source': 4.551165580749512, 'no_path': 4.785329341888428, 'no_interaction': 4.555632591247559}}}
```

由于两个消融版本的验证误差低于完整模型，原运行规则在验证阶段停止。尚无相同锁定流程下的校正后独立测试结果。

## 机制与供需诊断

用 UTC 面板运行 `analysis/deepening/mechanism_exploration.py`、`mechanism_analysis.py`、`mechanism_relief_fast.py` 和 `mechanism_robustness.py`。这些步骤沿用原模型、候选项和重抽样规则。F2 的 Holm 校正仍以原五项核心交互作为同一族。

| 校正后的 F2 交互（输出行） | 事件数 | 系数 | HC3 95% CI | Holm p |
| --- | ---: | ---: | ---: | ---: |
| F2_recovery_main | 238 | 2.319187 | [0.188457, 4.449917] | 0.131595 |
| F2_peak_path | 238 | 0.020324 | [-0.002586, 0.043234] | 0.246249 |
| F2_baseline_wbt_mean_standardized | 238 | -1.439298 | [-3.357851, 0.479256] | 0.282927 |
| F2_baseline_wbt_p90_standardized | 238 | -0.709261 | [-2.883885, 1.465362] | 0.522661 |
| F2_GHCNh_station_peak | 232 | 1.679664 | [0.359964, 2.999364] | 0.063055 |

供需诊断将 `analysis/acquire_eia_aux.py` 的 `tidy` 中辅助字段的小时标签同样直接解析为 UTC，再运行 `analysis/deepening/auxiliary_mechanism.py`。整理后辅助长表和宽表分别有 840367 和 210315 条记录。主面板与辅助表匹配的实际负荷数值一致。峰后 6 小时的 356 个有效事件回归中，湿润组系数为 −0.162004 小时，95% CI [−3.002074, 2.678066]，p = 0.910981。峰值异常系数为 34.142425 小时/单位比例，p = 1.97 × 10⁻¹³。输出见 `eia930_aux_merge_manifest.json` 和 `eia930_aux_regressions.csv`。

### 间接路径（小时）

来源为 UTC 重跑生成的 `f1_f3_mediation_robustness.csv`。

| 输出行 | 事件数 | 估计 | 事件 bootstrap 95% CI |
| --- | ---: | ---: | ---: |
| F1_main_capped | 238 | 4.337028 | [1.320052, 7.029398] |
| F1_tolerance10_twohours | 238 | 6.621462 | [3.521181, 9.574277] |
| F1_uncensored | 146 | 0.922826 | [-1.345076, 3.788204] |
| F1_log_peak_measure | 238 | 3.343398 | [0.258850, 6.341612] |
| F3_duration_capped | 238 | 1.446245 | [-0.257861, 3.459995] |
| F3_duration_tolerance10 | 238 | 1.877327 | [0.445453, 3.336060] |
| F3_duration_uncensored | 146 | -0.288925 | [-1.527248, 0.841219] |
| F3_cumulative_capped | 238 | 0.277454 | [-2.770281, 3.290188] |
| F3_cumulative_tolerance10 | 238 | 1.102797 | [-1.683537, 3.455088] |

### 剂量升高时组差改变量（小时）

来源为 UTC 重跑生成的 `b4_intensity_mitigation.csv`。

| 输出行 | 事件数 | 估计 | 事件 bootstrap 95% CI |
| --- | ---: | ---: | ---: |
| B4_NASA_peak_intensity | 238 | 4.161210 | [0.313547, 8.034439] |
| B4_NASA_peak_intensity_tolerance10 | 238 | 3.820716 | [0.925402, 7.264958] |
| B4_NASA_mean_intensity | 238 | 2.591784 | [-0.882955, 5.803609] |
| B4_NASA_mean_intensity_tolerance10 | 238 | 2.116542 | [-0.798520, 4.757545] |
| B4_GHCNh_station_intensity | 232 | 6.414767 | [1.236226, 11.937238] |

### 峰后湿球降幅较大时组差缩小量（小时）

来源为 UTC 重跑生成的 `b3_relief_equivalence.csv`。

| 输出行 | 事件数 | 估计 | 事件 bootstrap 95% CI |
| --- | ---: | ---: | ---: |
| B3_NASA_3h | 238 | -5.558588 | [-9.102711, -1.788437] |
| B3_NASA_6h | 238 | -5.355770 | [-9.007833, -1.829958] |
| B3_NASA_12h | 238 | -4.485291 | [-7.901187, -1.126389] |
| B3_GHCNh_WBT_6h | 232 | 2.168453 | [-0.658261, 4.904637] |
| B3_tolerance10_WBT_6h | 238 | -3.465470 | [-6.640690, -0.271889] |

峰后湿球缓解沿用原定 0.890454 小时作为比较界限。峰值与平均剂量的 bootstrap 区间是逐项区间。F2 与剂量分析的部分估计来自同一回归，不能视为独立证据。
