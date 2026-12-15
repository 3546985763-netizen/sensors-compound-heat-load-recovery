from csv import DictReader
from itertools import groupby
import re

from repo_paths import DSAR, MECHANISMS, REFERENCE, RESULTS, relative

A = RESULTS
D = MECHANISMS
MODEL = DSAR / "legacy"
OUT = RESULTS / "tables"
PAPER = REFERENCE / "paper"

def read(folder, filename):
    with (folder / filename).open(newline="", encoding="utf-8") as file:
        return list(DictReader(file))

def number(v, digits=3):
    f = float(v)
    if f and abs(f) < .5 * 10 ** -digits:
        if abs(f) < 1e-8:
            return "$0$" if not f else scientific(f)
        digits = max(digits, 5)
    return f"{f:.{digits}f}"

def integer(x):
    return str(int(float(x)))

def scientific(x):
    coefficient, exponent = f"{x:.2e}".split("e")
    return rf"\({coefficient}\times10^{{{int(exponent)}}}\)"

def pval(x):
    f = float(x)
    return scientific(f) if 0 < f < .0001 else f"{f:.3g}"

def ci(lo, hi, digits=3):
    return rf"\([{number(lo,digits)},\,{number(hi,digits)}]\)"

def row(*values):
    return " & ".join(values) + r" \\"

def colspec(widths, raw=None):
    return "@{}" + "".join(
        r">{\raggedright\arraybackslash}" + f"p{{{width}\\linewidth}}" if idx == 0 else
        r">{\centering\arraybackslash}" + f"p{{{width}\\linewidth}}"
        for idx, width in enumerate(widths)
    ) + "@{}"

def tabular(widths, header, values):
    return "\n".join([rf"\begin{{tabular}}{{{colspec(widths)}}}", r"\toprule",
                      row(*header), r"\midrule", *values, r"\bottomrule", r"\end{tabular}"])

def panel(letter, title, widths, header, values):
    return "\n".join([r"\par\smallskip", rf"\noindent\textbf{{{letter}\quad {title}}}\par\smallskip",
                      tabular(widths, header, values)])

def table(title, label, body, note, sources, placement="H"):
    return "\n".join([
        "% 统计来源：" + "、".join(relative(x) for x in sources),
        rf"\begin{{table}}[{placement}]", r"\centering", rf"\caption{{{title}}}", rf"\label{{{label}}}",
        r"\small", r"\setstretch{1.12}", r"\setlength{\tabcolsep}{3pt}", r"\renewcommand{\arraystretch}{1.18}",
        body, r"\par\medskip", r"\begin{minipage}{0.97\linewidth}\footnotesize\raggedright",
        note, r"\end{minipage}", r"\end{table}",
    ])

METHODS = {
    "seasonal_median": "训练期中位数", "persistence": "持续性预测", "OLS": "普通最小二乘",
    "Ridge": "岭回归", "RandomForest": "随机森林", "GradientBoosting": "梯度提升", "DSAR": "DSAR",
}
MODES = {"full":"完整 DSAR", "no_source":"去除源一致性",
         "no_path":"去除事件前负荷斜率", "no_interaction":"去除显式交互项"}

def models(is_ablation):
    validation, test = ("ablation_validation_metrics.csv", "ablation_metrics.csv") if is_ablation else (
        "model_validation_metrics.csv", "model_test_metrics.csv")
    values = []
    for i, (file, cohort) in enumerate(zip([validation, test],
                                         ["A\\quad 2024 年验证集（90 个事件）",
                                          "B\\quad 2025 年测试集（109 个事件）"])):
        if i:
            values.append(r"\midrule")
        values.append(rf"\multicolumn{{6}}{{@{{}}l}}{{\textbf{{{cohort}}}}} \\")
        for r in read(MODEL, file):
            label = MODES[r["mode"]] if is_ablation else METHODS[r["method"]]
            metrics = ("MAE_h", "RMSE_h", "sMAPE", "within_12h", "R2")
            entries = [label, *(number(r[k]) for k in metrics)]
            complete = r["mode"] == "full" if is_ablation else r["method"] == "DSAR"
            if complete:
                entries = [rf"\textbf{{{v}}}" for v in entries]
            values.append(row(*entries))
    title = "DSAR 的组件消融比较" if is_ablation else "DSAR 与经典方法的恢复时长预测表现"
    note = (
        "各版本用相同事件、时间切分和估计器。移除源一致性或事件前负荷斜率时，同时移除包含该项的乘积项。"
        "完整模型依据 2024 年 MAE 锁定，2025 年只用于评估。各指标定义同表~\\ref{tab:results-models}。"
        if is_ablation else
        "各方法使用相同的事件切分。2022--2023 年 159 个事件用于训练，2024 年用于验证和选型，2025 年用于测试。"
        "四个学习型对照与 DSAR 使用共同输入，两个简单基准使用历史记录。预测目标是按完整事件资料构建的有上限恢复时间，"
        "右删失事件记录为 24 小时。sMAPE 和误差不超过 12 小时的比例均以小数表示，MAE 为主要评价指标。"
    )
    return table(title, "tab:results-ablation" if is_ablation else "tab:results-models",
                 tabular([.30,.115,.115,.105,.135,.09],
                         ("方法或版本" if is_ablation else "方法", "MAE（小时）", "RMSE（小时）",
                          "sMAPE", "误差 $\\leq$12 小时", "$R^2$"), values),
                 note, [MODEL / validation, MODEL / test, MODEL / "model_run_metadata.json"], placement="htbp")

def group_summary():
    names = {"dry": "干燥", "transition": "过渡", "humid": "湿润"}
    group_file = "main_group_summary.csv"
    contrast_file = "main_contrasts.csv"
    rows_a, rows_b = [], []
    for r in read(A, group_file):
        rows_a.append(row(names[r["climate_tier"]], r["n_events"], r["n_ba"],
                          number(r["mean_recovery_h"]), number(r["median_recovery_h"],0),
                          number(r["sd_recovery_h"]), number(float(r["censored_rate"])*100,1),
                          number(r["mean_duration_h"]), number(r["mean_source_agreement"])))
    for r in read(A, contrast_file):
        label = "全样本" if r["sample"] == "all_events" else "未删失事件"
        rows_b.append(row(label, f"{r['n_dry']}/{r['n_humid']}",
                          f"{number(r['dry_mean_h'])}/{number(r['humid_mean_h'])}",
                          number(r["difference_h"]), ci(r["ci_low_95_h"], r["ci_high_95_h"]),
                          pval(r["permutation_p_two_sided"]), pval(r["mannwhitney_p_two_sided"])))
    body = "\n".join([
        panel("A","按气候背景分组",[.11,.08,.075,.10,.10,.10,.105,.11,.105],
              ["气候组","事件数","区数",r"\shortstack{恢复\\均值}",r"\shortstack{恢复\\中位数}",
               r"\shortstack{恢复\\SD}","删失率（\\%）",r"\shortstack{事件持续\\均值}",r"\shortstack{源一致性\\均值}"], rows_a),
        panel("B","干燥组减湿润组的均值差",[.14,.115,.17,.095,.155,.125,.095],
              ["样本","$n$（干/湿）",r"\shortstack{恢复均值\\（干/湿）}","均值差","95\\% CI",
               r"\shortstack{置换检验\\$p$}",r"\shortstack{秩检验\\$p$}"], rows_b),
    ])
    return table("恢复时长的分组摘要与原始组间差异","tab:supp-groups",body,
                 "恢复时长及持续时间均以小时为单位。组均值对事件等权，观察上限为 24 小时。"
                 "B 的区间按气候组分层重抽样 10\\,000 次，两项检验均为双侧。",
                 [A / group_file, A / contrast_file])

TERM = {
    "Intercept":"截距", "duration":"事件持续时间", "peak_excess":"峰值负荷异常",
    "wbt_peak":"事件内最高湿球温度", "pre_slope":"事件前负荷斜率", "source_agreement":"源一致性",
    "abs_forecast_error_peak_pct":"峰时绝对预测误差率", "balance_abs_peak_pct":"峰时绝对供需残差率",
    "abs_forecast_error_pct_mean_event":"事件内平均绝对预测误差率",
    "balance_abs_pct_mean_event":"事件内平均绝对供需残差率",
    "abs_forecast_error_pct_mean_post6":"峰后平均绝对预测误差率",
    "balance_abs_pct_mean_post6":"峰后平均绝对供需残差率",
    "wind_change_6h":"风速变化",
}
def term(raw):
    if raw in TERM:
        return TERM[raw]
    if "C(climate_tier," in raw:
        name = "湿润组" if "[T.humid]" in raw else "过渡组"
        return name + (" $\\times$ 风速变化" if raw.endswith(":wind_change_6h") else "")
    matched = re.fullmatch(r"C\((year|ba)\)\[T\.([^\]]+)\]", raw)
    assert matched, raw
    domain, value = matched.groups()
    return f"{value} 年" if domain == "year" else f"平衡区 {value}"

def regression_row(r, coef, se, low, high, p):
    return row(term(r["term"]), number(r[coef]), number(r[se]), ci(r[low],r[high]), pval(r[p]))

def adjusted():
    filename = "main_regression.csv"
    data = read(A, filename)
    return table("恢复时长的描述性条件回归","tab:supp-adjusted",
                 tabular([.29,.13,.15,.21,.115],
                         ["回归项","系数","HC3 SE","95\\% CI","$p$"],
                         [regression_row(r,"coefficient","std_error_HC3","ci_low_95","ci_high_95","p_value")
                          for r in data]),
                 rf"干燥组为参照。样本包含六个平衡区的 {data[0]['n']} 个事件，$R^2={number(data[0]['r_squared'])}$。"
                 "HC3 SE 为异方差稳健标准误。峰值负荷异常以相对基线的比例计。",
                 [A / filename])

def robustness():
    folders = ["robustness_results.csv", "independent_validation_results.csv", "validation_leave_one_ba.csv"]
    settings = {
        "uncensored_only":"仅未删失事件", "tolerance_10pct_two_hours":r"$\pm10\%$、连续 2 小时",
        "nasa_wetbulb_q90_only":r"仅 NASA 湿球 $q_{90}$",
        "ghcnh_window_confirmation_ge50pct":"站点联合阈值确认",
        "ghcnh_station_only_exposure":"站点阈值重建", "2025_time_out":"2025 年",
        "high_source_agreement":"高源一致性层", "low_source_agreement":"低源一致性层",
    }
    headings = ["设定","总 $n$", "$n$（干/湿）",r"\shortstack{恢复均值\\（干/湿）}","均值差","95\\% CI","单侧 $p$","方向"]
    panels = []
    for letter, title, f in zip("ABC",["稳健性设定","气象测量与时间检查","留一平衡区检查"],folders):
        values = []
        for r in read(A, f):
            label = ("剔除 " + r["excluded_ba"]) if letter == "C" else settings[r["analysis"]]
            values.append(row(label,r["n_total"],f"{r['n_dry']}/{r['n_humid']}",
                              f"{number(r['dry_mean_h'])}/{number(r['humid_mean_h'])}",
                              number(r["dry_minus_humid_h"]),ci(r["bootstrap_ci_low_h"],r["bootstrap_ci_high_h"]),
                              pval(r["one_sided_mannwhitney_p"]), "同向" if r["direction_pass"] == "True" else "反向"))
        panels.append(panel(letter,title,[.205,.06,.095,.15,.085,.15,.093,.056],headings,values))
    return table("恢复差异的稳健性、气象测量与留一检查","tab:supp-checks", "\n".join(panels),
                 "干湿组按事件等权，均值和均值差均以小时计。总样本数可包含过渡组。"
                 "区间按气候组内重抽样 3\\,000 次，$p$ 值来自备择为干燥组较长的单侧 Mann--Whitney 检验。"
                 "A 的判据为正向且 $p<0.05$，B 保留方向与检验值，C 用于判断是否依赖单个平衡区。"
                 "站点确认要求至少一半的原事件窗口小时同时达到三个站点阈值。高、低源一致性按中位数 0.649 分层。",
                 [A / f for f in folders])

MEDIATION = {
    "F1_main_capped":("峰值异常，主口径","支持"),
    "F1_tolerance10_twohours":("峰值异常，替代恢复","支持"),
    "F1_log_peak_measure":("峰值异常，对数变换","支持"),
    "F1_uncensored":("峰值异常，仅未删失","精度不足"),
    "F3_duration_capped":("持续时间，主口径","初步支持"),
    "F3_duration_tolerance10":("持续时间，替代恢复","初步支持"),
    "F3_duration_uncensored":("持续时间，仅未删失","未获支持"),
    "F3_cumulative_capped":("累计湿球暴露，主口径","未获支持"),
    "F3_cumulative_tolerance10":("累计湿球暴露，替代恢复","不能确认"),
}
def mediation():
    robust = "f1_f3_mediation_robustness.csv"
    early = "mechanism_mediation.csv"
    lookup = {r["analysis"]:r for r in read(D, robust)}
    a = [
        row(label,r["n"],number(r["indirect"]),ci(r["event_boot_ci_low"],r["event_boot_ci_high"]),
            ci(r["cluster_boot_ci_low"],r["cluster_boot_ci_high"]),status)
        for key,(label,status) in MEDIATION.items() for r in [lookup[key]]
    ]
    b = [
        row(MEDIATION[{"F3_duration_main":"F3_duration_capped","F3_cumulative_main":"F3_cumulative_capped"}.get(r["analysis"],r["analysis"])][0],
            r["n"], number(r["a_climate_to_mediator"]), number(r["b_mediator_to_outcome"]),
            number(r["indirect"]),number(r["direct"]))
        for r in read(D, early)
    ]
    body = "\n".join([
        panel("A","间接路径的两类区间",[.285,.07,.10,.19,.19,.095],
              ["路径与规格","$n$", "间接路径",r"\shortstack{事件重抽样\\95\% CI}",
               r"\shortstack{平衡区内分层\\95\% CI}","判断"],a),
        panel("B","路径组成的点估计",[.31,.08,.125,.125,.125,.125],
              ["路径与规格","$n$","$a$","$b$","$ab$","气候直接项"],b),
    ])
    return table("峰值异常、持续时间和累计湿球暴露的统计路径","tab:supp-mediation",body,
                 "各规格覆盖干湿两组的四个平衡区。间接路径和气候直接项以小时计。$a$ 为气候组与中间变量的系数，"
                 "$b$ 为该中间变量与恢复时间的条件回归系数，单位随中间变量而变。"
                 "两类区间分别来自 3\\,000 次事件重抽样和 1\\,000 次平衡区内分层事件重抽样。"
                 "峰值异常路径和持续暴露路径的研究意义界限分别为 2 小时和 1 小时。",
                 [D / robust,D / early])

def f2():
    names = {
        "F2_recovery_main":("恢复方程，NASA 峰值","小时/摄氏度"),
        "F2_peak_path":("峰值异常方程","比例/摄氏度"),
        "F2_baseline_wbt_mean_standardized":("长期湿球均值","小时"),
        "F2_baseline_wbt_p90_standardized":("长期湿球第 90 百分位","小时"),
        "F2_GHCNh_station_peak":("恢复方程，站点替代","小时/摄氏度"),
    }
    base, leave, stress = ("f2_interaction_robustness.csv","f2_leave_one_ba.csv","f2_pre_stress_refutation.csv")
    a = [
        row(*names[r["analysis"]], r["n"], number(r["coef"], 5 if r["analysis"]=="F2_peak_path" else 3),
            ci(r["ci_low"], r["ci_high"],5 if r["analysis"]=="F2_peak_path" else 3),
            pval(r["p_hc3"]), pval(r["p_holm_family"]))
        for r in read(D,base)
    ]
    b = [
        row("剔除 "+r["omitted_ba"],r["n"],number(r["coef"]),ci(r["ci_low"],r["ci_high"]),pval(r["p_hc3"]))
        for r in read(D,leave)
    ]
    c = [
        row({"pre_slope":"事件前负荷斜率","pre_volatility":"事件前负荷波动"}[r["variable"]],
            r["n"],number(r["adjusted_dry_minus_humid"],6),ci(r["ci_low"],r["ci_high"],6),
            pval(r["p_hc3"]),number(r["meaningful_bound_25pct_sd"],6))
        for r in read(D,stress)
    ]
    body = "\n".join([
        panel("A","核心交互",[.211,.107,.055,.10,.184,.103,.105],
              ["设定","单位","$n$","系数","HC3 95\\% CI","$p$","Holm $p$"],a),
        panel("B","逐一排除平衡区",[.245,.10,.14,.22,.14],
              ["设定","$n$","系数","HC3 95\\% CI","$p$"],b),
        panel("C","事件前负荷压力代理",[.225,.07,.125,.245,.12,.125],
              ["变量","$n$","干湿组差","HC3 95\\% CI","$p$",r"\shortstack{等效范围\\半宽}"],c),
    ])
    return table("湿热强度交互与事件前压力代理","tab:supp-interactions",body,
                 "A、C 覆盖四个平衡区。A 的连续气候背景和湿球强度同时标准化，两项连续背景的系数以小时计。"
                 "B 的单位为小时/摄氏度，每次覆盖三个平衡区，$p$ 值未纳入 Holm 校正。"
                 "C 的等效范围以零为中心，半宽为该变量在干湿两组合并样本中标准差的四分之一。"
                 "交互与压力代理的已报告统计量为系数、区间和 $p$ 值。",
                 [D / f for f in [base,leave,stress]])

AUX_GROUP = {
    "abs_forecast_error_peak_mwh":"峰时绝对预测误差（MWh）",
    "abs_forecast_error_peak_pct":r"峰时绝对预测误差率（\%）",
    "balance_abs_peak_mwh":"峰时绝对供需残差（MWh）",
    "balance_abs_peak_pct":r"峰时绝对供需残差率（\%）",
    "forecast_error_mwh_mean_event":"事件内平均预测误差（MWh）",
    "abs_forecast_error_mwh_mean_event":"事件内平均绝对预测误差（MWh）",
    "abs_forecast_error_pct_mean_event":r"事件内平均绝对预测误差率（\%）",
    "balance_abs_mwh_mean_event":"事件内平均绝对供需残差（MWh）",
    "balance_abs_pct_mean_event":r"事件内平均绝对供需残差率（\%）",
    "abs_forecast_error_pct_mean_post6":r"峰后 6 小时平均绝对预测误差率（\%）",
    "balance_abs_pct_mean_post6":r"峰后 6 小时平均绝对供需残差率（\%）",
    "demand_load_abs_diff_event_max":"事件内最大主辅负荷差（MWh）",
}
AUX_MODELS = {
    "aux_peak_forecast_error":"峰时诊断量",
    "aux_event_forecast_error":"事件内诊断量",
    "aux_post6_anomaly":"峰后 6 小时诊断量",
    "aux_peak_ba_fe_no_climate":"峰时诊断量及平衡区固定效应",
}
def auxiliary():
    group, model = "eia930_aux_group_contrasts.csv", "eia930_aux_regressions.csv"
    widths = [.313,.10,.118,.118,.161,.107]
    a = [
        row(AUX_GROUP[r["variable"]],f"{r['n_dry']}/{r['n_humid']}",
            rf"\shortstack{{{number(r['dry_mean'],2)}\\({number(r['dry_median'],2)})}}",
            rf"\shortstack{{{number(r['humid_mean'],2)}\\({number(r['humid_median'],2)})}}",
            number(r["dry_minus_humid"],2),pval(r["mw_p_two_sided"]))
        for r in read(D,group)
    ]
    mod_header = row("回归项","系数","HC3 SE","$p$","95\\% CI","")
    b = []
    for i,(analysis, records) in enumerate(groupby(read(D,model), key=lambda r:r["analysis"])):
        entries = list(records)
        if i:
            b.append(r"\addlinespace[0.5em]")
        b.append(rf"\multicolumn{{6}}{{@{{}}l}}{{\textit{{{AUX_MODELS[analysis]}（$n={integer(entries[0]['n'])}$，$R^2={number(entries[0]['r2'])}$）}}}} \\*")
        for r in entries:
            b.append(row(term(r["term"]),number(r["coef"]),number(r["se_hc3"]),
                         pval(r["p"]),ci(r["ci_low"],r["ci_high"]),""))
    return "\n".join([
        rf"% 统计来源：{relative(D/group)}、{relative(D/model)}。",
        r"\begingroup\small\setstretch{1.08}\setlength{\tabcolsep}{3pt}\renewcommand{\arraystretch}{1.13}",
        r"\setlength{\LTcapwidth}{\linewidth}",
        rf"\begin{{longtable}}{{{colspec(widths)}}}",
        r"\caption{EIA 供需记录诊断的组间比较与恢复时长回归}\label{tab:supp-supply} \\",
        r"\endfirsthead",
        r"\multicolumn{6}{@{}l}{表~\thetable\quad EIA 供需记录诊断（续）} \\",
        mod_header, r"\midrule",
        r"\endhead",
        r"\bottomrule",
        r"\endfoot",
        r"\toprule",
        r"\multicolumn{6}{@{}l}{\textbf{A\quad 诊断量的组间比较}} \\*",
        row("指标","$n$（干/湿）",r"\shortstack{干燥组\\均值\\（中位数）}",r"\shortstack{湿润组\\均值\\（中位数）}","干湿组差","双侧 $p$"),
        r"\midrule", *a, r"\midrule",
        r"\multicolumn{6}{@{}l}{\textbf{B\quad 恢复时长的条件回归}} \\*",
        mod_header, r"\midrule", *b,
        r"\end{longtable}",
        r"\noindent\footnotesize{}"
        "预测误差以实际需求减去日前预测表示，供需残差为净发电减去实际需求和总净互联交换量。"
        "各比率以实际需求归一化。A 的 $p$ 值来自双侧 Mann--Whitney 检验。B 的估计样本包括六个平衡区的 356 个有效事件。"
        "气候项以干燥组为参照，平衡区固定效应规格以 CISO 为参照，年份指示项以 2022 年为参照。",
        r"\par\endgroup"
    ])

RELIEF = {
    "B3_NASA_3h":"NASA 3 小时", "B3_NASA_6h":"NASA 6 小时", "B3_NASA_12h":"NASA 12 小时",
    "B3_GHCNh_WBT_6h":"站点 6 小时", "B3_tolerance10_WBT_6h":"NASA 6 小时，替代恢复",
}
DOSE = {
    "B4_NASA_peak_intensity":"NASA 峰值",
    "B4_NASA_peak_intensity_tolerance10":"NASA 峰值，替代恢复",
    "B4_NASA_mean_intensity":"NASA 平均值",
    "B4_NASA_mean_intensity_tolerance10":"NASA 平均值，替代恢复",
    "B4_GHCNh_station_intensity":"GHCNh 站点强度",
}
def mitigation():
    relief,dose,models,counts = ("b3_relief_equivalence.csv","b4_intensity_mitigation.csv",
                                 "mechanism_regressions.csv","mechanism_correlations.csv")
    a = [
        row(RELIEF[r["analysis"]],r["n"],number(r["coef"]),ci(r["ci_low"],r["ci_high"]),
            pval(r["p_hc3"]),number(r["gap_shrink_q25_q75"]),ci(r["shrink_boot_ci_low"],r["shrink_boot_ci_high"]),
            "排除" if r["excludes_meaningful_25pct_shrink"] == "True" else "未排除")
        for r in read(D,relief)
    ]
    b = [
        row(DOSE[r["analysis"]],r["n"],number(r["coef"]),ci(r["ci_low"],r["ci_high"]),
            pval(r["p_hc3"]),f"{number(r['q25'],2)}/{number(r['q75'],2)}",
            number(r["gap_change_q25_q75"]),ci(r["gap_change_boot_ci_low"],r["gap_change_boot_ci_high"]))
        for r in read(D,dose)
    ]
    c1 = [
        regression_row(r,"coef","se_hc3","ci_low","ci_high","p")
        for r in read(D,models)
        if r["analysis"]=="B3_wind_relief" and r["term"].endswith("wind_change_6h")
    ]
    c2 = [
        row({"wind_change_6h":"风速变化","precip_sum_6h":"累计降水"}[r["x"]],
            {"all":"全样本","uncensored":"未删失"}[r["sample"]],r["n"],
            number(r["pearson_r"]),pval(r["pearson_p"]),number(r["spearman_r"]),pval(r["spearman_p"]))
        for r in read(D,counts) if r["x"] in ["wind_change_6h","precip_sum_6h"]
    ]
    body = "\n".join([
        panel("A","峰后湿球下降",[.179,.061,.08,.157,.090,.091,.174,.075],
              ["规格","$n$","交互项","HC3 95\\% CI","$p$","缩小量","缩小量 95\\% CI","主要缓解"],a),
        panel("B","湿球超阈值剂量",[.175,.05,.07,.15,.088,.098,.085,.156],
              ["规格","$n$","交互项","HC3 95\\% CI","$p$",r"$q_{25}/q_{75}$","组差变化","变化 95\\% CI"],b),
        panel("C","峰后 6 小时风速与降水诊断",[.29,.125,.125,.20,.125],
              ["风速回归项","系数","HC3 SE","95\\% CI","$p$"],c1),
        r"\par\smallskip",
        tabular([.155,.12,.075,.132,.11,.135,.11],
                ["指标","样本","$n$","Pearson $r$","$p$","Spearman $r_s$","$p$"],c2),
    ])
    return table("湿球缓解与暴露剂量检验","tab:supp-mitigation",body,
                 "A 的缩小量为低缓解水平的组差减高缓解水平的组差。区间上界低于 0.890 小时才排除主要缓解。"
                 "B 的组差变化为高剂量组差减低剂量组差，各规格的剂量四分位数以摄氏度计。"
                 "A、B 的交互项单位为小时/摄氏度，组差量单位为小时并使用事件 bootstrap 区间，样本覆盖四个干湿组平衡区。"
                 "C 为探索性诊断，风速回归使用六个平衡区的 358 个事件，并纳入持续时间、峰值负荷异常、"
                 "事件前负荷斜率、气候组和年份。",
                 [D/f for f in [relief,dose,models,counts]])

def extract_table(filename, label):
    source = (PAPER / filename).read_text(encoding="utf-8")
    marker = source.index(r"\label{" + label + "}")
    environment = "longtable" if label == "tab:supp-supply" else "table"
    start = source.rindex(r"\begin{" + environment + "}", 0, marker)
    end_marker = r"\end{" + environment + "}"
    end = source.index(end_marker, marker) + len(end_marker)
    return source[start:end]


def by_key(folder, filename, key="analysis"):
    return {row[key]: row for row in read(folder, filename)}


def summary_tables():
    """Keep the manuscript's evidence wording and populate numeric claims from CSVs."""
    formation = extract_table("main.tex", "tab:results-formation")
    mitigation = extract_table("main.tex", "tab:results-mitigation")
    paths = by_key(D, "f1_f3_mediation_robustness.csv")
    f2 = by_key(D, "f2_interaction_robustness.csv")["F2_recovery_main"]
    stress = by_key(D, "f2_pre_stress_refutation.csv", "variable")
    source_checks = by_key(A, "independent_validation_results.csv")
    aux = next(row for row in read(D, "eia930_aux_regressions.csv")
               if row["analysis"] == "aux_post6_anomaly" and "[T.humid]" in row["term"])
    relief = by_key(D, "b3_relief_equivalence.csv")["B3_NASA_6h"]
    dose = by_key(D, "b4_intensity_mitigation.csv")["B4_NASA_peak_intensity"]

    def substitute(template, values):
        # Match each displayed number once in this template. A simultaneous
        # replacement keeps identical values in the output from interfering.
        pattern = re.compile("|".join(re.escape(key) for key in values))
        for key in values:
            if template.count(key) != 1:
                raise ValueError(f"Expected one occurrence of {key!r}")
        return pattern.sub(lambda match: values[match.group(0)], template)

    f = {
        "2.666": number(f2["coef"]), "0.734": number(f2["ci_low"]),
        "4.599": number(f2["ci_high"]), "0.02216": number(f2["p_holm_family"], 5),
        "0.638": pval(stress["pre_slope"]["p_hc3"]), "0.228": pval(stress["pre_volatility"]["p_hc3"]),
        "4.567": number(source_checks["high_source_agreement"]["dry_minus_humid_h"]),
        "7.511": number(source_checks["ghcnh_window_confirmation_ge50pct"]["dry_minus_humid_h"]),
        "0.940": number(aux["coef"]), "0.508": pval(aux["p"]),
    }
    for key, printed in [
        ("F1_main_capped", ("7.324", "4.336", "10.330")),
        ("F3_duration_capped", ("1.539", "0.102", "3.189")),
        ("F3_cumulative_capped", ("1.131", "-1.460", "3.626")),
    ]:
        f.update(zip(printed, (number(paths[key][c])
                               for c in ("indirect", "event_boot_ci_low", "event_boot_ci_high")), strict=True))
    m = {
        "-4.083": number(relief["gap_shrink_q25_q75"]),
        "-7.453": number(relief["shrink_boot_ci_low"]),
        "-0.571": number(relief["shrink_boot_ci_high"]),
        "0.890": number(relief["meaningful_bound_h"]),
        "4.784": number(dose["gap_change_q25_q75"]),
        "1.224": number(dose["gap_change_boot_ci_low"]),
        "8.309": number(dose["gap_change_boot_ci_high"]),
    }
    return substitute(formation, f), substitute(mitigation, m)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    formation, mitigation_summary = summary_tables()
    tables = {
        "table1_models": models(False),
        "table2_ablation": models(True),
        "table3_formation": formation,
        "table4_mitigation": mitigation_summary,
        "tableS1_groups": group_summary(),
        "tableS2_adjusted": adjusted(),
        "tableS3_checks": robustness(),
        "tableS4_mediation": mediation(),
        "tableS5_interactions": f2(),
        "tableS6_supply": auxiliary(),
        "tableS7_mitigation": mitigation(),
    }
    for name, captioned_table in tables.items():
        (OUT / f"{name}.tex").write_text(captioned_table + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
