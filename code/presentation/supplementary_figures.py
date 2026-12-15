import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from repo_paths import ALIGNMENT, DSAR, MECHANISMS, REFERENCE, RESULTS, output_dir

A = DSAR / "legacy"
OUT = RESULTS / "figures" / "supplementary"
WIDTH = 159.5 / 25.4
BLUE = "#0072B2"
ORANGE = "#B44C00"
GRAY = "#53636D"
LIGHT = "#C8CFD4"
DARK = "#26323A"

def configure_style(language):
    fonts = ["Liberation Serif", "DejaVu Serif"]
    if language == "zh":
        fonts.insert(1, "AR PL SungtiL GB")
    plt.rcParams.update({
        "font.family": fonts,
        "pdf.fonttype": 42, "svg.fonttype": "none", "font.size": 8.5,
        "axes.unicode_minus": False, "lines.linewidth": 1.2, "lines.markersize": 5,
        "axes.labelsize": 9, "axes.titlesize": 9,
        "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.7, "axes.labelcolor": DARK, "text.color": DARK,
        "xtick.color": DARK, "ytick.color": DARK, "figure.dpi": 140,
    })

def profile(data, group, columns):
    if data[columns].isna().any().any():
        raise ValueError(f"Missing plot values in {columns}")
    print(group, len(data), data.groupby(group).size().to_dict())


def error_distribution(language):
    english = language == "en"
    forest_name = "Random forest" if english else "随机森林"
    data = pd.read_csv(A / "model_event_predictions.csv")
    data = data.loc[data["split"].eq("test")].copy()
    models = [("DSAR", "pred_DSAR", BLUE, "-", "o"),
              (forest_name, "pred_RandomForest", ORANGE, "--", "^")]
    assert data["event_id"].is_unique and data["year"].eq(2025).all()
    assert data.groupby("censored").size().to_dict() == {0: 66, 1: 43}
    assert data.loc[data["censored"].eq(1), "recovery_h"].eq(24).all()
    for name, key, *_ in models:
        data[name] = data[key] - data["recovery_h"]
    profile(data[["censored", "DSAR", forest_name]], "censored", ["DSAR", forest_name])
    test_metrics = pd.read_csv(A / "model_test_metrics.csv").set_index("method")
    for name, key, *_ in models:
        model_id = key.removeprefix("pred_")
        assert np.isclose(data[name].abs().mean(), test_metrics.loc[model_id, "MAE_h"])
        assert np.isclose(np.sqrt((data[name] ** 2).mean()), test_metrics.loc[model_id, "RMSE_h"])
    fig = plt.figure(figsize=(WIDTH, 4.75), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=[1, 1.12])
    ecdf = fig.add_subplot(grid[0, :])
    first = fig.add_subplot(grid[1, 0])
    last = fig.add_subplot(grid[1, 1], sharey=first)
    for name, _, color, linestyle, _ in models:
        absolute = np.sort(data[name].abs().to_numpy())
        ecdf.step(np.r_[0, absolute, 22], np.r_[0, np.arange(1, len(data)+1)/len(data), 1],
                  where="post", lw=1.45, c=color, ls=linestyle, label=name)
    ecdf.set(xlim=(0,22), ylim=(0,1.045),
             xlabel="Absolute error (h)" if english else "绝对误差（小时）",
             ylabel="Cumulative share of events" if english else "累计事件比例")
    title = f"(a) Absolute error distributions ({len(data)} events)" if english else "(a) 绝对误差分布（109 个事件）"
    ecdf.set_title(title, loc="left")
    ecdf.legend(loc="lower right", frameon=False)
    ecdf.grid(axis="y", color=LIGHT, alpha=.55, linewidth=.65)
    rng = np.random.default_rng(17)
    for idx, (axis, status) in enumerate(zip([first,last], [0,1])):
        group = data.loc[data["censored"].eq(status)]
        # Use common horizontal offsets for paired outcomes, without implying time order.
        offset = rng.uniform(-.17, .17, len(group))
        for col, (name, _, color, _, marker) in enumerate(models, start=1):
            axis.scatter(col+offset, group[name], s=13, marker=marker, color=color,
                         alpha=.42, linewidths=0, zorder=2)
            axis.boxplot(group[name], positions=[col], widths=.44, showfliers=False,
                         manage_ticks=False, whis=1.5,
                         boxprops={"color":DARK, "linewidth":.90},
                         medianprops={"color":DARK, "linewidth":1.35},
                         whiskerprops={"color":DARK}, capprops={"color":DARK}, zorder=3)
        axis.set(xticks=[1,2], xticklabels=[x[0] for x in models], xlim=(.5,2.5), ylim=(-22,22))
        axis.axhline(0, c=GRAY, lw=.85, ls="--", zorder=1)
        axis.grid(axis="y", color=LIGHT, alpha=.45, linewidth=.65)
        panel = chr(ord("b") + idx)
        if english:
            state = "Uncensored" if status == 0 else "Right-censored"
            title = f"({panel}) {state} (n={len(group)})"
        else:
            state = "未删失" if status == 0 else "右删失"
            title = f"({panel}) {state}（n={len(group)}）"
        axis.set_title(title, loc="left")
    first.set_ylabel("Predicted minus recorded (h)" if english else "预测值减记录值（小时）")
    last.tick_params(labelleft=False)
    return fig

def interval_plot(axis, x, y, lo, hi, *, color, marker, dashed=False):
    axis.hlines(y, lo, hi, color=color, ls="--" if dashed else "-", lw=1.25, zorder=2)
    axis.plot(x, y, marker=marker, ms=4.5, mfc="white" if dashed else color,
              mec=color, mew=1, ls="none", zorder=3)

def mediation_intervals(language, mechanisms_dir):
    english = language == "en"
    primary = "Primary recovery criterion" if english else "主恢复口径"
    alternative = "Alternative recovery criterion" if english else "替代恢复口径"
    uncensored = "Uncensored events" if english else "仅未删失"
    data = pd.read_csv(mechanisms_dir / "f1_f3_mediation_robustness.csv")
    labels = [
        ("F1_main_capped", primary),
        ("F1_tolerance10_twohours", alternative),
        ("F1_log_peak_measure", "Log-transformed peak anomaly" if english else "峰值异常对数变换"),
        ("F1_uncensored", uncensored),
        ("F3_duration_capped", primary),
        ("F3_duration_tolerance10", alternative),
        ("F3_duration_uncensored", uncensored),
        ("F3_cumulative_capped", primary),
        ("F3_cumulative_tolerance10", alternative),
    ]
    data = data.set_index("analysis").loc[[key for key, _ in labels]].reset_index()
    profile(data, "mediator", ["indirect","event_boot_ci_low","event_boot_ci_high",
                               "cluster_boot_ci_low","cluster_boot_ci_high"])
    fig, axis = plt.subplots(figsize=(WIDTH, 4.45), layout="constrained")
    positions = [1,2,3,4,6,7,8,10,11]
    axis.axvline(0, lw=.8, color=GRAY, zorder=1)
    for i, (y, row) in enumerate(zip(positions, data.itertuples(index=False))):
        interval_plot(axis, row.indirect, y-.14, row.event_boot_ci_low, row.event_boot_ci_high,
                      color=BLUE, marker="o")
        interval_plot(axis, row.indirect, y+.14, row.cluster_boot_ci_low, row.cluster_boot_ci_high,
                      color=ORANGE, marker="s", dashed=True)
        axis.text(.985, y, f"{row.n}", transform=axis.get_yaxis_transform(),
                  ha="right", va="center", fontsize=8)
    paths = [
        (0, "Peak load anomaly" if english else "峰值负荷异常"),
        (5, "Event duration" if english else "事件持续时间"),
        (9, "Cumulative wet-bulb exceedance" if english else "累计湿球超阈值暴露"),
    ]
    for y, label in paths:
        axis.text(-.015, y, label, transform=axis.get_yaxis_transform(),
                  ha="right", va="center")
    axis.text(.985, 0, r"$n$", transform=axis.get_yaxis_transform(), ha="right", va="center")
    axis.set(yticks=positions, yticklabels=[label for _,label in labels],
             xlim=(-2,14), ylim=(11.72,-.62), xlabel="Indirect path estimate for recovery duration (h)" if english else "恢复时长的间接路径估计（小时）")
    axis.set_xticks(np.arange(-2,14,2))
    axis.tick_params(axis="y", length=0, pad=5)
    axis.spines["left"].set_visible(False)
    axis.grid(axis="x", color=LIGHT, alpha=.5, linewidth=.65)
    axis.axhline(4.55, c=LIGHT, lw=.65)
    axis.axhline(8.55, c=LIGHT, lw=.65)
    handles = [Line2D([], [], ls="-", c=BLUE, marker="o", ms=4, label="Event-level bootstrap" if english else "事件重抽样"),
               Line2D([], [], ls="--", c=ORANGE, marker="s", mfc="white", ms=4, label="Within-BA stratified bootstrap" if english else "平衡区内分层重抽样")]
    axis.legend(handles=handles, loc="lower left", bbox_to_anchor=(0,1.01),
                ncol=2, frameon=False, borderaxespad=0)
    return fig

def relief_intervals(language, mechanisms_dir):
    english = language == "en"
    data = pd.read_csv(mechanisms_dir / "b3_relief_equivalence.csv")
    labels = [
        ("B3_NASA_3h", "NASA, 3 h post-peak" if english else "NASA 峰后 3 小时"),
        ("B3_NASA_6h", "NASA, 6 h post-peak" if english else "NASA 峰后 6 小时"),
        ("B3_NASA_12h", "NASA, 12 h post-peak" if english else "NASA 峰后 12 小时"),
        ("B3_GHCNh_WBT_6h", "GHCNh, 6 h post-peak" if english else "GHCNh 峰后 6 小时"),
        ("B3_tolerance10_WBT_6h", "NASA, 6 h post-peak\nAlternative recovery criterion" if english else "NASA 6 小时，替代恢复口径"),
    ]
    data = data.set_index("analysis").loc[[key for key, _ in labels]].reset_index()
    profile(data, "boot_reps", ["gap_shrink_q25_q75","shrink_boot_ci_low","shrink_boot_ci_high"])
    assert data["meaningful_bound_h"].nunique() == 1
    assert (data["shrink_boot_ci_high"] < data["meaningful_bound_h"]).equals(
        data["excludes_meaningful_25pct_shrink"])
    bound = data["meaningful_bound_h"].iloc[0]
    fig, axis = plt.subplots(figsize=(WIDTH, 2.95), layout="constrained")
    positions = [0,1,2,3.42,4.42]
    axis.axvline(0, lw=.85, color=GRAY, zorder=1)
    axis.axvline(bound, lw=1.1, color=ORANGE, ls="--", zorder=1)
    for i, (y, row) in enumerate(zip(positions, data.itertuples(index=False))):
        interval_plot(axis, row.gap_shrink_q25_q75, y, row.shrink_boot_ci_low,
                      row.shrink_boot_ci_high, color=BLUE if i<3 else GRAY,
                      marker="o" if i<3 else "s")
        axis.text(.975, y, f"{row.n}", transform=axis.get_yaxis_transform(),
                  va="center", ha="right", fontsize=8)
    axis.text(.975, -.51, r"$n$", transform=axis.get_yaxis_transform(),
              va="center", ha="right")
    axis.set(yticks=positions, yticklabels=[v for _,v in labels], ylim=(5.03,-.84),
             xlim=(-8.25,3.45), xlabel="Estimated reduction in the dry–humid difference at higher relief (h)" if english else "高缓解水平下的干湿组差缩小量（小时）")
    axis.set_xticks([-8,-6,-4,-2,0,2])
    axis.grid(axis="x", color=LIGHT, alpha=.5, linewidth=.65)
    axis.tick_params(axis="y", length=0, pad=5)
    axis.spines["left"].set_visible(False)
    axis.axhline(2.70, lw=.65, color=LIGHT, zorder=1)
    axis.legend(handles=[Line2D([], [], c=ORANGE, ls="--", lw=1.1,
                               label=f"Meaningful reduction threshold (+{bound:.3f} h)" if english else f"主要缓解界限（+{bound:.3f} 小时）")],
                loc="lower left", bbox_to_anchor=(0,1.01), frameon=False, borderaxespad=0)
    return fig

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--saved-dsar-figure", action="store_true",
                        help="redraw Figure S1 from archived predictions only")
    parser.add_argument("--language", choices=("zh", "en"), default="zh")
    parser.add_argument("--output-dir", type=Path, default=OUT)
    parser.add_argument("--use-reference-results", action="store_true",
                        help="read archived mechanism estimates for the selected alignment")
    args = parser.parse_args()
    destination = output_dir(args.output_dir)
    configure_style(args.language)
    if args.saved_dsar_figure:
        figures = [("figS1_dsar_errors", error_distribution(args.language))]
    else:
        mechanisms_dir = REFERENCE / ALIGNMENT / "mechanisms" if args.use_reference_results else MECHANISMS
        figures = [
            ("figS4_mediation_intervals", mediation_intervals(args.language, mechanisms_dir)),
            ("figS7_relief_bound", relief_intervals(args.language, mechanisms_dir)),
        ]
    destination.mkdir(parents=True, exist_ok=True)
    for name, fig in figures:
        if args.language == "en":
            name += "_en"
        fig.canvas.draw()
        for suffix in ("pdf", "svg"):
            fig.savefig(destination / f"{name}.{suffix}")
        plt.close(fig)
