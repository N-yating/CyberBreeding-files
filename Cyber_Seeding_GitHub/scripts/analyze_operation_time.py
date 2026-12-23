#!/usr/bin/env python3
"""Analyze paired, anonymized web and CLI configuration/submission times."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy.stats import PermutationMethod, wilcoxon


TASKS = {
    "T1": "Data upload",
    "T2": "Model training",
    "T3": "Hybrid prediction",
    "T4": "Multi-trait ranking",
}
INTERFACES = ("Web", "CLI")
COLORS = {"Web": ("#176C9E", "#BDDCEB"), "CLI": ("#AD4915", "#F3D4BF")}


def read_paired_times(path):
    frame = pd.read_csv(path, dtype={"Operator": str, "Interface": str})
    required = ["Operator", "Interface", *TASKS, "Total"]
    if missing := set(required) - set(frame.columns):
        raise ValueError(f"Missing columns: {sorted(missing)}")
    frame = frame[required].copy()
    if frame[["Operator", "Interface"]].isna().any().any() or frame.duplicated(["Operator", "Interface"]).any():
        raise ValueError("Expected one record per participant and interface, with valid identifiers.")
    if set(frame.Interface) != set(INTERFACES):
        raise ValueError("Expected Web and CLI interface labels.")
    for column in [*TASKS, "Total"]:
        frame[column] = pd.to_numeric(frame[column], errors="raise")
    if not np.isfinite(frame[[*TASKS, "Total"]]).all().all() or (frame[[*TASKS, "Total"]] <= 0).any().any():
        raise ValueError("Recorded times must be finite and positive.")
    if not np.allclose(frame[list(TASKS)].sum(axis=1), frame.Total, rtol=0, atol=0.005):
        raise ValueError("One or more cumulative times disagree with the four task times.")
    frame.Total = frame[list(TASKS)].sum(axis=1)
    web, cli = [frame[frame.Interface.eq(name)].set_index("Operator").sort_index()
                for name in INTERFACES]
    if len(web) != 6 or not web.index.equals(cli.index):
        raise ValueError("Expected all four paired tasks for the same six participants.")
    return web, cli


def holm_adjust(p_values):
    p_values = np.asarray(p_values, dtype=float)
    order = np.argsort(p_values, kind="stable")
    adjusted = np.empty_like(p_values)
    adjusted[order] = np.minimum(1.0, np.maximum.accumulate(p_values[order] * np.arange(len(order), 0, -1)))
    return adjusted


def summarize(web, cli):
    records = []
    for task, label in TASKS.items():
        # Times were recorded to 0.01 s. Rounding differences to that precision avoids artificial rank ties.
        differences = (cli[task] - web[task]).round(2)
        test = wilcoxon(differences, alternative="two-sided", zero_method="wilcox",
                        method=PermutationMethod(n_resamples=np.inf))
        records.append({
            "task": task, "name": label, "n_pairs": len(web),
            "web_mean_s": web[task].mean(), "cli_mean_s": cli[task].mean(),
            "mean_saving_s": differences.mean(),
            "cli_to_web_mean_ratio": cli[task].mean() / web[task].mean(),
            "n_web_faster": int((differences > 0).sum()),
            "wilcoxon_statistic": test.statistic, "p_exact_two_sided": test.pvalue,
        })
    task_stats = pd.DataFrame(records)
    task_stats["p_holm"] = holm_adjust(task_stats.p_exact_two_sided)
    pairs = pd.DataFrame({"web_total_s": web.Total, "cli_total_s": cli.Total})
    pairs["saving_s"] = pairs.cli_total_s - pairs.web_total_s
    totals = pd.DataFrame([{
        "n_pairs": len(pairs),
        "mean_total_web_min": pairs.web_total_s.mean() / 60,
        "sd_total_web_min": pairs.web_total_s.std(ddof=1) / 60,
        "mean_total_cli_min": pairs.cli_total_s.mean() / 60,
        "sd_total_cli_min": pairs.cli_total_s.std(ddof=1) / 60,
        "cli_to_web_mean_total_ratio": pairs.cli_total_s.mean() / pairs.web_total_s.mean(),
        "mean_paired_saving_min": pairs.saving_s.mean() / 60,
    }])
    return task_stats, pairs, totals


def plot_timing(web, cli, task_stats, output):
    matplotlib.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                                "pdf.fonttype": 42, "text.color": "#233347"})
    fig, ax = plt.subplots(figsize=(7.2, 3.42))
    fig.subplots_adjust(left=.105, right=.985, bottom=.19, top=.88)
    jitter = np.linspace(-0.055, 0.055, len(web))
    # The four brackets share a level above all data for direct visual comparison.
    h = max(web[list(TASKS)].max().max(), cli[list(TASKS)].max().max()) * 1.65
    for position, task in enumerate(TASKS):
        for name, offset, values in zip(INTERFACES, (-.165, .165), (web[task], cli[task])):
            edge, fill = COLORS[name]
            center = position + offset
            ax.boxplot(values, positions=[center], widths=.23, manage_ticks=False, patch_artist=True,
                       showfliers=False, boxprops={"facecolor": fill, "edgecolor": edge, "linewidth": 1.0},
                       medianprops={"color": edge, "linewidth": 1.15}, whiskerprops={"color": edge},
                       capprops={"color": edge})
            ax.scatter(center + jitter, values, color=edge, edgecolor="white", linewidth=.36,
                       s=16, zorder=4)
        t = task_stats.iloc[position]
        ax.plot([position-.165, position-.165, position+.165, position+.165],
                [h/1.12, h, h, h/1.12], color="#42526A", linewidth=.6)
        ax.text(position, h*1.36, f"Unadjusted $P$ = {t.p_exact_two_sided:.5g}",
                fontsize=7.6, ha="center", va="center")
        ax.text(position, h*2.08, f"{t.cli_to_web_mean_ratio:.2f}×", fontsize=10.5,
                fontweight="bold", ha="center", va="center")
    ax.set(yscale="log", xlim=(-.5, len(TASKS)-.5),
           ylim=(min(web[list(TASKS)].min().min(), cli[list(TASKS)].min().min())*.72, h*3.1),
           ylabel="Configuration and submission time (s)")
    tick_values = [10, 30, 100, 300, 1000]
    ax.set_yticks(tick_values, [str(tick) for tick in tick_values])
    ax.minorticks_off()
    ax.set_xticks(range(len(TASKS)), [f"{task}\n{name}" for task, name in TASKS.items()])
    ax.tick_params(axis="x", length=0, pad=6)
    ax.tick_params(colors="#233347", width=.5)
    ax.grid(axis="y", color="#DBE3E9", linewidth=.55)
    ax.set_axisbelow(True)
    for side in ("right", "top"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#607589")
        ax.spines[side].set_linewidth(.6)
    handles = [Line2D([], [], marker="o", linestyle="none", color=COLORS[name][0], label=name)
               for name in INTERFACES]
    ax.legend(handles=handles, loc="lower right", bbox_to_anchor=(1, 1.02), borderaxespad=0,
              ncols=2, frameon=False, handletextpad=.2, columnspacing=1.1)
    fig.savefig(output / "Figure3.pdf", facecolor="white")
    fig.savefig(output / "Figure3.png", dpi=600, facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    web, cli = read_paired_times(args.input)
    tasks, pairs, totals = summarize(web, cli)
    tasks.to_csv(args.output / "figure3_task_statistics.tsv", sep="\t", index=False, float_format="%.12g")
    pairs.to_csv(args.output / "figure3_participant_totals.tsv", sep="\t", index_label="participant",
                 float_format="%.2f")
    totals.to_csv(args.output / "figure3_cumulative_statistics.tsv", sep="\t", index=False, float_format="%.12g")
    plot_timing(web, cli, tasks, args.output)
    print(f"Analyzed {len(pairs)} participants and {len(tasks)} paired task comparisons.")


if __name__ == "__main__":
    main()
