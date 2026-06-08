#!/usr/bin/env python3
import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJECT_ROOT = Path(__file__).resolve().parents[2]

TASK_X_FIELDS = {
    "thread_scaling": "MAX_THREADS",
    "thread_scaling_multidata": "MAX_THREADS",
    "real_thread_scaling": "MAX_THREADS",
    "k_sweep": "K_STATE",
    "k_sweep_multidata": "K_STATE",
    "t_sweep": "obserRouteLEN",
    "t_sweep_multidata": "obserRouteLEN",
    "short_sequence_limits": "obserRouteLEN",
    "dag_applicability": "obserRouteLEN",
    "real_scale_matrix": "K_STATE",
    "bs_beam_sweep": "BeamSearchWidth",
    "bs_beam_sweep_multidata": "BeamSearchWidth",
    "bs_beam_sweep_singledata": "BeamSearchWidth",
    "warmup_sweep": "SW_WARM_UP",
    "warmup_sweep_multidata": "SW_WARM_UP",
    "warmup_sweep_singledata": "SW_WARM_UP",
    "lookahead_sweep": "SW_LOOK_AHEAD",
    "lookahead_sweep_multidata": "SW_LOOK_AHEAD",
    "transition_density_sweep": "probA",
    "emission_density_sweep": "probB",
}
CATEGORICAL_TASKS = {
    "flash_ablation", "flash_ablation_multidata", "bs_ablation", "bs_ablation_multidata",
    "smoke_simu", "smoke_topologies", "repair_smoke", "repair_stress", "real_smoke"
}
FULL_BEAM_COMPARISON_TASKS = {"k_sweep", "k_sweep_multidata", "t_sweep", "t_sweep_multidata", "real_scale_matrix"}


def numeric(value):
    if value is None or value == "":
        return None
    try:
        number = float(value)
    except ValueError:
        return None
    return number if math.isfinite(number) else None


def load_rows(result_dir, task=None, metric=None):
    rows = []
    for csv_path in sorted(result_dir.glob("*_result.csv")):
        program = csv_path.name.removesuffix("_result.csv")
        with csv_path.open(newline="", encoding="utf-8") as csv_file:
            for row in csv.DictReader(csv_file):
                task_name = row.get("task_name")
                if not task_name or (task is not None and task_name != task):
                    continue
                if metric != "accuracy" and task_name in FULL_BEAM_COMPARISON_TASKS and program.startswith("FLASH-BS"):
                    k_state = numeric(row.get("K_STATE"))
                    beam_width = numeric(row.get("BeamSearchWidth"))
                    if k_state is None or beam_width is None or beam_width != k_state:
                        continue
                row["program"] = program
                rows.append(row)
    return rows


def available_tasks(result_dir, metric=None):
    return sorted({row["task_name"] for row in load_rows(result_dir, metric=metric)})


def choose_x_field(task, requested):
    if requested:
        return requested
    if task in TASK_X_FIELDS:
        return TASK_X_FIELDS[task]
    return "program"


def row_repaired(row):
    return any((numeric(row.get(field)) or 0.0) > 0.0 for field in ("repair_tasks", "fallback_full_runs"))


def aggregate(rows, x_field, metric):
    values = defaultdict(list)
    repaired = defaultdict(bool)
    for row in rows:
        y = numeric(row.get(metric))
        if y is None:
            continue
        series = row["program"]
        if metric == "accuracy" and series.startswith("FLASH-BS") and x_field != "BeamSearchWidth":
            beam_width = row.get("BeamSearchWidth")
            if beam_width not in (None, "", "N/A"):
                series = f"{series} (beam={beam_width})"
        x_raw = series if x_field == "program" else row.get(x_field)
        if x_raw in (None, ""):
            continue
        x_num = numeric(x_raw)
        x = x_num if x_num is not None else x_raw
        key = (series, x)
        values[key].append(y)
        repaired[key] = repaired[key] or row_repaired(row)
    return {
        key: {"value": sum(items) / len(items), "repaired": repaired[key]}
        for key, items in values.items()
    }


def plot_task(rows, task, x_field, metric, output):
    aggregated = aggregate(rows, x_field, metric)
    if not aggregated:
        raise ValueError(f"No numeric {metric!r} values for task {task!r} and x field {x_field!r}")

    fig, ax = plt.subplots(figsize=(10, 6))
    programs = sorted({program for program, _ in aggregated})

    has_repaired = any(item["repaired"] for item in aggregated.values())
    if x_field == "program" or task in CATEGORICAL_TASKS:
        labels = programs
        vals = []
        repaired_flags = []
        for program in labels:
            samples = [item for (name, _), item in aggregated.items() if name == program]
            vals.append(sum(item["value"] for item in samples) / len(samples))
            repaired_flags.append(any(item["repaired"] for item in samples))
        bars = ax.bar(range(len(labels)), vals, color=plt.cm.tab20.colors[:len(labels)])
        for bar, repaired_flag in zip(bars, repaired_flags):
            if repaired_flag:
                bar.set_hatch("//")
                bar.set_edgecolor("black")
        ax.set_xticks(range(len(labels)), labels, rotation=30, ha="right")
        if any(repaired_flags):
            ax.bar([], [], facecolor="white", edgecolor="black", hatch="//", label="recomputed")
            ax.legend(fontsize=8)
    else:
        for program in programs:
            points = sorted((x, item["value"], item["repaired"]) for (name, x), item in aggregated.items() if name == program)
            xs = [x for x, _, _ in points]
            ys = [value for _, value, _ in points]
            line, = ax.plot(xs, ys, marker="o", label=program)
            color = line.get_color()
            repaired_points = [(x, y) for x, y, repaired_flag in points if repaired_flag]
            if repaired_points:
                ax.scatter(
                    [x for x, _ in repaired_points],
                    [y for _, y in repaired_points],
                    marker="o",
                    s=34,
                    facecolors="none",
                    edgecolors=color,
                    linewidths=1.2,
                    zorder=3,
                )
        if has_repaired:
            ax.scatter([], [], marker="o", s=34, facecolors="none", edgecolors="black", linewidths=1.2, label="recomputed")
        ax.legend(fontsize=8, ncol=2)
        ax.set_xlabel(x_field)

    ax.set_ylabel(metric)
    if metric == "accuracy":
        ax.set_ylim(0.0, 1.02)
    ax.set_title(f"{task}: {metric}")
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    fig.tight_layout()
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=180)
    print(output)


def main():
    parser = argparse.ArgumentParser(description="Plot program results grouped by flash_runner task_name.")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--task", help="plot one task_name stored in result CSV files")
    group.add_argument("--all-tasks", action="store_true", help="generate one figure for every task_name")
    parser.add_argument("--mode", choices=["simu", "real"], default="simu")
    parser.add_argument("--metric", default="time", help="numeric CSV metric, e.g. time, accuracy, RSSmemory")
    parser.add_argument("--x", help="override x-axis CSV field; mainly useful with --task")
    parser.add_argument("--output", type=Path, help="output PNG path; only valid with --task")
    args = parser.parse_args()

    if args.all_tasks and args.output:
        parser.error("--output can only be used with --task")

    result_dir = PROJECT_ROOT / "src" / "result" / args.mode
    tasks = available_tasks(result_dir, args.metric) if args.all_tasks else [args.task]
    if not tasks:
        raise SystemExit(f"No task_name values found in {result_dir}")

    generated = 0
    skipped = 0
    for task in tasks:
        rows = load_rows(result_dir, task, args.metric)
        x_field = choose_x_field(task, args.x if not args.all_tasks else None)
        output = args.output or (PROJECT_ROOT / "src" / "result" / "figures" / args.mode / f"{task}_{args.metric}.png")
        try:
            plot_task(rows, task, x_field, args.metric, output)
            generated += 1
        except ValueError as exc:
            print(f"skip {task}: {exc}")
            skipped += 1
    print(f"generated={generated} skipped={skipped}")


if __name__ == "__main__":
    main()
