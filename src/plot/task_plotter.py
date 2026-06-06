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
    "k_sweep": "K_STATE",
    "t_sweep": "obserRouteLEN",
    "bs_beam_sweep": "BeamSearchWidth",
    "warmup_sweep": "SW_WARM_UP",
    "lookahead_sweep": "SW_LOOK_AHEAD",
}
CATEGORICAL_TASKS = {"flash_ablation", "bs_ablation", "smoke_simu", "repair_smoke", "real_smoke"}
FULL_BEAM_COMPARISON_TASKS = {"k_sweep", "t_sweep"}


def numeric(value):
    if value is None or value == "":
        return None
    try:
        number = float(value)
    except ValueError:
        return None
    return number if math.isfinite(number) else None


def load_rows(result_dir, task=None):
    rows = []
    for csv_path in sorted(result_dir.glob("*_result.csv")):
        program = csv_path.name.removesuffix("_result.csv")
        with csv_path.open(newline="", encoding="utf-8") as csv_file:
            for row in csv.DictReader(csv_file):
                task_name = row.get("task_name")
                if not task_name or (task is not None and task_name != task):
                    continue
                if task_name in FULL_BEAM_COMPARISON_TASKS and program.startswith("FLASH-BS"):
                    k_state = numeric(row.get("K_STATE"))
                    beam_width = numeric(row.get("BeamSearchWidth"))
                    if k_state is None or beam_width is None or beam_width != k_state:
                        continue
                row["program"] = program
                rows.append(row)
    return rows


def available_tasks(result_dir):
    return sorted({row["task_name"] for row in load_rows(result_dir)})


def choose_x_field(task, requested):
    if requested:
        return requested
    if task in TASK_X_FIELDS:
        return TASK_X_FIELDS[task]
    return "program"


def aggregate(rows, x_field, metric):
    values = defaultdict(list)
    for row in rows:
        y = numeric(row.get(metric))
        if y is None:
            continue
        x_raw = row["program"] if x_field == "program" else row.get(x_field)
        if x_raw in (None, ""):
            continue
        x_num = numeric(x_raw)
        x = x_num if x_num is not None else x_raw
        values[(row["program"], x)].append(y)
    return {key: sum(items) / len(items) for key, items in values.items()}


def plot_task(rows, task, x_field, metric, output):
    aggregated = aggregate(rows, x_field, metric)
    if not aggregated:
        raise ValueError(f"No numeric {metric!r} values for task {task!r} and x field {x_field!r}")

    fig, ax = plt.subplots(figsize=(10, 6))
    programs = sorted({program for program, _ in aggregated})

    if x_field == "program" or task in CATEGORICAL_TASKS:
        labels = programs
        vals = []
        for program in labels:
            samples = [value for (name, _), value in aggregated.items() if name == program]
            vals.append(sum(samples) / len(samples))
        ax.bar(range(len(labels)), vals, color=plt.cm.tab20.colors[:len(labels)])
        ax.set_xticks(range(len(labels)), labels, rotation=30, ha="right")
    else:
        for program in programs:
            points = sorted((x, value) for (name, x), value in aggregated.items() if name == program)
            ax.plot([x for x, _ in points], [value for _, value in points], marker="o", label=program)
        ax.legend(fontsize=8, ncol=2)
        ax.set_xlabel(x_field)

    ax.set_ylabel(metric)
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
    tasks = available_tasks(result_dir) if args.all_tasks else [args.task]
    if not tasks:
        raise SystemExit(f"No task_name values found in {result_dir}")

    generated = 0
    skipped = 0
    for task in tasks:
        rows = load_rows(result_dir, task)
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
