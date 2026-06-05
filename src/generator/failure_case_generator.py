#!/usr/bin/env python3
"""
Generate adversarial simulation inputs for FLASH/FLASH-BS unified recovery tests.

Two schemes are implemented:

1. narrow_channel
   Two weakly connected state clusters. Boundary windows emit observations that
   favor local anchor states, while segment middles favor the opposite cluster.
   Small beams are likely to prune the bridge path between adjacent anchors.

2. periodic_switch
   Observations switch preferred clusters periodically, with switch points placed
   away from boundary windows. Local boundary decoding sees a stable local mode,
   but segment decoding must preserve a low-probability cluster transition.

The file format matches rand_input_generator.py:
    A_<suffix>.txt   shape K x K, row=previous state, col=current state
    B_<suffix>.txt   shape K x n_ob, row=state, col=observation id
    Pi_<suffix>.txt  shape K
    ob_<suffix>.txt  length T
"""

import argparse
from pathlib import Path

import numpy as np


PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT_DIR = PROJECT_ROOT / "src" / "input" / "simu"
EPS = 1e-300


def normalize_rows(matrix):
    row_sums = matrix.sum(axis=1, keepdims=True)
    return np.divide(matrix, row_sums, out=np.zeros_like(matrix), where=row_sums != 0)


def boundaries_for(time_steps, threads, look_ahead):
    n = threads
    if n <= 2 or time_steps < (n << 1):
        return np.array([time_steps - 1], dtype=int)

    midpoint = [0] * n
    gap_length = (time_steps - 1) // n
    gap_extra = (time_steps - 1) % n
    midpoint[0] = gap_length
    if gap_extra:
        gap_extra -= 1
        midpoint[0] += 1
    for i in range(1, n - 1):
        midpoint[i] = midpoint[i - 1] + gap_length
        if gap_extra:
            gap_extra -= 1
            midpoint[i] += 1
    if midpoint[n - 2] + look_ahead < time_steps - 1:
        midpoint[n - 1] = time_steps - 1
    else:
        n -= 1
        midpoint = midpoint[:n]
        midpoint[n - 1] = time_steps - 1
    return np.array(midpoint, dtype=int)


def cluster_ranges(n_states, clusters):
    ranges = []
    for c in range(clusters):
        start = (n_states * c) // clusters
        end = (n_states * (c + 1)) // clusters
        ranges.append(np.arange(start, end, dtype=int))
    return ranges


def create_cluster_transition(n_states, clusters, stay_prob, cross_prob, bridge_prob):
    groups = cluster_ranges(n_states, clusters)
    A = np.full((n_states, n_states), EPS, dtype=float)

    for c, states in enumerate(groups):
        next_cluster = (c + 1) % clusters
        bridge_src = states[-1]
        bridge_dst = groups[next_cluster][0]
        for src in states:
            # A broad but dominant within-cluster channel.
            A[src, states] = stay_prob / len(states)
            # Very weak cross-cluster noise, usually pruned by small beam.
            for other_c, other_states in enumerate(groups):
                if other_c != c:
                    A[src, other_states] = cross_prob / max(1, len(other_states))
            # One explicit bridge keeps the model technically connected.
            A[src, bridge_dst] = max(A[src, bridge_dst], bridge_prob)
        A[bridge_src, bridge_dst] = max(A[bridge_src, bridge_dst], bridge_prob * 10.0)

    return normalize_rows(A)


def create_emissions(n_states, n_ob, clusters, high, low):
    groups = cluster_ranges(n_states, clusters)
    B = np.full((n_states, n_ob), low, dtype=float)
    obs_per_cluster = max(1, n_ob // clusters)

    for c, states in enumerate(groups):
        start = c * obs_per_cluster
        end = n_ob if c == clusters - 1 else (c + 1) * obs_per_cluster
        B[np.ix_(states, np.arange(start, end))] = high

    return normalize_rows(B)


def obs_for_cluster(cluster, n_ob, clusters):
    obs_per_cluster = max(1, n_ob // clusters)
    start = cluster * obs_per_cluster
    end = n_ob if cluster == clusters - 1 else (cluster + 1) * obs_per_cluster
    return (start + end - 1) // 2


def make_narrow_channel_observations(time_steps, n_ob, threads, warm_up, look_ahead):
    clusters = 2
    bnds = boundaries_for(time_steps, threads, look_ahead)
    ob = np.empty(time_steps, dtype=int)

    # Segment middles prefer alternating clusters, while boundary windows prefer
    # the left/local cluster. This creates local anchors that can be hard to join.
    prev_end = -1
    for seg_idx, end in enumerate(bnds):
        start = prev_end + 1
        middle_cluster = (seg_idx + 1) % clusters
        boundary_cluster = seg_idx % clusters
        ob[start:end + 1] = obs_for_cluster(middle_cluster, n_ob, clusters)

        left = max(start, end - warm_up)
        right = min(time_steps - 1, end + look_ahead)
        ob[left:right + 1] = obs_for_cluster(boundary_cluster, n_ob, clusters)
        prev_end = end

    return ob


def make_periodic_switch_observations(time_steps, n_ob, threads, warm_up, look_ahead, clusters):
    bnds = boundaries_for(time_steps, threads, look_ahead)
    period = max(2, time_steps // max(1, threads))
    ob = np.empty(time_steps, dtype=int)

    for t in range(time_steps):
        cluster = (t // period) % clusters
        ob[t] = obs_for_cluster(cluster, n_ob, clusters)

    # Pin boundary windows to the previous period's cluster so the local window
    # can lag the true switch that happens in the segment interior.
    for boundary in bnds[:-1]:
        lag_cluster = max(0, ((boundary - warm_up) // period)) % clusters
        left = max(0, boundary - warm_up)
        right = min(time_steps - 1, boundary + look_ahead)
        ob[left:right + 1] = obs_for_cluster(lag_cluster, n_ob, clusters)

    return ob


def generate(args):
    rng = np.random.default_rng(args.seed)
    clusters = 2 if args.scheme == "narrow_channel" else args.clusters
    if clusters < 2:
        raise ValueError("clusters must be at least 2")
    if args.n_states < clusters:
        raise ValueError("n_states must be >= clusters")
    if args.n_ob < clusters:
        raise ValueError("n_ob must be >= clusters")

    A = create_cluster_transition(
        args.n_states,
        clusters,
        args.stay_prob,
        args.cross_prob,
        args.bridge_prob,
    )
    B = create_emissions(args.n_states, args.n_ob, clusters, args.emit_high, args.emit_low)

    if args.scheme == "narrow_channel":
        ob = make_narrow_channel_observations(
            args.time_steps, args.n_ob, args.threads, args.warm_up, args.look_ahead
        )
    else:
        ob = make_periodic_switch_observations(
            args.time_steps, args.n_ob, args.threads, args.warm_up, args.look_ahead, clusters
        )

    # Tiny deterministic jitter keeps ties rare without changing the designed structure.
    if args.jitter > 0:
        A = normalize_rows(A * rng.uniform(1.0 - args.jitter, 1.0 + args.jitter, A.shape))
        B = normalize_rows(B * rng.uniform(1.0 - args.jitter, 1.0 + args.jitter, B.shape))

    pi = np.full(args.n_states, 1.0 / args.n_states, dtype=float)
    return A, B, pi, ob


def main():
    parser = argparse.ArgumentParser(description="Generate FLASH recovery stress-test inputs.")
    parser.add_argument("--scheme", choices=["narrow_channel", "periodic_switch"], required=True)
    parser.add_argument("-s", "--seed", type=int, default=26)
    parser.add_argument("-n", "--n-ob", type=int, default=50)
    parser.add_argument("-K", "--n-states", type=int, default=64)
    parser.add_argument("-T", "--time-steps", type=int, default=512)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--warm-up", type=int, default=5)
    parser.add_argument("--look-ahead", type=int, default=5)
    parser.add_argument("--clusters", type=int, default=4)
    parser.add_argument("--stay-prob", type=float, default=0.99)
    parser.add_argument("--cross-prob", type=float, default=1e-14)
    parser.add_argument("--bridge-prob", type=float, default=1e-8)
    parser.add_argument("--emit-high", type=float, default=1.0)
    parser.add_argument("--emit-low", type=float, default=1e-12)
    parser.add_argument("--jitter", type=float, default=0.0)
    parser.add_argument("--pA", type=float, default=0.253, help="Only used in output suffix compatibility.")
    parser.add_argument("--pB", type=float, default=1.0, help="Only used in output suffix compatibility.")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    args = parser.parse_args()

    A, B, pi, ob = generate(args)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    suffix = (
        f"K{args.n_states}_T{args.time_steps}_pA{args.pA:.3f}_"
        f"pB{args.pB:.3f}_s{args.seed}_{args.scheme}"
    )
    fmt = "%.16f"
    np.savetxt(args.output_dir / f"A_{suffix}.txt", A, fmt=fmt)
    np.savetxt(args.output_dir / f"B_{suffix}.txt", B, fmt=fmt)
    np.savetxt(args.output_dir / f"Pi_{suffix}.txt", pi, fmt=fmt, newline=" ")
    np.savetxt(args.output_dir / f"ob_{suffix}.txt", ob, fmt="%d", newline=" ")

    print(f"Generated {args.scheme} recovery stress data")
    print(f"suffix: {suffix}")
    print(f"output: {args.output_dir}")


if __name__ == "__main__":
    main()
