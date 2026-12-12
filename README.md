<div align="center">
<h1>FLASH+ Viterbi / FLASH-BS+ Viterbi</h1>
</div>

This repository provides efficient C implementations of Viterbi decoding for hidden Markov models (HMMs), including FLASH+ Viterbi, its beam-search variant FLASH-BS+ Viterbi, and baseline algorithms for performance and memory comparisons.

[Algorithms](#algorithms) | [Features](#features) | [Usage](#usage) | [Data Generation](#data-generation)

## Algorithms

- **FLASH+ Viterbi** decodes over the full state space, reducing computational overhead through convergence detection and parallel optimizations.
- **FLASH-BS+ Viterbi** introduces beam-search pruning to reduce decoding overhead for large state spaces.

The repository also includes the previously proposed **FLASH Viterbi** and **FLASH-BS Viterbi** to evaluate the benefits of the added optimizations, along with the following five baselines:

| Algorithm | Description |
| --- | --- |
| Vanilla Viterbi | The standard Viterbi algorithm. |
| Checkpoint Viterbi | Saves intermediate decoding states approximately every $\sqrt{T}$ steps to reduce memory usage. |
| SIEVE-Mp | Uses recursive divide and conquer to reduce memory usage. |
| SIEVE-BS | A SIEVE variant with static beam search. |
| SIEVE-BS-Mp | A SIEVE-Mp variant with static beam search. |

For a fair comparison, all methods are implemented in C and compiled with the same options.

## Features

FLASH+ adds the following optimizations cumulatively to the original FLASH algorithm:

- **CET (Convergence-based Early Termination)** reduces redundant computation in subsequent divide-and-conquer subtasks and transition scans.
- **CGPI (Convergence-guided Parallel Initialization)** processes boundary windows in parallel to reduce serial initialization overhead.
- **PRKO (Parallel Runtime and Kernel Optimizations)** improves task scheduling, queue reuse, and transition computation kernels.

The programs use POSIX threads and log-domain computation, and output decoding time, workspace memory, and the decoded path.

## Usage

### Directory Structure

```text
flashfinal/
├── runner.py                 # Unified compilation and execution entry point
├── demo.json                 # Example configuration
├── requirements.txt          # Python dependencies
└── src/
    ├── baseline/             # Five baselines and the original FLASH implementations
    ├── program/              # FLASH+ and FLASH-BS+ implementations
    │   └── ablation/         # CET and CET + CGPI ablation variants
    └── generator/            # Synthetic input generation and real-data export
```

### Requirements

Linux, Python 3.9+, GCC, POSIX threads, and NumPy are required. SIEVE-BS and SIEVE-BS-Mp additionally require GLib 2 and `pkg-config`.

### Quick Start

Run the following commands from the repository root:

```bash
python3 -m pip install -r requirements.txt
python3 src/generator/rand_input_generator.py \
  -K 32 -T 128 -n 8 -s 7 -pA 0.25 -pB 1.0 \
  --type rand --output-dir data/demo
python3 runner.py demo.json
```

The example uses 32 states and an observation sequence of length 128. Results are saved to `output/demo/`, including a `summary.json` file and compilation and execution logs for each program. `demo.json` runs eight configurations; it does not run every supported baseline. Generate inputs once for a given input directory. To use existing inputs, run the runner directly; choose a new directory when generating inputs that must be kept separately.

To compile without running:

```bash
python3 runner.py demo.json --build-only
```

### Configuration

Edit `demo.json` to select the input dimensions and algorithms to run:

| Field | Meaning |
| --- | --- |
| `input.mode` | `simu` for synthetic inputs; `real` for inputs exported from real data. |
| `input.directory` | Input directory, specified as an absolute path or a path relative to the configuration file. |
| `input.K` / `input.T` | Number of states / observation sequence length. |
| `input.symbols` / `input.suffix` | Number of observation symbols / filename suffix for synthetic inputs. |
| `beam_width` | Beam width, ranging from 1 to K. |
| `runs` | List of runs, each specifying `program` and `threads`. |
| `output_dir` | Output directory, resolved relative to the configuration file. |
| `input.files` | Filename mapping for A, B, and Pi in real-input mode. |
| `defines` | Optional integer algorithm switches, such as `ENABLE_P2_WINDOW_INIT`. |
| `timeout_s` | Optional timeout per run in seconds; omit it for no time limit. |

Program IDs map to algorithms as follows. Ablation variants are named by their cumulative optimizations:

| Program ID | Algorithm |
| --- | --- |
| `vanilla` / `checkpoint` | Vanilla / Checkpoint Viterbi |
| `sieve-mp` / `sieve-bs` / `sieve-bs-mp` | SIEVE-Mp / SIEVE-BS / SIEVE-BS-Mp |
| `flash` / `flash-bs` | Original FLASH Viterbi / FLASH-BS Viterbi |
| `flash-cet` / `flash-bs-cet` | Corresponding original algorithm + CET |
| `flash-cet-cgpi` / `flash-bs-cet-cgpi` | Corresponding original algorithm + CET + CGPI |
| `flash-plus` / `flash-plus-bs` | FLASH+ Viterbi / FLASH-BS+ Viterbi, including CET + CGPI + PRKO |

Source filenames follow the paper terminology. `Plus` in a filename denotes the paper's superscript `+`; ablation program IDs use `cet` and `cet-cgpi` to match the cumulative optimizations.

| Paper algorithm / cumulative variant | Source file under `src/program/` |
| --- | --- |
| FLASH Viterbi+ (CET + CGPI + PRKO) | `FLASH-Viterbi-Plus.c` |
| FLASH-BS Viterbi+ (CET + CGPI + PRKO) | `FLASH-BS-Viterbi-Plus.c` |
| FLASH Viterbi + CET | `ablation/FLASH-Viterbi-CET.c` |
| FLASH Viterbi + CET + CGPI | `ablation/FLASH-Viterbi-CET-CGPI.c` |
| FLASH-BS Viterbi + CET | `ablation/FLASH-BS-Viterbi-CET.c` |
| FLASH-BS Viterbi + CET + CGPI | `ablation/FLASH-BS-Viterbi-CET-CGPI.c` |

Shared headers use `flash_plus_` or `flash_bs_plus_` prefixes and functional names for execution-path selection, data layout, task scheduling, and adaptive interval recovery. Ablation headers use `flash_cet_` and `flash_cgpi_` for the corresponding mechanisms. Model I/O and workspace-memory accounting retain descriptive shared names.

The thread parameter applies to the FLASH family. In the output, `time` is measured in seconds, `memory` in bytes, and `path` is the decoded state sequence. Memory accounting covers the decoding workspace and excludes model matrices. Beam search is approximate: a beam that is too narrow may yield a suboptimal path or fail to decode.

### Configuration Example

Save the following as `example.json` in the repository root to compare Vanilla, FLASH+, and FLASH-BS+ on the same input:

```json
{
  "input": {
    "mode": "simu",
    "directory": "data/example",
    "suffix": "K32_T128_pA0.250_pB1.000_s7_rand",
    "K": 32,
    "T": 128,
    "symbols": 8
  },
  "beam_width": 16,
  "defines": {"ENABLE_P2_WINDOW_INIT": 1},
  "runs": [
    {"program": "vanilla", "threads": 1},
    {"program": "flash-plus", "threads": 2},
    {"program": "flash-plus-bs", "threads": 2, "beam_width": 8}
  ],
  "output_dir": "output/example",
  "timeout_s": 60
}
```

```bash
python3 src/generator/rand_input_generator.py \
  -K 32 -T 128 -n 8 -s 7 -pA 0.25 -pB 1.0 \
  --type rand --output-dir data/example
python3 runner.py example.json
```

Each run can override the global `beam_width` or `defines` settings. In this example, FLASH-BS+ uses a beam width of 8. When changing the input dimensions or generation parameters, update the filename suffix accordingly and select a new input directory. To use existing inputs, run the runner directly without regenerating them.

### Outputs

After running the configuration above, the output directory has the following structure:

```text
output/example/
├── summary.json
├── 00-vanilla-P1/
├── 01-flash-plus-P2/
└── 02-flash-plus-bs-P2/
```

Each program directory contains `program.c`, the executable `program`, the compilation log `compile.log`, standard output `stdout.log`, and standard error `stderr.log`.

`summary.json` records the following information for each run:

| Field | Meaning |
| --- | --- |
| `program` / `threads` | Program ID / configured thread count. |
| `returncode` | Program exit code; 0 indicates normal completion. |
| `time_s` / `memory_bytes` | Decoding time / workspace memory reported by the program. |
| `native` | Parsed native output, including `time`, `memory`, and `path`. |
| `stdout` / `stderr` | Log file paths relative to the output directory. |

For compilation failures, check `compile.log`; for execution failures, check `stderr.log`. If a program exits with a nonzero code, its time and memory values in the summary are `null`. A compilation failure or timeout stops the current runner, and unfinished runs may have no summary entries. `--build-only` produces compilation artifacts without creating a summary for that invocation.

Repeated execution updates the corresponding files in the same output directory. Change `output_dir` to preserve multiple sets of results. The runner executes each run once; it does not automatically repeat measurements, compute medians, evaluate path quality, or generate plots.

## Data Generation

### Synthetic Inputs

```bash
python3 src/generator/rand_input_generator.py \
  -K 32 -T 128 -n 8 -s 7 -pA 0.25 -pB 1.0 \
  --type rand --output-dir data/demo
```

The generated files `A_<suffix>.txt`, `B_<suffix>.txt`, `Pi_<suffix>.txt`, and `ob_<suffix>.txt` store transition probabilities, emission probabilities, initial probabilities, and the observation sequence, respectively. For this example, `input.suffix` should be `K32_T128_pA0.250_pB1.000_s7_rand`.

Synthetic inputs use whitespace-delimited plain text with the following dimensions:

| File | Dimensions | Meaning |
| --- | --- | --- |
| `A_<suffix>.txt` | K × K | `A[i,j]` is the transition probability from state i to state j. |
| `B_<suffix>.txt` | K × symbols | `B[i,o]` is the probability of state i emitting symbol o. |
| `Pi_<suffix>.txt` | K values | Initial probability of each state. |
| `ob_<suffix>.txt` | T integers | Zero-based observation symbol IDs, ranging from 0 to symbols−1. |

Input matrices contain probability-domain values and do not need to be converted to logarithms beforehand. K, T, and symbols must match the actual file dimensions.

### Real Inputs

Prepare an HTK SCP file, the feature files it references, and matching HMMdefs. Replace all three `/path/to/...` placeholders below with actual paths. The export directory must be absent or empty. The example requires a model with at least 3965 emitting states; smaller models export fewer states, so adapt K and the filenames in `real.json` to the actual exported files. Then run:

```bash
python3 src/generator/real_input_generator.py \
  /path/to/export /path/to/inputs.scp /path/to/hmmdefs \
  --K 3965 --T 1024 --N 5 --sample-mode connected --seed 7
```

`--N 5` exports five length-1024 B matrices. Frames are concatenated in source-file name order; if the available frames are insufficient, the exporter cycles through them again. These outputs are therefore not guaranteed to be five independent utterances. The configuration below runs only the first B matrix. To run all five, create a configuration for each `B_3965_1024_1.txt` through `B_3965_1024_5.txt`, using a distinct `output_dir` for each.

Save the following configuration as `real.json`, replacing `/path/to/export` with the actual export directory:

```json
{
  "input": {
    "mode": "real",
    "directory": "/path/to/export",
    "K": 3965,
    "T": 1024,
    "files": {
      "A": "A_3965.txt",
      "B": "B_3965_1024_1.txt",
      "Pi": "Pi_3965.txt"
    }
  },
  "runs": [{"program": "flash-plus", "threads": 2}],
  "defines": {"ENABLE_P2_WINDOW_INIT": 1},
  "output_dir": "output/real"
}
```

```bash
python3 runner.py real.json
```

For real inputs, A has dimensions K × K, Pi contains K values, and B has dimensions **T × K**. `B[t,i]` is the emission likelihood of the observation at frame t under state i.

If `input.files` is omitted, the default filenames are `A.txt`, `B.txt`, and `Pi.txt`. The runner creates filename compatibility links in the output directory without copying the original matrices.
