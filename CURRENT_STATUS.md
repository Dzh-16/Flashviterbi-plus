# FLASH Current Status

Updated: 2026-05-25

## 协作偏好与本地记忆

- 后续对话默认使用中文
- 后续新增或改写的 Markdown 文档默认使用中文
- 与期刊扩展相关的计划、实验记录、阶段总结优先写入本文件或同目录中文 Markdown 文档
- 若必须引用英文术语，优先采用“中文解释 + 英文术语”的写法

## Purpose

This file records the current understanding of the local `FLASH` project, including:

- code variant lineage and verified differences
- relationship to the ICDE conference paper
- current real-data pipeline status
- journal-extension direction
- concrete pending implementation and experiment tasks

This file is intended to be read and updated in future conversations.

## Repository State

- Local project path: `/home/neu-rt/dzh/FLASH`
- This folder is not a git worktree by itself.
- Upstream conference-paper code reference used for comparison:
  `https://github.com/Dzh-16/FLASH-Viterbi`
- Upstream compared commit:
  `e94f85b17794beb18f20534ff9ffc985029914df`

## Local Folder Structure

- `src/program/simu/`
  simulation-side C implementations and variants
- `src/program/real/`
  real-data-side C implementations
- `src/generator/`
  synthetic and real-data generation/export scripts
- `src/input/`
  generated workloads
- `src/result/`
  CSV outputs
- `data/`
  large real-data corpus and alignment-related files

## Verified Variant Lineage

Main non-BS simulation line:

`orin -> opt -> nolock / work -> paral`

Main BS simulation line:

`BS_orin -> BS_opt -> BS_nolock / BS_work -> BS_paral`

Interpretation:

- `orin`
  closest to original local base version, still uses lock-based thread-pool style scheduling and repeated `log()` during decoding
- `opt`
  reorders matrix layout and precomputes `log(Pi/A/B)`
- `nolock`
  replaces lock-based task queue with atomic lock-free shared queue
- `work`
  replaces shared-queue scheduling with per-thread deque plus work-stealing
- `paral`
  builds on `work` and adds sliding-window convergence-based first-pass boundary solving

Additional simulation file:

- `FLASH_Viterbi_multithread_403.c`
  intermediate experimental atomic-queue version, not part of the clean main lineage

## Verified Code-Level Changes

### 1. opt

Confirmed:

- changes storage access pattern of `A` and `B`
- changes `B` to time-major access in optimized versions
- performs log precomputation in initialization instead of repeated `log()` in the main loops

Representative files:

- `src/program/simu/FLASH_Viterbi_multithread_orin.c`
- `src/program/simu/FLASH_Viterbi_multithread_opt.c`
- `src/program/simu/FLASH_BS_Viterbi_multithread_opt.c`

### 2. nolock

Confirmed:

- removes mutex/condition based shared task queue
- uses atomics for queue-head/queue-tail based task publication/consumption

Representative files:

- `src/program/simu/FLASH_Viterbi_multithread_nolock.c`
- `src/program/simu/FLASH_BS_Viterbi_multithread_nolock.c`

### 3. work

Confirmed:

- introduces per-thread work deque
- uses Chase-Lev style work-stealing
- worker first pops from local deque and then steals from others

Representative files:

- `src/program/simu/FLASH_Viterbi_multithread_work.c`
- `src/program/simu/FLASH_BS_Viterbi_multithread_work.c`

### 4. paral

Confirmed:

- keeps the work-stealing execution framework
- adds sliding-window based first-pass boundary solving
- grows the forward evaluation window until traceback for a target boundary converges
- falls back to end-of-sequence decision if convergence does not happen early

Representative files:

- `src/program/simu/FLASH_Viterbi_multithread_paral.c`
- `src/program/simu/FLASH_BS_Viterbi_multithread_paral.c`

## Important Correction About Symbols

Do not confuse the meanings of `K`, `T`, and `T_STATE`.

For simulation code:

- `K_STATE`
  hidden-state size
- `obserRouteLEN`
  sequence length
- `T_STATE`
  observation-space size or emission width, often set to `50`

Therefore:

- in simulation, the commonly fixed value `50` is not the hidden-state size
- hidden-state size is `K_STATE`

For real-data code:

- `T_FRAME`
  frame length of the emission matrix and also the decoding length
- there is no separate external observation index file in the same sense as simulation

## Real-Data Pipeline Status

### Current Role

The current local real-data pipeline is not the first real-data experiment in the project history.
The ICDE conference paper already includes a real speech forced-alignment dataset using HTK and TIMIT.

Therefore, in a future journal extension, the current real-data pipeline should be positioned as:

- a parameterized and reproducible real-data workload construction pipeline
- not as the first introduction of real-data experiments

### Current Capabilities

Implemented in:

- `src/generator/real_input_generator.py`
- `src/real_runner.py`

Verified functions:

- parse HMM definitions and GMM emissions
- compute frame-level `B` matrices
- export `A.txt`, `Pi.txt`, and multiple `B_*.txt`
- reduce state graph size to target `K` using snowball sampling
- truncate/concatenate frame-level emissions to target sequence length `T`
- compare outputs against `vanilla Viterbi` and record accuracy

### Current Real-Data Execution Status

Most complete real-data implementation currently available:

- `src/program/real/FLASH_Viterbi_multithread_paral.c`

Other real-data files available:

- `src/program/real/FLASH_Viterbi_multithread.c`
- `src/program/real/FLASH_BS_Viterbi_multithread.c`
- `src/program/real/vanilla Viterbi.c`
- `src/program/real/checkpoint Viterbi.c`
- `src/program/real/SIEVE-Mp.c`
- `src/program/real/SIEVE-BS.c`
- `src/program/real/SIEVE-BS-Mp.c`

Missing full real-data variant coverage:

- no confirmed `real/FLASH_BS_*_work.c`
- no confirmed `real/FLASH_BS_*_paral.c`
- no adaptive real-data `paral` variant yet

## Conference Paper Coverage

Paper file reviewed:

- `/home/dzh/Flash_paper/2026086589.pdf`

Conference-paper core contributions already claimed there:

1. FLASH Viterbi:
   non-recursive divide-and-conquer plus pruning/parallelization
2. FLASH-BS Viterbi:
   dynamic beam search plus adaptability through `P` and `B`
3. hardware-friendly design:
   FPGA implementation and deployment-oriented design

Important paper fact:

- the conference paper already reports a forced-alignment dataset generated using HTK on the TIMIT corpus

Implication:

- "we now add real-data experiments" cannot be used as a main new journal contribution
- current real-data additions must be framed as systematic pipeline and evaluation extensions

## Journal Extension Direction

Recommended journal story:

- conference version:
  FLASH / FLASH-BS basic algorithm family
- journal version:
  execution-layer extensions plus systematic real-data workload construction

Recommended main contributions for the journal:

1. convergence-driven boundary decoding
2. adaptive parallel execution with work-stealing over non-recursive FLASH tasks
3. parameterized and reproducible real-data workload construction and evaluation

## What Can Be a Main Contribution

Strongest candidates:

- `paral`-style convergence-driven boundary solving
- adaptive execution framework built around `work` plus `paral`

Can support but should not be oversold:

- real-data workload construction pipeline
- variant-family ablation framework

Should remain implementation detail:

- A/B transposition
- log precomputation
- plain lock-free queue replacement
- CSV logging details
- ad hoc memory-accounting scripts

## Recommended Next Algorithm Additions

Most important next new method:

- `paral_adaptive`

Recommended design:

- start from current `paral`
- replace pure full-agreement convergence with more formal criteria
- add one or more of:
  - agreement ratio threshold
  - stable-round stopping
  - dynamic look-ahead growth

Suggested future filenames:

- `src/program/simu/FLASH_Viterbi_multithread_paral_adaptive.c`
- `src/program/simu/FLASH_BS_Viterbi_multithread_paral_adaptive.c`

Then later mirror into `src/program/real/`.

## Required Code Tasks for a Journal Extension

### High Priority

- implement adaptive `paral` for non-BS simulation
- implement adaptive `paral` for BS simulation
- port BS `work` and BS `paral` variants into real-data directory
- unify result schema in `simu_runner.py` and `real_runner.py`
- unify memory-accounting fields across all implementations

### Medium Priority

- extract more shared code across variants
- add runtime policy for variant selection
- add convergence-statistics reporting

## Required Experiments for a Journal Extension

### Must Have

1. full variant ablation
   `orin`, `opt`, `nolock`, `work`, `paral`, and future `paral_adaptive`

2. convergence behavior analysis
   report when and how early the sliding-window boundary solver converges

3. scheduling analysis
   quantify the benefit of work-stealing rather than only reporting final runtime

4. full real-data comparison
   not just one real-data FLASH variant

5. memory evaluation refinement
   separate:
   - theoretical algorithmic memory
   - implementation-accounted memory
   - observed RSS

6. negative-case analysis
   explicitly show when:
   - `nolock` does not help
   - `paral` is not worthwhile
   - beam width causes noticeable accuracy drop

### Very Desirable

- BS real-data work/paral comparison
- fixed-window vs adaptive-window comparison
- thread scaling study
- different graph sparsity / data distribution study

## Immediate Practical Plan

Recommended implementation order:

1. define the journal story around `work + paral + real pipeline`
2. add `paral_adaptive` in simulation non-BS
3. add `paral_adaptive` in simulation BS
4. port BS `work/paral` to real-data directory
5. unify runners and output fields
6. redo ablation experiments
7. run real-data experiments with full variant coverage
8. rewrite memory analysis section

## Current Bottom-Line Assessment

- As a direct "implementation improvements only" paper:
  not strong enough for a good journal
- As a journal extension of the conference paper:
  feasible, if the new paper centers on:
  - convergence-driven parallel decoding
  - adaptive execution over FLASH variants
  - systematic real-data workload construction and evaluation

## Related Key Files

Simulation variants:

- `src/program/simu/FLASH_Viterbi_multithread_orin.c`
- `src/program/simu/FLASH_Viterbi_multithread_opt.c`
- `src/program/simu/FLASH_Viterbi_multithread_nolock.c`
- `src/program/simu/FLASH_Viterbi_multithread_work.c`
- `src/program/simu/FLASH_Viterbi_multithread_paral.c`
- `src/program/simu/FLASH_BS_Viterbi_multithread_orin.c`
- `src/program/simu/FLASH_BS_Viterbi_multithread_opt.c`
- `src/program/simu/FLASH_BS_Viterbi_multithread_nolock.c`
- `src/program/simu/FLASH_BS_Viterbi_multithread_work.c`
- `src/program/simu/FLASH_BS_Viterbi_multithread_paral.c`

Real-data pipeline:

- `src/generator/real_input_generator.py`
- `src/generator/tri_input_generator.py`
- `src/real_runner.py`

Simulation pipeline:

- `src/generator/rand_input_generator.py`
- `src/simu_runner.py`
- `src/simu222.py`

Paper:

- `/home/dzh/Flash_paper/2026086589.pdf`
