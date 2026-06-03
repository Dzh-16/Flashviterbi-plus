# FLASH 期刊扩展路线：代码改写、论文表述与实验计划

更新时间：2026-06-02

## 1. 扩展版总体主线

当前扩展版不应简单描述为“FLASH 又做了一些工程优化”，而应围绕以下主线展开：

> 相比原始 FLASH 方法主要关注非递归分治、剪枝和空间效率，扩展版进一步关注 FLASH 在多线程 CPU 上的实际执行效率。我们从数值计算、边界求解和任务调度三个层面优化其运行路径，并通过系统消融、真实数据和内存分析验证这些优化的有效性。

建议将扩展版贡献概括为四点：

1. 存储布局与 log 空间预计算，减少主循环访存和重复数值计算。
2. 基于幸存路径合流的并行边界探测，用多个局部窗口替代原始串行全序列边界遍历。
3. 从锁式共享队列到无锁队列，再到 work-stealing 的任务调度优化。
4. 在 FLASH-BS 和真实数据 workload 上验证上述执行层优化的普适性，并补充三层内存评测。

## 2. 现有 `paral` 方法解释

当前 `FLASH_Viterbi_multithread_paral.c` 的核心思想是：

> 固定窗口的并行边界预解码 + work-stealing 子任务调度。

它先均匀选择多个目标边界 `target`，再为每个边界启动一个 `sw_worker`。每个 `sw_worker` 从 `target - SW_WARM_UP` 开始，在目标边界附近做局部 Viterbi 前向计算，并记录每个当前状态的幸存路径回溯到 `target` 时经过哪个状态。

核心变量含义：

| 变量 | 含义 |
|---|---|
| `T1[2][K_STATE]` | 当前时刻每个状态的最优分数 |
| `T2[2][K_STATE]` | 当前时刻每个状态的幸存路径回溯到 `target` 时的状态 |
| `SW_WARM_UP` | 从 `target` 前多少步开始局部计算，用于削弱未知前缀分数影响 |
| `SW_LOOK_AHEAD` | 至少向 `target` 后看多少步后开始检查合流 |

当前源码默认：

```c
#define SW_WARM_UP 30
#define SW_LOOK_AHEAD 30
```

通过 `simu_runner.py` 跑实验时会被替换为：

```python
sw_size = int(math.log(p['K_STATE'], 2) + 1) * 5
```

因此，`K_STATE=512` 时实际 `SW_WARM_UP = SW_LOOK_AHEAD = 50`。

## 3. 合流不变性的理论依据

合流不变性的直观含义是：

> 如果在某个时刻，所有当前状态的幸存路径回溯到目标边界 `target` 时都经过同一个状态，那么后续继续做 Viterbi 递推时，这个 `target` 处的状态不会再改变。

形式化定义：

设 `P_t(j)` 表示到达时间 `t`、状态 `j` 的 Viterbi 幸存路径，`P_t(j)[m]` 表示这条路径在目标边界 `m` 处的状态。

如果在某个 look-ahead 时刻 `r` 满足：

```text
对任意状态 j，都有 P_r(j)[m] = s*
```

则称边界 `m` 在 `r` 时刻合流到状态 `s*`。

不变性推导：

1. 在 `r+1` 时刻，任意状态 `u` 的幸存路径一定继承自 `r` 时刻某个前驱状态 `j*` 的幸存路径。
2. 由于所有 `P_r(j)` 在边界 `m` 处都经过 `s*`，所以被继承的 `P_r(j*)` 在 `m` 处也经过 `s*`。
3. 因此 `P_{r+1}(u)[m] = s*`。
4. 由归纳可知，对所有后续时刻 `t >= r`，边界 `m` 处的状态都保持为 `s*`。

所以，一旦所有 `T2[cur][i]` 相同，代码就可以安全地提前写入：

```c
vit->Ans[target] = first_traceback;
```

## 4. `SW_WARM_UP` 的作用与限制

当前 `sw_worker` 在 `L > 0` 时没有使用完整前缀分数，而是这样初始化：

```c
T1[0][i] = vit->B[T_obs][i];
```

这等价于认为窗口左端 `L` 之前所有状态的前缀分数相同。严格来说，这不是完整全局 Viterbi 初始化，而是一种局部窗口近似。

`SW_WARM_UP` 的作用是：

> 从 `target` 前面一段距离开始局部动态规划，让候选路径在到达 `target` 前先经历一段路径竞争，从而削弱未知前缀分数对目标边界判断的影响。

更形式化地看，完整全局边界分数应包含：

```text
真实前缀分数 δ_L(i) + 从 L 到 target 的局部路径分数
```

当前局部窗口近似忽略了 `δ_L(i)` 的差异。`SW_WARM_UP` 不能让该差异严格消失，但可以让 `L` 到 `target` 的局部路径竞争更充分。当局部最优路径的分数优势大于被忽略的前缀误差范围时，局部边界结果就会与全局结果一致。

因此，论文中应谨慎表述：

> `SW_WARM_UP` 用于降低局部初始化误差，而不是严格保证局部边界一定等于全局边界。该机制需要通过边界一致率和 warm-up 敏感性实验进行验证。

## 5. 需要进行的代码改写

### 5.1 统一实验 runner

涉及文件：

- `src/simu_runner.py`
- `src/real_runner.py`

需要改写：

1. 将所有算法版本纳入统一批跑，包括 `orin`、`opt`、`nolock`、`work`、`paral`、未来的 `paral_adaptive`。
2. 统一 simulation 和 real-data 的 CSV 字段。
3. 允许命令行指定算法列表、`K`、`T`、线程数、beam width、随机种子。
4. 保留原始 GitHub 版本或本地 `orin` 作为原始 FLASH 对照。

原因：

> 没有统一 runner，就无法稳定地产出消融图、线程扩展图、真实数据对比图。期刊扩展需要证明每一层优化的独立收益，runner 是所有实验的基础。

### 5.2 给 `paral` 增加边界收敛统计

涉及文件：

- `src/program/common/FLASH-paral.c`
- `src/program/common/FLASH-BS-paral.c`
- `src/flash_runner.py`

当前实现状态：已完成低开销统计版。源码中通过 `ENABLE_STATS` 控制是否输出边界统计，默认开启；设为 `0` 时可以关闭统计输出并保留原运行流程。

已新增统计：

| 字段 | 含义 |
|---|---|
| `boundary_total` | 需要预解码的边界总数 |
| `boundary_converged` | 提前合流成功的边界数 |
| `boundary_fallback` | 未合流、走到末尾回退的边界数 |
| `avg_lookahead_used` | 平均实际向后看了多少步 |
| `max_lookahead_used` | 最大向后看了多少步 |
| `first_stage_time` | 边界预解码阶段时间 |
| `boundary_accuracy` | 边界预测结果与 vanilla Viterbi 在相同 target 位置的一致率，由 runner 计算 |

说明：当前实现不改变 `paral` 的窗口推进策略，仍在固定 `SW_LOOK_AHEAD` 处判断是否合流，因此统计开销较低。若后续实现 `paral_adaptive`，可以把合流检查改为逐步检查，再用同一组字段记录最早收敛位置。

原因：

> 当前代码只能输出 `Fime`，无法说明边界为什么能提前确定、提前确定了多少、失败了多少。没有这些统计，`paral` 只能被看作普通并行优化，难以成为论文贡献。

### 5.3 给 `work` 和 `paral` 增加调度统计

涉及文件：

- `src/program/common/FLASH-ws.c`
- `src/program/common/FLASH-BS-ws.c`
- `src/program/common/FLASH-paral.c`
- `src/program/common/FLASH-BS-paral.c`
- `src/flash_runner.py`

当前实现状态：已完成。调度统计与 5.2 边界统计共用 `ENABLE_STATS` 开关，默认开启；设为 `0` 时同时关闭边界统计与调度统计输出。

已新增统计：

| 字段 | 含义 |
|---|---|
| `tasks_per_thread` | 每个线程完成的任务数 |
| `steal_attempts` | 尝试偷任务次数 |
| `steal_successes` | 成功偷任务次数 |
| `idle_loops` | 空闲等待或让出 CPU 次数 |
| `active_time_per_thread` | 每个线程实际工作时间 |
| `task_stage_time` | work-stealing 阶段耗时 |

说明：`tasks_per_thread` 与 `active_time_per_thread` 以数组形式写入 CSV；`steal_attempts`、`steal_successes`、`idle_loops` 当前写入全线程汇总值。统计点只包围任务调度和 `nvviter` 调用，不进入状态转移内层循环，因此属于低开销调度观测。

原因：

> work-stealing 的论文价值不在于“换了一个队列”，而在于它缓解了 FLASH 分治任务树中的任务不均衡。必须用线程负载和 steal 行为证明这一点。

### 5.4 实现 `paral_adaptive`

建议新增文件：

- `src/program/simu/FLASH_Viterbi_multithread_paral_adaptive.c`
- `src/program/simu/FLASH_BS_Viterbi_multithread_paral_adaptive.c`

建议第一版策略：

| 版本 | 策略 |
|---|---|
| non-BS | 动态 look-ahead + 稳定轮次 + 完全一致合流 |
| BS | 动态 look-ahead + 稳定轮次 + agreement ratio |

建议参数：

| 参数 | 含义 |
|---|---|
| `SW_INIT_LOOK_AHEAD` | 初始前瞻长度 |
| `SW_STEP_LOOK_AHEAD` | 未稳定时每次增加的前瞻步长 |
| `SW_MAX_LOOK_AHEAD` | 最大前瞻长度 |
| `SW_STABLE_ROUNDS` | 连续多少轮边界结果不变才停止 |
| `SW_AGREE_RATIO` | BS 版本中允许的合流比例阈值 |

原因：

> 当前 `paral` 是固定窗口基础版，期刊版更需要一个“自适应边界求解”作为明确新增算法。`paral_adaptive` 可以把启发式优化提升为可描述、可调参、可实验分析的方法模块。

### 5.5 输出路径 likelihood 与 relative error

涉及文件：

- vanilla Viterbi
- FLASH 系列
- FLASH-BS 系列
- runner

需要新增：

1. 输出最终路径的 log-likelihood。
2. 以 vanilla 或完整 FLASH 为基准计算 relative error。
3. 对 BS 版本同时报告路径一致率和 relative error。

原因：

> 路径一致率对精确版本还可以，但对 BS 近似版本不够。beam width 变小时路径可能不同，但 likelihood 误差很小，因此必须报告 relative error。

### 5.6 统一三层内存输出

需要统一输出：

| 类型 | 含义 |
|---|---|
| 理论内存 | 复杂度口径，如 `O(K)`、`O(PK)`、`O(BP)` |
| 实现估算内存 | 代码结构体、数组、线程栈估算 |
| 实际 RSS | `ru_maxrss` 或 `/usr/bin/time -v` |

原因：

> FLASH 的核心卖点之一是空间效率。只报告一个 memory 数字会被质疑口径不清。三层内存分析可以解释理论、实现和系统实际运行之间的差异。

## 6. 论文中的建议表述

### 6.1 存储和数值计算优化

建议表述：

> 我们首先对 FLASH 的基础执行路径进行数据布局和数值计算优化。通过将概率矩阵预先转换到 log 空间，并调整发射矩阵的访问方向，避免了动态规划循环中的重复对数计算和不必要的访存开销。

注意：

> 该部分应作为底层性能优化，不建议单独放在贡献列表首位。

### 6.2 并行边界探测

建议表述：

> 我们将原始 FLASH 中串行的初始边界求解过程，扩展为并行的局部边界探测过程。每个线程围绕一个目标边界执行有限窗口内的前向动态规划，并通过幸存路径在目标边界处的合流性判断该边界状态是否已经稳定。

补充说明：

> 合流检测是提前停止的充分条件。若所有幸存路径在目标边界处合流，则该边界状态在后续 Viterbi 扩展中保持不变。若未检测到合流，则算法继续推进并回退到完整后缀选择，避免错误提前切分。

### 6.3 `SW_WARM_UP` 与局部初始化

建议表述：

> 为了使边界探测线程能够独立并行执行，算法不显式依赖目标边界之前的完整前缀分数。我们引入 warm-up 区间，使局部路径在到达目标边界前先经历一段动态规划竞争，从而降低未知前缀分数对边界判断的影响。

谨慎表述：

> warm-up 并不提供无条件理论保证，因此本文进一步通过 warm-up 敏感性和边界一致率实验验证该局部近似在实际 workload 中的可靠性。

### 6.4 work-stealing 调度

建议表述：

> 原始 FLASH 使用锁式共享队列调度分治子任务，在任务粒度不均和线程数增加时可能产生锁竞争和线程等待。我们进一步设计基于 per-thread deque 的 work-stealing 执行层，使空闲线程可以主动从其他线程获取任务，从而提升非均匀任务树下的负载均衡能力。

### 6.5 `paral_adaptive`

建议表述：

> 在固定窗口边界探测基础上，我们进一步提出自适应边界探测策略。该策略根据幸存路径合流情况动态调整前瞻范围，并要求边界状态连续稳定若干轮后才提前接受，从而在易收敛场景中减少边界探测成本，在难收敛场景中降低误判风险。

## 7. 必须测的实验

### 7.1 原始 FLASH 与扩展版本整体对比

目的：

> 证明扩展版相较 GitHub 原始 FLASH 的收益，而不是只和 baseline 比。

对比对象：

| 类别 | 算法 |
|---|---|
| 原始版本 | GitHub `FLASH_Viterbi_multithread.c`、`FLASH_BS_Viterbi_multithread.c` |
| 本地版本 | `orin`、`opt`、`nolock`、`work`、`paral`、`paral_adaptive` |
| baseline | `Vanilla`、`Checkpoint`、`SIEVE-Mp`、`SIEVE-BS`、`SIEVE-BS-Mp` |

指标：

- 总运行时间
- 初始边界阶段时间
- 任务执行阶段时间
- memory estimate
- RSS
- 路径一致率
- relative error

### 7.2 完整消融实验

目的：

> 拆清楚每一层优化的独立收益。

版本顺序：

```text
orin -> opt -> nolock -> work -> paral -> paral_adaptive
```

要画的图：

| 图 | 横轴 | 纵轴 |
|---|---|---|
| runtime 消融图 | 版本 | 总时间 |
| first-stage 消融图 | 版本 | 初始阶段时间 |
| memory 消融图 | 版本 | RSS 或估算内存 |
| speedup breakdown | 版本 | 相对 `orin` 加速比 |

### 7.3 边界合流与 warm-up 敏感性实验

目的：

> 证明 `SW_WARM_UP` 和合流检测确实有效。

变量：

```text
SW_WARM_UP = 0, 5, 10, 20, 30, 50, 80, 100
SW_LOOK_AHEAD = 10, 20, 30, 50, 80, 100
```

指标：

| 指标 | 作用 |
|---|---|
| `boundary_convergence_rate` | 多少边界提前合流 |
| `boundary_accuracy` | 提前边界与完整 Viterbi 是否一致 |
| `fallback_rate` | 未合流边界比例 |
| `avg_lookahead_used` | 平均向后看了多少 |
| `first_stage_time` | 边界阶段耗时 |

原因：

> 当前局部窗口没有完整前缀分数，必须通过该实验说明 warm-up 能降低局部初始化误差，并展示多大 warm-up 比较合适。

### 7.4 调度优化实验

目的：

> 证明 work-stealing 不是普通实现替换，而是针对 FLASH 非均匀任务树的执行层优化。

对比：

```text
opt: mutex + condition shared queue
nolock: atomic shared queue
work: per-thread deque + work-stealing
paral: boundary pre-solving + work-stealing
```

指标：

- steal 尝试次数
- steal 成功次数
- 每线程任务数
- 每线程工作时间
- 空转次数
- task-stage runtime

### 7.5 线程扩展性实验

目的：

> 证明方法随线程数增加仍然有效，并解释何时收益下降。

变量：

```text
threads = 1, 2, 4, 8, 16, 32
```

指标：

- runtime
- speedup
- parallel efficiency
- RSS
- steal success rate

### 7.6 FLASH-BS 扩展实验

目的：

> 证明新执行层也适用于 beam search 版本，并分析 beam width 对速度、内存、精度和边界合流的影响。

变量：

```text
BeamSearchWidth = K, K/2, K/4, K/8, 64, 32
```

指标：

- runtime
- RSS
- path accuracy
- relative error
- boundary convergence rate
- fallback rate

### 7.7 真实数据实验

目的：

> 证明优化不只在随机 HMM 上有效。

至少覆盖：

| 算法 | 是否必须 |
|---|---|
| `Vanilla` | 必须 |
| `Checkpoint` | 必须 |
| `SIEVE-Mp` | 必须 |
| `SIEVE-BS` | 必须 |
| `SIEVE-BS-Mp` | 必须 |
| `FLASH` | 必须 |
| `FLASH-BS` | 必须 |
| `FLASH_work` | 强烈建议 |
| `FLASH_paral` | 必须 |
| `FLASH_BS_work/paral` | 强烈建议 |
| `paral_adaptive` real 版本 | 期刊强贡献需要 |

变量：

```text
K = 32, 64, 128, 256, 512, 1024
T = 128, 256, 512, 1024, 2048
N >= 10，最好 N >= 30
```

### 7.8 负例与适用范围实验

目的：

> 主动说明方法边界，增强论文可信度。

需要展示：

| 场景 | 可能现象 |
|---|---|
| 短序列 `T` 很小 | `paral` 额外边界探测开销可能不划算 |
| 线程数很小 | work-stealing 收益有限 |
| 极稀疏图 | SIEVE 类方法可能仍然更快 |
| beam width 太小 | BS 精度明显下降 |
| 难收敛数据 | fallback rate 升高 |
| 任务非常均匀 | work-stealing 相比 atomic queue 优势变小 |

## 8. 建议的执行顺序

1. 统一 runner 和 CSV 字段。
2. 给 `paral` 加边界收敛统计。
3. 给 `work/paral` 加调度统计。
4. 跑 `orin -> opt -> nolock -> work -> paral` 的 simulation 消融。
5. 做 warm-up 和 look-ahead 敏感性实验。
6. 实现 non-BS `paral_adaptive`。
7. 实现 BS `paral_adaptive`。
8. 补 real-data 完整对比。
9. 做三层内存分析。
10. 整理负例实验和适用范围讨论。

## 9. 期刊贡献强度判断

仅靠以下内容不足以支撑会议扩展的 30%：

- 单纯 log 预计算
- 单纯矩阵转置
- 单纯无锁队列
- 单纯补几个真实数据结果

更稳的 30% 新内容应由以下部分共同支撑：

| 部分 | 贡献强度 |
|---|---|
| 存储和数值优化 | 中等，作为底层加速基础 |
| 合流驱动的并行边界探测 | 强，作为新增方法 |
| work-stealing 执行层 | 强，作为系统执行层贡献 |
| `paral_adaptive` | 很强，作为期刊新增算法模块 |
| 系统化消融、真实数据、内存和负例实验 | 强，作为期刊完整性支撑 |

最终建议：

> 将 `paral` 作为固定窗口基础版，将 `paral_adaptive` 作为期刊扩展版核心方法。论文中重点证明：合流检测的理论充分性、warm-up 对局部初始化误差的缓解作用、work-stealing 对非均匀任务树的调度收益，以及这些机制在 FLASH-BS 和真实数据上的普适性。
