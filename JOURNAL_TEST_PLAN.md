# FLASH 期刊扩展测试计划

更新时间：2026-06-05

## 1. 测试目标

本测试计划用于支撑 FLASH 期刊扩展实验。核心目标不是只证明某个版本更快，而是系统回答以下问题：

1. 各层优化分别带来多少收益。
2. 并行边界探测是否可靠，`SW_WARM_UP` 和 `SW_LOOK_AHEAD` 如何影响结果。
3. work-stealing 是否真正改善 FLASH 分治任务树的负载均衡。
4. `paral-unified` / `BS-paral-unified` 的统一线程池和失败重做机制是否有效。
5. FLASH-BS 中 beam width 对速度、内存、精度和连接失败的影响。
6. 方法在真实数据和负例场景下的适用边界。

## 2. 对比版本

当前 `src/program/common` 中可直接纳入测试的版本如下。

| 组别 | 程序 | 测试意义 |
|---|---|---|
| 精确基准 | `vanilla Viterbi` | 生成标准路径，用于 accuracy / boundary accuracy 对比 |
| FLASH 基础链 | `FLASH-base` | 原始 FLASH 分治框架对照 |
| FLASH 优化链 | `FLASH-opt` | log 预计算和矩阵访问优化收益 |
| FLASH 无锁队列 | `FLASH-nolock` | 去掉锁式共享队列后的调度开销变化 |
| FLASH work-stealing | `FLASH-ws` | per-thread deque + work-stealing 的负载均衡收益 |
| FLASH 并行边界 | `FLASH-paral` | 固定窗口并行边界探测 + work-stealing 的收益 |
| FLASH unified | `FLASH-paral-unified` | boundary/work 统一线程池与失败重做机制 |
| BS 基础链 | `FLASH-BS-base` | Beam Search 版本原始对照 |
| BS 优化链 | `FLASH-BS-opt` | BS 中 log/访存优化收益 |
| BS 无锁队列 | `FLASH-BS-nolock` | BS 中共享队列调度开销变化 |
| BS work-stealing | `FLASH-BS-ws` | BS 中 work-stealing 收益 |
| BS 并行边界 | `FLASH-BS-paral` | BS 中并行边界探测收益 |
| BS unified | `FLASH-BS-paral-unified` | BS 中 unified 线程池、严格连接失败和 redivide 重做机制 |

推荐消融顺序：

```text
FLASH-base -> FLASH-opt -> FLASH-nolock -> FLASH-ws -> FLASH-paral -> FLASH-paral-unified
FLASH-BS-base -> FLASH-BS-opt -> FLASH-BS-nolock -> FLASH-BS-ws -> FLASH-BS-paral -> FLASH-BS-paral-unified
```

## 3. 参数矩阵

### 3.1 规模参数

| 参数 | 建议取值 | 主要意义 |
|---|---|---|
| `K_STATE` | `32, 64, 128, 256, 512, 1024, 2048` | 状态数，影响 `K^2` 转移计算量和矩阵内存 |
| `obserRouteLEN` | `32, 64, 128, 256, 512, 1024, 2048, 4096` | 序列长度，影响任务树深度、边界数量和调度开销 |
| `MAX_THREADS` | `1, 2, 4, 8, 16, 32` | 线程扩展性、并行效率和负载均衡 |
| `BeamSearchWidth` | `K, K/2, K/4, K/8, 64, 32` | BS 版本速度、内存和精度折中 |
| `SW_WARM_UP` | `0, 5, 10, 20, 30, 50, 80, 100` | 验证 warm-up 对局部初始化误差的缓解作用 |
| `SW_LOOK_AHEAD` | `10, 20, 30, 50, 80, 100` | 验证边界合流需要的后看窗口长度 |

### 3.2 推荐固定设置

为避免全排列导致实验量过大，建议采用单变量 sweep。

| 实验 | 固定项 | 变化项 |
|---|---|---|
| K sweep | `T=512`, `threads=8 或 16` | `K_STATE` |
| T sweep | `K=512`, `threads=8 或 16` | `obserRouteLEN` |
| thread sweep | `K=512`, `T=512` | `MAX_THREADS` |
| beam sweep | `K=512`, `T=512`, `threads=8` | `BeamSearchWidth` |
| window sweep | `K=512`, `T=512`, `threads=8` | `SW_WARM_UP`, `SW_LOOK_AHEAD` |

## 4. 评价指标

| 指标 | 来源 | 作用 |
|---|---|---|
| `time` | 程序输出 | 总运行时间，主性能指标 |
| `firsttime` / `first_stage_time` | `paral` / `unified` 输出 | 边界预计算阶段耗时 |
| `task_stage_time` | `ws` / `paral` / `unified` 输出 | 任务调度和 segment 计算耗时 |
| `memory` | 程序估算 | 实现层估算内存 |
| `Max RSS memory` | `getrusage` 或 `/usr/bin/time -v` | 系统实际峰值内存 |
| `accuracy` | runner 对比 vanilla | 完整路径一致率 |
| `boundary_accuracy` | runner 对比 vanilla boundary | 并行边界预测是否可靠 |
| `boundary_total` | `paral` / `unified` 输出 | 被预解码的边界数量 |
| `boundary_converged` | `paral` / `unified` 输出 | 成功合流的边界数量 |
| `boundary_fallback` | `paral` / `unified` 输出 | 未合流、回退或重做后标记的边界数量 |
| `avg_lookahead_used` | `paral` / `unified` 输出 | 平均实际后看距离 |
| `tasks_per_thread` | `ws` / `paral` / `unified` 输出 | 各线程完成任务数，衡量负载均衡 |
| `active_time_per_thread` | `ws` / `paral` / `unified` 输出 | 各线程实际工作时间 |
| `steal_attempts` | `ws` / `paral` / `unified` 输出 | 尝试偷任务次数 |
| `steal_successes` | `ws` / `paral` / `unified` 输出 | 成功偷任务次数 |
| `idle_loops` | `ws` / `paral` / `unified` 输出 | 空闲等待程度 |
| `connect_successes` | `unified` 输出 | segment 严格连接成功次数 |
| `connect_failures` | `unified` 输出 | segment 严格连接失败次数 |
| `repair_tasks` | `unified` 输出 | 触发 redivide 修复的次数 |
| `fallback_full_runs` | `unified` 输出 | 完整 redivide 重做次数 |

注意：当前 unified 版本中的 `fallback_full_runs` 表示完整 redivide 重做，不是窄 beam 补点 fallback。

## 5. 核心实验

### 5.1 整体性能对比

固定参数：

```text
K=512, T=512, threads=8 或 16
```

比较版本：

```text
vanilla Viterbi
FLASH-base, FLASH-opt, FLASH-nolock, FLASH-ws, FLASH-paral, FLASH-paral-unified
FLASH-BS-base, FLASH-BS-opt, FLASH-BS-nolock, FLASH-BS-ws, FLASH-BS-paral, FLASH-BS-paral-unified
```

主要指标：

```text
time, memory, RSS, accuracy, first_stage_time, task_stage_time
```

实验意义：证明扩展版本相对基础版本有整体收益，同时确认输出路径正确性没有异常下降。

### 5.2 消融实验

横轴：

```text
base -> opt -> nolock -> ws -> paral -> paral-unified
```

纵轴：

```text
time, speedup, RSS, first_stage_time, task_stage_time
```

实验意义：拆分每一层优化的独立贡献。

| 版本变化 | 预期解释 |
|---|---|
| `base -> opt` | log 预计算和发射矩阵访问优化减少主循环开销 |
| `opt -> nolock` | 减少锁式共享队列同步开销 |
| `nolock -> ws` | work-stealing 改善任务树负载不均 |
| `ws -> paral` | 并行边界探测减少初始分治边界成本 |
| `paral -> paral-unified` | 统一线程池减少阶段隔离，并支持连接失败重做 |

### 5.3 线程扩展性实验

固定参数：

```text
K=512, T=512
threads=1, 2, 4, 8, 16, 32
```

主要指标：

```text
time, speedup, parallel efficiency, RSS,
tasks_per_thread, active_time_per_thread,
steal_attempts, steal_successes, idle_loops
```

派生指标：

```text
speedup(p) = time(1 thread) / time(p threads)
parallel_efficiency(p) = speedup(p) / p
steal_success_rate = steal_successes / max(steal_attempts, 1)
```

实验意义：说明线程数增加时收益如何变化，以及收益下降是来自任务粒度、偷任务失败、空转还是内存带宽。

### 5.4 K/T 规模实验

K sweep：

```text
K_STATE = 32, 64, 128, 256, 512, 1024, 2048
T = 512
threads = 8 或 16
```

T sweep：

```text
K = 512
obserRouteLEN = 32, 64, 128, 256, 512, 1024, 2048, 4096
threads = 8 或 16
```

实验意义：

| Sweep | 主要观察点 |
|---|---|
| K sweep | `K` 越大，单任务计算越重，计算优化和并行化收益应更明显 |
| T sweep | `T` 越大，任务树更深，边界探测和调度策略更重要 |
| 短 T | `paral` / `unified` 的边界探测开销可能超过收益 |

### 5.5 边界合流与窗口敏感性实验

固定参数：

```text
K=512, T=512, threads=8
```

变量：

```text
SW_WARM_UP = 0, 5, 10, 20, 30, 50, 80, 100
SW_LOOK_AHEAD = 10, 20, 30, 50, 80, 100
```

建议先分别 sweep，再选代表性组合做二维热图。

主要指标：

```text
boundary_convergence_rate = boundary_converged / boundary_total
fallback_rate = boundary_fallback / boundary_total
boundary_accuracy
avg_lookahead_used
first_stage_time
```

实验意义：

1. 证明 `SW_WARM_UP` 能降低局部初始化误差。
2. 证明 `SW_LOOK_AHEAD` 增大后边界合流更稳定，但边界阶段耗时也增加。
3. 找到 accuracy 和 first-stage time 之间的折中点。

### 5.6 调度优化实验

比较版本：

```text
FLASH-opt
FLASH-nolock
FLASH-ws
FLASH-paral
FLASH-paral-unified
```

主要指标：

```text
task_stage_time
tasks_per_thread
active_time_per_thread
steal_attempts
steal_successes
idle_loops
```

实验意义：证明 work-stealing 不是普通队列替换，而是针对 FLASH 分治任务树负载不均的执行层优化。

重点图表：

| 图 | 横轴 | 纵轴 |
|---|---|---|
| 每线程任务数柱状图 | thread id | tasks |
| 每线程工作时间柱状图 | thread id | active time |
| steal 成功率图 | threads | steal success rate |
| task-stage 时间图 | versions | task stage time |

### 5.7 FLASH-BS beam width 实验

固定参数：

```text
K=512, T=512, threads=8
BeamSearchWidth = K, K/2, K/4, K/8, 64, 32
```

比较版本：

```text
FLASH-BS-base
FLASH-BS-opt
FLASH-BS-ws
FLASH-BS-paral
FLASH-BS-paral-unified
```

主要指标：

```text
time, RSS, accuracy, boundary_accuracy,
boundary_convergence_rate, fallback_rate,
connect_failures, repair_tasks, fallback_full_runs
```

实验意义：

1. beam 越小，速度和内存通常更好。
2. beam 越小，路径 accuracy 可能下降。
3. beam 太小时更容易出现严格连接失败，`BS-paral-unified` 的 redivide 机制更容易被触发。

### 5.8 unified 失败重做机制实验

数据来源：

```text
src/generator/failure_case_generator.py
```

建议生成两类数据：

```text
narrow_channel
periodic_switch
```

比较版本：

```text
FLASH-paral-unified
FLASH-BS-paral-unified
```

主要指标：

```text
connect_failures
repair_tasks
fallback_full_runs
segments_enqueued
程序是否最终正常输出 path
```

成功判据：

```text
connect_failures > 0
repair_tasks > 0
fallback_full_runs > 0
程序退出码为 0
path 长度等于 obserRouteLEN
```

实验意义：证明第一次局部 boundary 或 segment 不兼容时，程序能够：

```text
停止线程池 -> 统一 ndivide 重算 boundary -> 重新入池 segment -> 完成最终路径
```

### 5.9 真实数据实验

建议参数：

```text
K = 32, 64, 128, 256, 512, 1024
T = 128, 256, 512, 1024, 2048
N >= 10，最好 N >= 30
threads = 8 或 16
```

比较版本：

```text
vanilla Viterbi
FLASH-base/opt/ws/paral/paral-unified
FLASH-BS-base/opt/ws/paral/paral-unified
```

主要指标：

```text
time, RSS, memory, accuracy,
boundary_accuracy, boundary_convergence_rate,
task_stage_time, repair_tasks
```

实验意义：证明优化不只适用于随机 HMM，也适用于真实 workload。

### 5.10 负例与适用范围实验

| 场景 | 参数或数据 | 预期现象 | 论文意义 |
|---|---|---|---|
| 短序列 | `T=32,64` | `paral/unified` 边界开销可能不划算 | 说明方法适用范围 |
| 小线程数 | `threads=1,2` | work-stealing 收益有限 | 说明调度优化需要并行度 |
| 线程过多 | `threads=32` 且任务少 | idle loops 增多、效率下降 | 说明任务粒度限制 |
| 窄 beam | `BeamSearchWidth=K/8,32` | accuracy 降低、连接失败增加 | 说明 BS 近似代价 |
| 难收敛数据 | failure-case generator | repair_tasks 增加 | 说明 redivide 机制必要性 |
| 均匀任务树 | 大 K、适中 T | work-stealing 优势变小 | 说明调度收益来源于不均衡 |

## 6. 推荐执行顺序

1. 跑 smoke，确认所有版本能编译运行。
2. 跑 `K=512, T=512, threads=8` 的完整版本对比。
3. 跑 FLASH 和 FLASH-BS 的消融实验。
4. 跑线程扩展实验。
5. 跑 K sweep 和 T sweep。
6. 跑 BS beam width sweep。
7. 跑 warm-up / look-ahead 敏感性实验。
8. 跑 failure-case 重做机制实验。
9. 跑真实数据实验。
10. 汇总负例和适用范围。

## 7. 建议输出图表

| 图表 | 横轴 | 纵轴 | 用途 |
|---|---|---|---|
| 整体 runtime 对比 | algorithm | time | 展示最终性能 |
| 消融 speedup | algorithm version | speedup over base | 拆分优化贡献 |
| K sweep | K | time / speedup | 展示规模扩展 |
| T sweep | T | time / speedup | 展示序列长度影响 |
| 线程扩展 | threads | speedup / efficiency | 展示并行扩展性 |
| RSS 对比 | algorithm | RSS | 展示实际内存 |
| boundary convergence | warm-up/look-ahead | convergence rate | 解释边界探测可靠性 |
| boundary accuracy | warm-up/look-ahead | accuracy | 验证局部边界是否正确 |
| task balance | thread id | tasks / active time | 解释 work-stealing |
| steal behavior | threads | steal success rate / idle loops | 解释调度开销 |
| beam width tradeoff | beam width | time / RSS / accuracy | 展示 BS 折中 |
| repair behavior | dataset | repair_tasks / success | 验证 unified 重做机制 |

## 8. 当前 runner 支持情况

`src/flash_runner.py` 当前已经支持：

1. `--mode simu|real|both`
2. `--programs all|flash|bs|指定程序列表`
3. `--smoke`
4. `--force-generate`
5. FLASH 和 FLASH-BS unified 程序注册
6. BS 自动 beam width 变体：`K, K/2, K/4, K/8`
7. CSV 中记录 boundary、scheduler、connect 和 repair 统计字段

当前仍建议后续补充：

1. 命令行直接指定 `K/T/threads/beam/SW`，减少手改配置。
2. 输出路径 log-likelihood。
3. 基于 vanilla 或完整 FLASH 的 relative error。
4. 更明确地区分 `boundary_fallback` 和 `fallback_full_runs` 的字段命名。
5. 单独的 failure-case runner，自动检查 `repair_tasks > 0`。

## 9. 实验结论组织建议

论文中建议按如下逻辑组织结果：

1. 整体对比：扩展版相较基础版更快。
2. 消融：说明速度来自哪些模块。
3. 边界实验：说明并行边界探测为什么可靠。
4. 调度实验：说明 work-stealing 为什么必要。
5. BS 实验：说明机制对近似 beam search 也有效。
6. 失败重做实验：说明 unified 对局部边界不兼容有恢复能力。
7. 真实数据和负例：说明方法普适性和边界条件。
