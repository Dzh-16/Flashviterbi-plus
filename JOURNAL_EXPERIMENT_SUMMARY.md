# FLASH 实验与版本贡献总览

更新时间：2026-06-08

本文档总结当前 runner 配置中已经形式化的主要实验、对应生成的图片，以及各个程序版本在论文叙事中的贡献定位。详细参数可参考 `src/flash_runner_tasks.json`，测试设计背景可参考 `JOURNAL_TEST_PLAN.md` 和 `JOURNAL_EXTENSION_ROADMAP.md`。

## 1. 实验主线

当前实验围绕三条主线展开：

1. **执行层消融**：从基础 FLASH 到优化、无锁队列、work-stealing、并行边界、统一线程池，逐层观察性能和正确性变化。
2. **参数敏感性**：观察线程数、状态数 `K_STATE`、序列长度 `obserRouteLEN`、beam width、warm-up 窗口对速度和 accuracy 的影响。
3. **数据类型与真实数据验证**：在 simulation 的 `rand/cyclic` 数据和 real 数据上验证方法适用性，并记录 failure/redivide 情况。

图中的 `time` 反映运行时间，`accuracy` 反映与 `vanilla Viterbi` 的完整路径一致率。图中空心点表示该数据点经历过失败检测后的统一重算或 repair。

## 2. 实验与图片对应关系

### 2.1 Simulation 实验

| runner task | 主要变量 | 比较版本 | 对应图片 | 图的意义 |
|---|---|---|---|---|
| `flash_ablation_multidata` | `type={rand,cyclic}`, `seed={26,37,73}` | `FLASH-base`, `FLASH-opt`, `FLASH-nolock`, `FLASH-ws`, `FLASH-paral`, `FLASH-paral-unified` | `src/result/figures/simu/flash_ablation_multidata_time.png`, `src/result/figures/simu/flash_ablation_multidata_accuracy.png` | 非 BS 版本消融。说明每层优化对时间和正确性的影响。 |
| `bs_ablation_multidata` | `type={rand,cyclic}`, `seed={26,37,73}`, full beam | `FLASH-BS-base`, `FLASH-BS-opt`, `FLASH-BS-nolock`, `FLASH-BS-ws`, `FLASH-BS-paral`, `FLASH-BS-paral-unified` | `src/result/figures/simu/bs_ablation_multidata_time.png`, `src/result/figures/simu/bs_ablation_multidata_accuracy.png` | BS 版本消融。验证 beam search 框架下同样的优化链是否有效。 |
| `thread_scaling_multidata` | `MAX_THREADS={1,2,4,8,16,32}` | `ws/paral/unified` 及 BS 对应版本 | `src/result/figures/simu/thread_scaling_multidata_time.png`, `src/result/figures/simu/thread_scaling_multidata_accuracy.png` | 线程扩展性。观察线程数增加后是否继续加速，以及 accuracy 是否稳定。 |
| `k_sweep_multidata` | `K_STATE={32,64,128,256,512,1024}` | `opt/ws/paral/unified` 及 BS 对应版本 | `src/result/figures/simu/k_sweep_multidata_time.png`, `src/result/figures/simu/k_sweep_multidata_accuracy.png` | 状态数规模实验。说明 `K` 增大后计算量和优化收益如何变化。BS 与非 BS 比较时只采用 full beam 行。 |
| `t_sweep_multidata` | `obserRouteLEN={32,64,128,256,512,1024,2048,4096}` | `opt/ws/paral/unified` 及 BS 对应版本 | `src/result/figures/simu/t_sweep_multidata_time.png`, `src/result/figures/simu/t_sweep_multidata_accuracy.png` | 序列长度规模实验。观察任务树深度、调度开销和边界方法对长序列的影响。 |
| `bs_beam_sweep_multidata` | `BeamSearchWidth={512,256,128,64,32,16}`, 多 `type/seed` | BS 系列版本 | `src/result/figures/simu/bs_beam_sweep_multidata_time.png`, `src/result/figures/simu/bs_beam_sweep_multidata_accuracy.png` | 多数据 beam 敏感性。展示 beam 变窄后速度和 accuracy 的总体趋势。 |
| `bs_beam_sweep_singledata` | 固定 `type=rand, seed=26`，只变 `BeamSearchWidth={32,64,128,256,512}` | BS 系列版本 | `src/result/figures/simu/bs_beam_sweep_singledata_time.png`, `src/result/figures/simu/bs_beam_sweep_singledata_accuracy.png` | 单数据 beam 敏感性。避免混合不同数据难度，用于展示同一数据上 beam width 的影响。 |
| `warmup_sweep_multidata` | `SW_WARM_UP={0,5,10,20,30,50,80,100}`, 多 `type/seed` | `FLASH-paral`, `FLASH-paral-unified`, `FLASH-BS-paral`, `FLASH-BS-paral-unified` | `src/result/figures/simu/warmup_sweep_multidata_time.png`, `src/result/figures/simu/warmup_sweep_multidata_accuracy.png` | 多数据 warm-up 敏感性。说明边界局部初始化窗口对稳定性和代价的影响。 |
| `warmup_sweep_singledata` | 固定 `type=rand, seed=26`，只变 `SW_WARM_UP` | `FLASH-paral`, `FLASH-paral-unified`, `FLASH-BS-paral`, `FLASH-BS-paral-unified` | `src/result/figures/simu/warmup_sweep_singledata_time.png`, `src/result/figures/simu/warmup_sweep_singledata_accuracy.png` | 单数据 warm-up 敏感性。用于解释 warm-up 不是严格单调保证，而是降低局部初始化误差。 |

### 2.2 Real 数据实验

| runner task | 主要变量 | 比较版本 | 对应图片 | 图的意义 |
|---|---|---|---|---|
| `real_smoke` | `K=512`, `T=32`, `MAX_THREADS=4`, `N=2` | `FLASH-paral`, `FLASH-paral-unified`, `FLASH-BS-paral`, `FLASH-BS-paral-unified` | `src/result/figures/real/real_smoke_time.png`, `src/result/figures/real/real_smoke_accuracy.png` | 真实数据冒烟测试。确认真实输入路径、矩阵格式和核心版本都可运行。 |
| `real_thread_scaling` | `MAX_THREADS={1,2,4,8,16,32}` | `FLASH-ws`, `FLASH-paral`, `FLASH-paral-unified`, `FLASH-BS-ws`, `FLASH-BS-paral`, `FLASH-BS-paral-unified` | `src/result/figures/real/real_thread_scaling_time.png`, `src/result/figures/real/real_thread_scaling_accuracy.png` | 真实数据线程扩展性。验证 simulation 中的并行收益是否能迁移到真实 workload。 |
| `real_scale_matrix` | `K_STATE={32,64,128,256,512,1024}`, `T={128,256,512,1024,2048}` | `opt/ws/paral/unified` 及 BS 对应版本 | `src/result/figures/real/real_scale_matrix_time.png`, `src/result/figures/real/real_scale_matrix_accuracy.png` | 真实数据规模矩阵实验。观察不同 `K/T` 组合下的性能和路径一致性。 |

## 3. 每类图如何解读

| 图类型 | 主要看什么 | 论文中可回答的问题 |
|---|---|---|
| ablation time | 各版本平均耗时 | 每一层优化是否带来可见收益，收益主要来自计算优化、调度优化还是边界并行。 |
| ablation accuracy | 各版本路径一致率 | 优化是否保持与 vanilla 的一致性，是否出现局部边界导致的 accuracy 下降。 |
| thread scaling time | 线程数增加时的时间变化 | 方法是否具备并行扩展性，在哪些线程数后收益变缓。 |
| K/T sweep time | 随状态数或序列长度变化的时间 | 方法适合大 `K` 还是长 `T`，计算密集和调度密集场景下收益是否不同。 |
| beam sweep time/accuracy | beam width 对速度和 accuracy 的影响 | BS 版本在速度、内存和路径一致性之间的折中。 |
| warmup sweep time/accuracy | warm-up 对边界判断的影响 | `SW_WARM_UP` 如何降低局部初始化误差，以及过小窗口为何可能 accuracy 下降。 |
| real time/accuracy | 真实数据上的性能和稳定性 | simulation 结论是否能推广到真实输入。 |

## 4. 版本贡献定位

### 4.1 非 BS 版本

| 版本 | 相对前一版本的主要变化 | 论文贡献定位 |
|---|---|---|
| `vanilla Viterbi` | 标准完整 Viterbi，作为 runner 的 accuracy 基准 | 提供正确路径参考，不作为加速版本参与消融。 |
| `FLASH-base` | FLASH 分治式多线程基础实现 | 原始 FLASH 多线程框架对照，用于衡量后续优化收益。 |
| `FLASH-opt` | log 空间预计算、矩阵访问布局优化 | 证明数值计算和访存优化能减少内层循环开销。 |
| `FLASH-nolock` | 共享队列由锁式方式转为更轻量的原子队列 | 证明调度同步开销会影响分治任务树执行。 |
| `FLASH-ws` | 引入 per-thread deque 和 work-stealing | 证明 FLASH 分治任务存在负载不均，work-stealing 可以改善线程利用率。 |
| `FLASH-paral` | 并行 boundary 预解码 + segment work-stealing | 将串行边界求解提前并行化，减少分治边界等待。 |
| `FLASH-paral-unified` | boundary task 和 segment task 进入同一线程池，加入严格连接检测和 redivide 重做 | 解决阶段隔离和失败处理问题，是当前非 BS 主贡献版本。 |

### 4.2 BS 版本

| 版本 | 相对前一版本的主要变化 | 论文贡献定位 |
|---|---|---|
| `FLASH-BS-base` | Beam Search 版 FLASH 基础实现 | 展示 beam pruning 下的速度/accuracy 折中基线。 |
| `FLASH-BS-opt` | BS 内部 log/访存优化 | 验证计算优化在剪枝版本中仍然有效。 |
| `FLASH-BS-nolock` | BS 任务队列去锁化 | 验证调度同步优化在 BS 版本中的收益。 |
| `FLASH-BS-ws` | BS 版本 work-stealing | 观察剪枝后任务粒度变化时 work-stealing 是否仍有效。 |
| `FLASH-BS-paral` | BS 版本并行 boundary 预解码 | 将并行边界思想迁移到 beam search，观察窄 beam 下连接失败风险。 |
| `FLASH-BS-paral-unified` | BS 版本统一线程池、严格连接检测、失败后 ndivide 重做 | 处理 beam pruning 导致的 boundary/segment 连接失败，是 BS 侧最完整版本。 |

## 5. 当前关键实现修正对实验的影响

近期为了让实验结果更可靠，代码中统一修复了几类影响 accuracy 的问题：

1. **单点 segment 覆盖问题**：当 `L == R` 时，旧逻辑可能把已由全局 ndivide 得到的右端点状态覆盖成左侧状态，导致短 DAG 或末端 boundary accuracy 下降。现在所有相关版本都避免覆盖已知合法状态。
2. **队列退出条件问题**：旧 base/opt/nolock 队列曾依赖固定任务数退出，在短序列或 ndivide root 数变化时会提前退出或等待不存在任务。现在改为动态工作计数或 active task 判断。
3. **BS full beam accuracy 问题**：`BeamSearchWidth == K_STATE` 时理论上应等价于非剪枝；修复单点覆盖和无效前驱检查后，短 DAG 回归中 BS full beam 已恢复为 1.0。
4. **vanilla 不可达保护**：真实或 DAG 稀疏数据若无完整可达路径，vanilla 现在明确报错，不再段错误。
5. **失败重做标记**：经历 redivide repair 的点在图中用空心点显示，避免把重算成功的数据误解为一次通过。

## 6. 建议论文图表组织

推荐把图分成以下几组放入论文：

1. **Figure 1: Simulation Ablation**
   使用 `flash_ablation_multidata_time.png` 和 `bs_ablation_multidata_time.png`，展示非 BS 和 BS 两条优化链。

2. **Figure 2: Parallel Scalability**
   使用 `thread_scaling_multidata_time.png` 和 `real_thread_scaling_time.png`，对比 simulation 与 real 的线程扩展趋势。

3. **Figure 3: Scale Sensitivity**
   使用 `k_sweep_multidata_time.png`、`t_sweep_multidata_time.png` 和 `real_scale_matrix_time.png`，说明 `K/T` 规模变化下的表现。

4. **Figure 4: Beam Width Trade-off**
   使用 `bs_beam_sweep_singledata_time.png`、`bs_beam_sweep_singledata_accuracy.png`，必要时补充 `bs_beam_sweep_multidata_*` 作为多数据平均趋势。

5. **Figure 5: Boundary Warm-up Sensitivity**
   使用 `warmup_sweep_singledata_accuracy.png` 和 `warmup_sweep_multidata_accuracy.png`，说明 warm-up 降低局部初始化误差，但并不提供严格单调保证。

6. **Figure 6: Real Data Validation**
   使用 `real_smoke_*`、`real_thread_scaling_*`、`real_scale_matrix_*`，证明真实数据上能够运行并保持可解释的性能趋势。

## 7. 实验结论写作要点

可以围绕以下结论组织文字：

1. `opt` 版本证明内层数值计算和矩阵布局优化是基础收益来源。
2. `nolock/ws` 版本证明 FLASH 分治任务树的调度方式会显著影响实际性能。
3. `paral` 版本证明并行边界探测能把部分边界求解从串行路径中移出，但依赖窗口质量。
4. `paral-unified` 版本进一步把 boundary 和 segment 放入统一任务池，并用连接检测与 redivide 处理失败情况，提高工程鲁棒性。
5. BS 系列展示 beam width 带来的速度/accuracy 折中；full beam 用于与非 BS 公平比较，narrow beam 用于展示剪枝收益和连接风险。
6. real 数据实验用于证明这些优化不是 simulation 特例，而是能迁移到真实 HMM/Viterbi workload。
