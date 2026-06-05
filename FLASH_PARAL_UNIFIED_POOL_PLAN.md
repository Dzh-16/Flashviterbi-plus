# FLASH-paral 统一线程池改进方案

## 1. 改进目标

当前 `src/program/common/FLASH-paral.c` 采用两阶段执行：

1. `calc()` 中先创建一批 `sw_threads`，每个 `sw_worker` 负责预解码一个边界中点。
2. 所有 `sw_worker` join 完成后，再创建 `workers`，执行区间分治任务。

这个设计简单，但有两个问题：

1. 边界预解码阶段和区间分治阶段被硬切开，线程资源不能复用。
2. 某些边界先完成后，理论上可以立刻触发相邻区间的 work 任务，但当前必须等待所有边界都完成。

改进目标是：

1. 将 `sw_worker` 和 `worker` 合并为一个统一线程池。
2. 统一线程池同时处理边界任务和区间 work 任务。
3. 一个边界任务完成后，如果它的相邻边界也已完成，就立刻把两者之间的 work 任务加入队列。
4. worker 不仅计算区间，还要检查两个已确定中点之间是否存在可连接路径；如果连接失败，需要触发修复策略。

建议新增文件：

- `src/program/common/FLASH-paral-unified.c`

先保留现有 `FLASH-paral.c` 作为稳定基线，避免直接破坏当前可运行版本。

## 2. 当前代码结构

当前 `FLASH-paral.c` 中有三类核心逻辑：

| 模块 | 当前作用 |
|---|---|
| `sw_worker()` | 对某个 `target_idx` 做局部窗口预解码，尝试确定边界状态 `Ans[target]` |
| `worker()` | 从 work-stealing 队列中取区间 `[L, R]`，调用 `nvviter(L, R, mid, ...)` 继续分治 |
| `calc()` | 先启动所有 `sw_worker`，等待边界全部完成，再把初始 work 任务加入队列并启动 `worker` |

当前流程可以表示为：

```text
生成 midpoint[]
    |
    v
并行运行 sw_worker(midpoint[i])
    |
    v
等待所有 sw_worker 完成
    |
    v
根据 midpoint[] 初始化 work 任务
    |
    v
启动 worker 线程池做区间分治
```

改进后的流程应该变成：

```text
生成 midpoint[]
    |
    v
把所有 boundary task 放入统一任务队列
    |
    v
统一 worker pool 同时处理任务
    |
    v
boundary task 完成后动态触发相邻 work task
    |
    v
work task 在执行区间计算时同步完成连接检查，并继续递归拆分
```

## 3. 统一任务模型

建议把原来单一的 `int task = transQ(L, R)` 改为结构化任务。

```c
typedef enum {
    TASK_BOUNDARY,
    TASK_WORK
} TaskType;

typedef struct {
    TaskType type;
    int left_idx;
    int right_idx;
    int L;
    int R;
    int target_idx;
} Task;
```

含义如下：

| 任务类型 | 含义 |
|---|---|
| `TASK_BOUNDARY` | 原 `sw_worker` 任务，负责确定一个中点边界 |
| `TASK_WORK` | 原 `worker` 任务，负责计算 `[L, R]` 区间内的 midpoint，并同步检查两个端点是否可连接 |

如果想尽量少改当前 Chase-Lev 队列，也可以先用 `int` 编码：

```text
高 2 bit 存 TaskType
剩余 bit 存 task id
```

但第一版更建议直接使用 `Task` 数组加 task id：

```c
Task task_pool[MAX_TASKS];
atomic_int task_pool_size;
```

队列中只存 `task_id`，这样不会被当前 `transQ(L, R)` 的 14-bit 编码限制住。

## 4. 边界状态表

需要维护每个边界中点的状态。

```c
typedef enum {
    BOUNDARY_INIT,
    BOUNDARY_RUNNING,
    BOUNDARY_READY,
    BOUNDARY_FAILED
} BoundaryStatus;

typedef struct {
    int target_idx;
    int state;
    int lookahead_used;
    BoundaryStatus status;
} BoundaryInfo;

BoundaryInfo boundaries[MAX_THREADS];
```

其中 `boundaries[i].target_idx = midpoint[i]`。

注意：最后一个边界通常是 `obserRouteLEN - 1`，它也应该作为一个特殊边界存在，因为最后一个 work 区间需要右端状态。

## 5. 统一线程池工作流程

统一线程池中的每个 worker 做同一件事：

```text
while 还有任务:
    task = pop_or_steal()

    if task.type == TASK_BOUNDARY:
        run_boundary_task(task)

    if task.type == TASK_WORK:
        run_work_task(task)
```

`TASK_CONNECT` 不单独入队，而是在 `TASK_WORK` 执行 `nvviter()` 时同步完成检查。这样可以复用同一次 DP 计算，不需要额外跑一遍连接验证。

### 5.1 `TASK_BOUNDARY`

`TASK_BOUNDARY` 对应当前 `sw_worker()`。

当前 `sw_worker()` 是固定窗口：

```text
L = target - SW_WARM_UP
R = target + SW_LOOK_AHEAD
```

第一版改进仍可保留这个形式，但停止条件建议改成：

```text
只要某一次右扩展后，所有状态回溯到 target 的状态完全一致，就确定该边界。
```

也就是：

```text
current_idx 从 target 往右推进
每推进一步，检查 T2[cur][0..K_STATE-1]
如果全部相同：
    Ans[target] = first_traceback
    boundary.status = READY
    boundary.state = first_traceback
    结束该 boundary task
```

如果一直推进到 `target + SW_LOOK_AHEAD` 仍没有完全一致：

```text
boundary.status = FAILED
或者使用当前 fallback 逻辑写入一个近似边界，并标记 fallback
```

更稳的第一版可以采用：

```text
完全一致 -> READY
不一致 -> FAILED，不直接生成相邻 work task
```

这样 correctness 风险更低。

### 5.2 边界完成后的动态触发

当 `boundary[i]` 完成后，检查相邻边界：

```text
如果 boundary[i - 1] 已 READY:
    可以生成区间 [boundary[i - 1] + 1, boundary[i]]

如果 boundary[i + 1] 已 READY:
    可以生成区间 [boundary[i] + 1, boundary[i + 1]]
```

因此需要一个 segment 状态表，避免同一个区间被重复入队。

```c
typedef enum {
    SEGMENT_INIT,
    SEGMENT_ENQUEUED,
    SEGMENT_DONE,
    SEGMENT_FAILED
} SegmentStatus;

typedef struct {
    int L;
    int R;
    int left_boundary_idx;
    int right_boundary_idx;
    SegmentStatus status;
} SegmentInfo;
```

对于 `M` 个边界，区间可以定义为：

```text
segment[0]     = [0, boundary[0]]
segment[i]     = [boundary[i - 1] + 1, boundary[i]]
segment[M - 1] = [boundary[M - 2] + 1, boundary[M - 1]]
```

触发规则：

```text
segment[0]:
    boundary[0] READY 后即可入队

segment[i], i > 0:
    boundary[i - 1] 和 boundary[i] 都 READY 后即可入队
```

这正对应你的第 3 点：

> 两个相邻的原 sw_worker 任务完成后，以这两个中点为两端的 work 任务就可以被加入队列。

## 6. `TASK_WORK` 的区间计算

`TASK_WORK` 对应当前 `worker()` 中的逻辑：

```c
int L = transL(task), R = transR(task);
int mid = (L + R) >> 1;
nvviter(L, R, mid, T1, T2);
```

在新版本中，`TASK_WORK` 的前置条件是：

```text
如果 L == 0:
    左侧使用 Pi
否则:
    Ans[L - 1] 必须已知

Ans[R] 必须已知
```

所以区间 `[boundary[i - 1] + 1, boundary[i]]` 能够被计算，是因为：

```text
Ans[boundary[i - 1]] 已知
Ans[boundary[i]] 已知
```

调用 `nvviter()` 后，得到区间内部 midpoint：

```text
mid = (L + R) / 2
Ans[mid] 被写入
```

之后继续拆分：

```text
[L, mid]
[mid + 1, R]
```

但拆分前也要保证端点可用：

```text
[L, mid]      右端 Ans[mid] 已知
[mid+1, R]    左端 Ans[mid] 已知，右端 Ans[R] 已知
```

因此 `TASK_WORK` 仍然可以沿用当前 FLASH 分治逻辑。

## 7. 在 `TASK_WORK` 内合并连接检查

你的第 4 点是关键：

> 原 worker 现在还负责连接这两个中点的窗口，发现没有连接的路径要采取措施。

对于 non-BS `FLASH-paral`，只要转移概率不是 `-inf`，理论上任意两个状态之间都存在一条 DP 路径。但工程上仍然需要检查：

1. 是否出现 `arg_max == -1`。
2. 是否出现 `T1[cur][state] == ElementTypeNegMin`。
3. `Ans[L - 1]` 和 `Ans[R]` 是否已经准备好。
4. 回溯链是否落在合法状态范围 `[0, K_STATE)`。

因此不建议再单独设计 `TASK_CONNECT`。更好的做法是：在 `TASK_WORK` 内部调用 `nvviter()` 时同时检查连接是否成功。

连接检查可以定义为：

```text
给定左边界状态 s_left = Ans[L - 1]
给定右边界状态 s_right = Ans[R]
在 [L, R] 上跑一次受右端约束的 DP
如果能从 s_left 回溯到 s_right:
    连接成功
否则:
    连接失败
```

当前 `nvviter()` 其实已经隐含做了这件事：

```c
arg = vit->Ans[R];
vit->Ans[midpoint] = T2[cur][arg];
```

但它没有显式检查 `arg` 对应路径是否有效。需要新增：

```c
if (arg < 0 || arg >= K_STATE || T1[cur][arg] == ElementTypeNegMin) {
    return CONNECT_FAILED;
}
```

建议把 `nvviter()` 改成返回状态：

```c
typedef enum {
    CONNECT_OK,
    CONNECT_FAILED
} ConnectStatus;

ConnectStatus nvviter_checked(...);
```

这样 `run_work_task()` 可以写成：

```c
ConnectStatus status = nvviter_checked(L, R, mid, T1, T2);

if (status == CONNECT_OK) {
    enqueue_child_segments(L, mid, R);
} else {
    repair_or_fallback(L, R);
}
```

这里的关键点是：`nvviter_checked()` 仍然只做一次原本就必须做的 DP。连接检查只是在 DP 结束后检查 `vit->Ans[R]` 对应的分数和回溯是否合法。

因此它几乎不增加运行时间：

1. `T1` 和 `T2` 本来就已经算出来。
2. `arg = vit->Ans[R]` 本来就要读取。
3. 额外操作只是几个条件判断，例如 `arg` 是否越界、`T1[cur][arg]` 是否为负无穷、`T2[cur][arg]` 是否合法。
4. 不需要额外启动任务，也不需要重复跑一遍 `[L, R]`。

所以更准确的设计是：

```text
TASK_WORK = 区间计算 + 连接检查 + 子任务释放
```

而不是：

```text
TASK_CONNECT -> TASK_WORK
```

## 8. 连接失败处理策略

连接失败时不要直接接受当前窗口写出的不一致答案，而是触发修复策略。当前 `FLASH-paral-unified.c` 采用 8.2 和 8.3，不实现 8.1 的局部重解边界。这样做的原因是局部重解边界会重新引入额外 boundary task 和 look-ahead 参数，容易让统一线程池第一版变复杂；合并区间和顺序 fallback 更容易保证语义清楚。

### 8.1 局部重解边界

当前版本暂不实现。也就是说，连接失败后不会重新计算 `boundary[i - 1]` 或 `boundary[i]`，也不会引入 `SW_REPAIR_LOOK_AHEAD`。这一策略可以留作后续 adaptive 版本的扩展点。

### 8.2 合并区间重算

线程池运行期间，`TASK_WORK` 如果发现顶层 segment 连接失败，会将该 segment 标记为 `SEGMENT_FAILED` 并停止继续递归拆分。等所有 worker 结束后，主线程串行扫描失败 segment，并优先合并相邻区间重算。

```text
原本:
[b_{i-1}+1, b_i]
[b_i+1, b_{i+1}]

合并:
[b_{i-1}+1, b_{i+1}]
```

合并重算使用 `sequential_flash_fill_checked()`，仍然检查合并后大区间的左右端点是否可连接。这样牺牲一小段局部并行度，但避免在 worker 仍并发写 `Ans[]` 时直接重算相邻区间。

### 8.3 fallback 到顺序 FLASH

如果合并区间仍失败，或者某个非顶层子区间发现端点非法，则触发最终 fallback。当前实现选择对整个序列执行一次顺序 FLASH-style 分治填充：

```text
sequential_flash_fill_best_effort(0, obserRouteLEN - 1)
```

这一层不应该频繁发生，但需要存在，方便论文中说明算法安全性。实验中可以通过 `repair_tasks`、`merged_segments` 和 `fallback_full_runs` 判断失败是否真的出现，以及最终 fallback 是否只是极少数保护路径。

## 9. 统一线程池下的终止检测

当前 `worker()` 使用：

```c
active_threads == 0
```

判断所有任务结束。

统一线程池中任务会动态生成，因此仅靠 `active_threads` 容易出现竞态：

```text
一个线程刚准备生成新任务
另一个线程看到 active_threads == 0
提前退出
```

建议新增全局任务计数：

```c
atomic_int outstanding_tasks;
```

规则：

```text
enqueue_task():
    atomic_fetch_add(&outstanding_tasks, 1)
    push task into queue

finish_task():
    atomic_fetch_sub(&outstanding_tasks, 1)

worker exit:
    当 outstanding_tasks == 0 且所有队列都空时退出
```

第一版为了降低并发 bug，甚至可以先使用 mutex + condition variable 的全局任务队列：

```c
pthread_mutex_t queue_lock;
pthread_cond_t queue_cond;
```

等逻辑验证通过后，再替换回 Chase-Lev work-stealing 队列。

建议路线：

```text
第一版: 全局队列 + mutex + cond，保证正确
第二版: per-thread deque + work stealing，追求性能
```

## 10. 推荐实现步骤

### Step 1：复制新文件

从当前稳定版本复制：

```text
src/program/common/FLASH-paral.c
```

到：

```text
src/program/common/FLASH-paral-unified.c
```

并在 `flash_runner.py` 中加入：

```python
'FLASH-paral-unified': 'FLASH-paral-unified.c'
```

先让它能编译、能跑，输出与 `FLASH-paral` 一致。

### Step 2：抽象任务类型

新增：

```c
TaskType
Task
BoundaryInfo
SegmentInfo
```

暂时仍然可以只创建 `TASK_WORK`，确认新任务框架可跑。

### Step 3：把 `sw_worker()` 改成 `run_boundary_task()`

将原函数：

```c
void* sw_worker(void* arg)
```

改成普通函数：

```c
void run_boundary_task(Task *task)
```

不再创建单独 `pthread_t sw_threads[]`。

### Step 4：统一 `worker()`

统一 worker 变为：

```c
void *worker(void *arg) {
    while (get_task(&task)) {
        switch (task.type) {
            case TASK_BOUNDARY:
                run_boundary_task(&task);
                maybe_enqueue_segments(task.boundary_idx);
                break;
            case TASK_WORK:
                run_work_task(&task);
                break;
        }
        finish_task();
    }
}
```

### Step 5：实现边界完成触发 work

边界完成后调用：

```c
maybe_enqueue_segments(boundary_idx);
```

逻辑：

```text
检查左侧 segment 是否可入队
检查右侧 segment 是否可入队
使用 atomic compare exchange 保证每个 segment 只入队一次
```

### Step 6：在 `TASK_WORK` 中实现连接检查与 fallback

`run_work_task()` 开头先检查：

```text
左端是否已知
右端是否已知
是否能连接
```

失败后触发：

```text
repair boundary task
或 merge segment task
```

第一版可以先只统计失败并 fallback 到合并区间。

### Step 7：加入统计字段

建议新增：

| 字段 | 含义 |
|---|---|
| `boundary_ready_order` | 边界完成顺序 |
| `segments_enqueued` | 动态触发的 segment 数 |
| `connect_successes` | 连接成功次数 |
| `connect_failures` | 连接失败次数 |
| `repair_tasks` | 触发修复任务次数 |
| `merged_segments` | 合并区间次数 |

这些字段仍然受 `ENABLE_STATS` 控制。

## 11. 正确性讨论

### 11.1 non-BS 的边界完全合流

对于 non-BS，边界任务保留所有 `K_STATE` 状态。

如果某个右扩展位置 `R` 上所有状态回溯到 `target` 都是同一个状态 `s`：

```text
trace_R(j, target) = s, 对所有 j 成立
```

那么继续向右扩展不会改变 `target` 的回溯状态。

原因是后续任意路径都必须经过当前 `R` 的某个状态，而这些状态回到 `target` 都是 `s`。

因此 non-BS 的完全合流是一个强停止条件。

### 11.2 连接失败不应静默接受

即使边界各自看起来稳定，相邻边界之间仍要验证：

```text
Ans[left_boundary]
    是否能通过区间 DP
Ans[right_boundary]
```

如果不能连接，就说明至少一个边界锚点或局部窗口近似不可靠，应修复而不是继续分治。

### 11.3 并行性如何保留

统一线程池不是把算法变串行，而是把依赖变细：

```text
只要某两个相邻边界完成，它们之间的区间就可以开始算。
```

这比当前“所有边界完成后才开始 worker”更有流水线特征。

## 12. 预期收益

| 改进点 | 预期收益 |
|---|---|
| 一个线程池处理所有任务 | 避免创建两批线程，减少调度开销 |
| 边界完成即触发相邻区间 | 边界阶段和 work 阶段流水线重叠 |
| 连接检查 | 避免错误边界静默传播 |
| fallback/repair | 提高鲁棒性，方便论文解释 |
| 统一统计 | 能展示边界任务、work 任务、连接修复之间的关系 |

## 13. 风险与注意点

1. 动态任务生成会让终止检测更复杂，必须使用 `outstanding_tasks` 或条件变量。
2. 不能让两个任务同时写同一个 `Ans[mid]`。
3. 每个 segment 必须只入队一次，否则会重复计算同一区间。
4. 边界失败时不能直接启动相邻 work，否则会把错误锚点传播到后续窗口。
5. 第一版建议优先保证正确，再优化队列性能。

## 14. 最小可行版本

第一版可以只实现以下功能：

```text
1. 单线程池
2. TASK_BOUNDARY + TASK_WORK 两类任务
3. 边界 READY 后动态触发 segment
4. 连接失败只统计并 fallback 到原始整段计算
5. 不实现复杂 repair
```

这样就能先验证统一线程池设计是否正确。

第二版再加入：

```text
1. 更完整的 `TASK_WORK` 内连接失败分类
2. 局部 repair boundary
3. segment merge
4. 更细粒度统计
```

## 15. 推荐论文表述

可以将该版本描述为：

```text
We further replace the two-phase boundary/work execution in FLASH-paral with a unified task pool. Boundary tasks and recursive decoding tasks are scheduled in the same work-stealing runtime. Once two adjacent boundary anchors are resolved, the segment between them is immediately released as a decoding task. This enables pipelined execution between boundary discovery and segment decoding, while explicit connection checks prevent invalid anchors from silently propagating.
```

中文表述：

```text
我们将 FLASH-paral 中原本分离的边界预解码阶段和区间分治阶段合并到统一任务池中。边界任务和递归解码任务由同一组 worker 调度；当两个相邻边界锚点完成后，其间区间立即被释放为可执行任务。该设计使边界发现与区间解码形成流水线并行，同时通过显式连接检查避免无效边界锚点静默传播。
```

## 11. 当前执行状态

截至当前版本，第一版统一线程池原型已经写入新文件：

```text
src/program/common/FLASH-paral-unified.c
```

同时已经在统一 runner 中注册：

```text
src/flash_runner.py
```

新增程序名为：

```text
FLASH-paral-unified
```

当前实现已经完成以下内容：

1. 保留 `FLASH-paral.c` 作为稳定基线，不直接覆盖原始实现。
2. 将原来的 `sw_worker` 边界任务和 `worker` 区间任务合并到同一个统一线程池。
3. 使用 `TASK_BOUNDARY` 处理原边界预解码逻辑。
4. 使用 `TASK_WORK` 处理区间分治逻辑。
5. 去掉独立的 `TASK_CONNECT`，在 `TASK_WORK` 调用 `nvviter_checked()` 时同步完成连接合法性检查。
6. 两个相邻边界都完成后，对应 segment 会立即入队，不再等待所有边界任务全部完成。
7. `nvviter_checked()` 现在返回 `CONNECT_OK` 或 `CONNECT_FAILED`，顶层 segment 连接失败会被记录为 `SEGMENT_FAILED`。
8. 已实现连接失败处理策略：线程池结束后先对失败 segment 做相邻区间合并重算；如果合并仍失败，再 fallback 到整段顺序 FLASH-style 分治填充。
9. 已加入 `boundary_ready_order`，用于观察边界任务的实际完成顺序。
10. 已加入 `segments_enqueued`，用于观察边界完成后动态释放了多少个初始 segment。
11. 已加入 `connect_successes` 和 `connect_failures`，用于观察 `TASK_WORK` 内连接检查是否频繁失败。
12. 已加入 `repair_tasks`、`merged_segments` 和 `fallback_full_runs` 字段；其中 `merged_segments` 记录合并区间重算尝试，`fallback_full_runs` 记录整段顺序 fallback 次数。
13. 已将递归 `TASK_WORK` 改成 work-first 调度：当前 worker 继续处理左子区间，只把右子区间释放给其他线程。
14. 已将递归产生的 `TASK_WORK` 放入每个 worker 的 Chase-Lev deque，边界任务和初始 segment 仍走全局队列，从而降低高频递归任务对全局 mutex 的依赖。
15. 已优化取任务顺序为“本地 deque -> 全局队列 -> 偷取其他 deque”。
16. 已移除统一调度路径中的 `pthread_mutex` 与 `pthread_cond`，全局任务入口改为基于 CAS 的 lock-free Treiber 栈，`outstanding_tasks`、边界状态和 segment 状态均改为原子操作。
17. 已加入无 mutex 的 backoff 优化：偷取前先用原子读判断 victim deque 是否可能非空，避免对空队列做无效 CAS；空闲等待采用轻量 pause-based backoff，默认不启用 `nanosleep`。
18. `idle_loops` 现在记录聚合后的 backoff 事件，而不是每一次原始空闲轮询；聚合粒度由 `UNIFIED_IDLE_STAT_INTERVAL` 控制。
19. 当前默认策略偏向降低无效偷取和空闲统计，同时尽量避免 `nanosleep` 对短任务造成明显延迟；后续完整实验中仍需要对 backoff 参数做 sweep。

已经完成的 smoke 验证：

```bash
python3 src/flash_runner.py --mode simu --programs FLASH-paral-unified --smoke
python3 src/flash_runner.py --mode real --programs FLASH-paral-unified --smoke
```

当前 smoke 结果：

| 模式 | 结果 |
|---|---|
| `simu` | 最新 smoke `accuracy=1.0`，`connect_failures=0` |
| `real` | 最新 smoke `accuracy=1.0`，`connect_failures=0` |

这说明当前原型已经能在小规模测试上正确完成路径填充，不再出现早期版本中大量 `-1` 的问题。同时，新增统计已经能记录边界完成顺序、动态释放 segment 数量和连接检查结果。性能层面，当前版本已经从“所有递归任务走全局队列”推进到“递归任务优先走本地 deque + 必要时 work stealing”的混合调度结构，并进一步去掉了统一任务调度中的 mutex/cond 同步。

## 12. 后续仍需补充的验证

当前只能说明原型在 smoke 上可运行，不能直接作为论文实验结论。后续需要继续补充：

1. 与 `FLASH-paral` 在完整参数集上对比，确认统一线程池没有引入准确率回退。
2. 利用 `boundary_ready_order` 和 `segments_enqueued` 分析“边界完成即可释放相邻区间”的调度收益。
3. 利用 `connect_successes/connect_failures` 和 `repair_tasks` 判断连接检查在 non-BS 场景下是否只是安全检查，还是会频繁触发修复。
4. 在不同 `MAX_THREADS` 下比较 `FLASH-paral` 与 `FLASH-paral-unified` 的任务分布和 `active_time_per_thread`，观察线程池合并是否改善负载均衡。
5. 在较长序列上比较总运行时间，确认本地 deque + work stealing 是否相较原 `FLASH-paral` 稳定收益。
6. 对 `UNIFIED_IDLE_SPIN_ROUNDS` 和 `UNIFIED_IDLE_WAIT_NS` 做小范围 sweep，找到长序列和短序列都较稳的等待策略。
7. 如果连接失败在完整实验中不是 0，重点分析 `merged_segments` 与 `fallback_full_runs`；只有当整段 fallback 频繁出现时，再考虑实现 8.1 的局部边界重解。
8. 对 `UNIFIED_ACTIVE_STEAL_ROUNDS`、`UNIFIED_STEAL_PROBE_INTERVAL`、`UNIFIED_BACKOFF_MAX_PAUSES` 和 `UNIFIED_IDLE_STAT_INTERVAL` 做小范围 sweep，寻找准确率、运行时间和 CPU 空转之间的平衡。
9. 如果短任务仍对空闲等待敏感，再评估是否按 `obserRouteLEN/MAX_THREADS` 自适应选择 backoff 参数。
10. 对全原子版本做更大规模压力测试，确认 lock-free 全局任务栈在高线程数下没有隐藏竞态。

## 13. 当前版本的论文表述位置

这个版本更适合描述为：

```text
我们进一步将边界预解码任务和区间分治任务统一到同一个动态任务池中。
一旦相邻边界状态被确定，对应区间立即被释放为可执行任务，从而避免原两阶段实现中“等待所有边界完成后再进入分治阶段”的同步屏障。
此外，区间任务在执行原本必要的 DP 计算时同步检查端点连接合法性，因此不需要额外的连接验证任务，也基本不增加额外计算开销。
```

需要注意：当前版本仍是第一版工程原型，论文中不能只凭 smoke 结果声称性能提升。必须等完整实验完成后，再决定它作为主贡献、工程优化，还是 ablation 中的调度优化版本。

