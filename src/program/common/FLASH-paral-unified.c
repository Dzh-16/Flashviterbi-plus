#define _POSIX_C_SOURCE 199309L
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>
#include <time.h>
#include <pthread.h>
#include <stdatomic.h>
#include <sched.h>
#include <stdalign.h>
#include <sys/resource.h>

#if defined(__x86_64__) || defined(__i386__)
    #include <immintrin.h>
#endif

#define FLASH_DATA_MODE_SIMU 0
#define FLASH_DATA_MODE_REAL 1

#ifndef FLASH_DATA_MODE
#define FLASH_DATA_MODE FLASH_DATA_MODE_SIMU
#endif

// Parameter set. Runners rewrite these macros before compiling modified copies.
#ifndef K_STATE
#define K_STATE 64
#endif

#ifndef obserRouteLEN
#define obserRouteLEN 512
#endif

#ifndef T_STATE
#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
#define T_STATE obserRouteLEN
#else
#define T_STATE 50
#endif
#endif

#ifndef MAX_THREADS
#define MAX_THREADS 10
#endif

#ifndef SW_WARM_UP
#define SW_WARM_UP 30
#endif

#ifndef SW_LOOK_AHEAD
#define SW_LOOK_AHEAD 30
#endif

#ifndef ENABLE_STATS
#define ENABLE_STATS 1
#endif


#ifndef UNIFIED_ACTIVE_STEAL_ROUNDS
#define UNIFIED_ACTIVE_STEAL_ROUNDS 128
#endif

#ifndef UNIFIED_STEAL_PROBE_INTERVAL
#define UNIFIED_STEAL_PROBE_INTERVAL 16
#endif

#ifndef UNIFIED_IDLE_PAUSE_ROUNDS
#define UNIFIED_IDLE_PAUSE_ROUNDS 8192
#endif

#ifndef UNIFIED_IDLE_YIELD_ROUNDS
#define UNIFIED_IDLE_YIELD_ROUNDS 32768
#endif

#ifndef UNIFIED_BACKOFF_MAX_PAUSES
#define UNIFIED_BACKOFF_MAX_PAUSES 1
#endif

#ifndef UNIFIED_IDLE_STAT_INTERVAL
#define UNIFIED_IDLE_STAT_INTERVAL 64
#endif

#ifndef UNIFIED_BACKOFF_ENABLE_SLEEP
#define UNIFIED_BACKOFF_ENABLE_SLEEP 0
#endif

#ifndef UNIFIED_BACKOFF_MIN_NS
#define UNIFIED_BACKOFF_MIN_NS 1000L
#endif

#ifndef UNIFIED_BACKOFF_MAX_NS
#define UNIFIED_BACKOFF_MAX_NS 50000L
#endif

#ifndef DATA_PATH_LITERAL
#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
#define DATA_PATH_LITERAL "../../input/real/"
#else
#define DATA_PATH_LITERAL "../../input/simu/"
#endif
#endif

#ifndef DATA_SUFFIX_LITERAL
#define DATA_SUFFIX_LITERAL "K64_T512_pA0.253_pB1.000_s26_rand"
#endif

const char data_path[] = DATA_PATH_LITERAL;
const char data_suffix[] = DATA_SUFFIX_LITERAL;

#define CACHE_LINE_SIZE 64
#define WS_Q_SIZE 1024
#define WS_Q_MASK (WS_Q_SIZE - 1)

typedef double ElementType;
const ElementType ElementTypeNegMin = -DBL_MAX;

typedef struct {
    alignas(CACHE_LINE_SIZE) atomic_int top;
    alignas(CACHE_LINE_SIZE) atomic_int bottom;
    atomic_int tasks[WS_Q_SIZE];
    char padding[CACHE_LINE_SIZE];
} WSDeque;

typedef struct {
    ElementType Pi[K_STATE];
    ElementType A[K_STATE][K_STATE];
    ElementType B[T_STATE][K_STATE];
    int Obroute[obserRouteLEN];
    int Ans[obserRouteLEN];
    int memory_bytes;
} VIT;

typedef struct {
    pthread_t thread;
    int thread_id;
} WorkerContext;

typedef struct {
    int target_idx;
    int counted;
    int converged;
    int fallback;
    int lookahead_used;
    int answer_state;
} SW_Task;

typedef enum {
    TASK_BOUNDARY = 1,
    TASK_WORK = 2
} TaskType;

typedef enum {
    BOUNDARY_INIT = 0,
    BOUNDARY_READY = 1,
    BOUNDARY_FAILED = 2
} BoundaryStatus;

typedef enum {
    SEGMENT_INIT = 0,
    SEGMENT_ENQUEUED = 1,
    SEGMENT_DONE = 2,
    SEGMENT_FAILED = 3
} SegmentStatus;

typedef struct {
    TaskType type;
    int boundary_idx;
    int segment_idx;
    int L;
    int R;
} UnifiedTask;

typedef struct {
    UnifiedTask task;
    atomic_int next;
} GlobalTaskNode;

typedef struct {
    int target_idx;
    int state;
    int counted;
    int converged;
    int fallback;
    int lookahead_used;
    atomic_int status;
} BoundaryInfo;

typedef struct {
    int L;
    int R;
    int left_boundary_idx;
    int right_boundary_idx;
    atomic_int status;
} SegmentInfo;

#define UNIFIED_MAX_TASKS ((obserRouteLEN * 4) + (MAX_THREADS * 8) + 64)
#define CONNECT_OK 1
#define CONNECT_FAILED 0

VIT *vit;
WSDeque deques[MAX_THREADS];
WorkerContext workers[MAX_THREADS];
alignas(CACHE_LINE_SIZE) atomic_int active_threads;

GlobalTaskNode global_tasks[UNIFIED_MAX_TASKS];
atomic_int global_task_top;
atomic_int global_task_count;
atomic_int outstanding_tasks;
atomic_int full_fallback_requested;
atomic_int stop_requested;

BoundaryInfo boundaries[MAX_THREADS];
SegmentInfo segments[MAX_THREADS];
int boundary_count = 0;
int segment_count = 0;

#if ENABLE_STATS
typedef struct {
    long long tasks_done;
    long long steal_attempts;
    long long steal_successes;
    long long idle_loops;
    double active_time;
} SchedulerStats;

SchedulerStats scheduler_stats[MAX_THREADS];

typedef struct {
    atomic_int boundary_ready_count;
    int boundary_ready_order[MAX_THREADS];
    atomic_int segments_enqueued;
    atomic_int connect_successes;
    atomic_int connect_failures;
    atomic_int repair_tasks;
    atomic_int merged_segments;
    atomic_int fallback_full_runs;
} UnifiedStats;

UnifiedStats unified_stats;

static inline double elapsed_seconds(struct timespec start, struct timespec end) {
    return (end.tv_sec - start.tv_sec) + (end.tv_nsec - start.tv_nsec) * 1e-9;
}

static void reset_scheduler_stats(void) {
    for (int i = 0; i < MAX_THREADS; ++i) {
        scheduler_stats[i].tasks_done = 0;
        scheduler_stats[i].steal_attempts = 0;
        scheduler_stats[i].steal_successes = 0;
        scheduler_stats[i].idle_loops = 0;
        scheduler_stats[i].active_time = 0.0;
    }
}

static void reset_unified_stats(void) {
    atomic_init(&unified_stats.boundary_ready_count, 0);
    atomic_init(&unified_stats.segments_enqueued, 0);
    atomic_init(&unified_stats.connect_successes, 0);
    atomic_init(&unified_stats.connect_failures, 0);
    atomic_init(&unified_stats.repair_tasks, 0);
    atomic_init(&unified_stats.merged_segments, 0);
    atomic_init(&unified_stats.fallback_full_runs, 0);
    for (int i = 0; i < MAX_THREADS; ++i) unified_stats.boundary_ready_order[i] = -1;
}

static void print_unified_stats(void) {
    int ready_count = atomic_load(&unified_stats.boundary_ready_count);
    if (ready_count > MAX_THREADS) ready_count = MAX_THREADS;
    printf("boundary_ready_order: [");
    for (int i = 0; i < ready_count; ++i) printf("%d ", unified_stats.boundary_ready_order[i]);
    puts("]");
    printf("segments_enqueued: %d\n", atomic_load(&unified_stats.segments_enqueued));
    printf("connect_successes: %d\n", atomic_load(&unified_stats.connect_successes));
    printf("connect_failures: %d\n", atomic_load(&unified_stats.connect_failures));
    printf("repair_tasks: %d\n", atomic_load(&unified_stats.repair_tasks));
    printf("merged_segments: %d\n", atomic_load(&unified_stats.merged_segments));
    printf("fallback_full_runs: %d\n", atomic_load(&unified_stats.fallback_full_runs));
}


static void print_scheduler_stats(double task_stage_time) {
    long long steal_attempts = 0, steal_successes = 0, idle_loops = 0;
    for (int i = 0; i < MAX_THREADS; ++i) {
        steal_attempts += scheduler_stats[i].steal_attempts;
        steal_successes += scheduler_stats[i].steal_successes;
        idle_loops += scheduler_stats[i].idle_loops;
    }

    printf("task_stage_time: %lf\n", task_stage_time);
    printf("tasks_per_thread: [");
    for (int i = 0; i < MAX_THREADS; ++i) printf("%lld ", scheduler_stats[i].tasks_done);
    puts("]");
    printf("steal_attempts: %lld\n", steal_attempts);
    printf("steal_successes: %lld\n", steal_successes);
    printf("idle_loops: %lld\n", idle_loops);
    printf("active_time_per_thread: [");
    for (int i = 0; i < MAX_THREADS; ++i) printf("%lf ", scheduler_stats[i].active_time);
    puts("]");
}
#endif

const int disdis = (1 << 14) - 1;
static inline int transQ(int L, int R) { return (L << 14) | R; }
static inline int transL(int q) { return q >> 14; }
static inline int transR(int q) { return q & disdis; }

static inline void push_bottom(WSDeque *q, int task) {
    int b = atomic_load_explicit(&q->bottom, memory_order_relaxed);
    atomic_store_explicit(&q->tasks[b & WS_Q_MASK], task, memory_order_relaxed);
    atomic_store_explicit(&q->bottom, b + 1, memory_order_release);
}

static inline int pop_bottom(WSDeque *q) {
    int b = atomic_load_explicit(&q->bottom, memory_order_relaxed) - 1;
    atomic_store_explicit(&q->bottom, b, memory_order_relaxed);

    atomic_thread_fence(memory_order_seq_cst);
    int t = atomic_load_explicit(&q->top, memory_order_relaxed);

    if (t <= b) {
        int task = atomic_load_explicit(&q->tasks[b & WS_Q_MASK], memory_order_relaxed);
        if (t == b) {
            if (!atomic_compare_exchange_strong_explicit(&q->top, &t, t + 1, memory_order_seq_cst, memory_order_relaxed)) {
                task = -1;
            }
            atomic_store_explicit(&q->bottom, b + 1, memory_order_relaxed);
        }
        return task;
    }

    atomic_store_explicit(&q->bottom, b + 1, memory_order_relaxed);
    return -1;
}

static inline int steal(WSDeque *q) {
    int t = atomic_load_explicit(&q->top, memory_order_acquire);
    atomic_thread_fence(memory_order_seq_cst);
    int b = atomic_load_explicit(&q->bottom, memory_order_acquire);

    if (t < b) {
        int task = atomic_load_explicit(&q->tasks[t & WS_Q_MASK], memory_order_relaxed);
        if (atomic_compare_exchange_strong_explicit(&q->top, &t, t + 1, memory_order_seq_cst, memory_order_relaxed)) {
            return task;
        }
    }
    return -1;
}

static void build_path(char *buffer, size_t size, const char *stype, const char *specific_file) {
#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
    if (specific_file != NULL) {
        snprintf(buffer, size, "%s%s", data_path, specific_file);
    } else {
        snprintf(buffer, size, "%s%s.txt", data_path, stype);
    }
#else
    (void)specific_file;
    snprintf(buffer, size, "%s%s_%s.txt", data_path, stype, data_suffix);
#endif
}

static void InitElement(VIT *vit, const char *stype, const char *specific_file) {
    char path[512];
    build_path(path, sizeof(path), stype, specific_file);

    FILE *fpRead = fopen(path, "r");
    if (fpRead == NULL) {
        fprintf(stderr, "[Error] Cannot open file: %s\n", path);
        exit(1);
    }

    if (strcmp(stype, "Pi") == 0) {
        for (int i = 0; i < K_STATE; ++i) fscanf(fpRead, "%lf", &(vit->Pi[i]));
    } else if (strcmp(stype, "A") == 0) {
        for (int i = 0; i < K_STATE; ++i)
            for (int j = 0; j < K_STATE; ++j) fscanf(fpRead, "%lf", &(vit->A[j][i]));
    } else if (strcmp(stype, "B") == 0) {
#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
        for (int i = 0; i < T_STATE; ++i)
            for (int j = 0; j < K_STATE; ++j) fscanf(fpRead, "%lf", &(vit->B[i][j]));
#else
        for (int i = 0; i < K_STATE; ++i)
            for (int j = 0; j < T_STATE; ++j) fscanf(fpRead, "%lf", &(vit->B[j][i]));
#endif
    } else if (strcmp(stype, "ob") == 0) {
        for (int i = 0; i < obserRouteLEN; ++i) fscanf(fpRead, "%d", &(vit->Obroute[i]));
    } else {
        fprintf(stderr, "[Error] Unknown matrix type: %s\n", stype);
        fclose(fpRead);
        exit(1);
    }

    fclose(fpRead);
}

static VIT* create_vit(const char *b_file) {
    VIT* vit = (VIT*)malloc(sizeof(VIT));
    if (vit == NULL) {
        perror("malloc failed");
        exit(1);
    }

#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
    InitElement(vit, "Pi", "Pi.txt");
    InitElement(vit, "A", "A.txt");
    InitElement(vit, "B", b_file);
    for (int i = 0; i < obserRouteLEN; ++i) vit->Obroute[i] = i;
#else
    (void)b_file;
    InitElement(vit, "A", NULL);
    InitElement(vit, "B", NULL);
    InitElement(vit, "Pi", NULL);
    InitElement(vit, "ob", NULL);
#endif

    vit->memory_bytes = 0;
    for (register int i = 0; i < K_STATE; ++i) vit->Pi[i] = log(vit->Pi[i]);
    for (register int i = 0; i < K_STATE; ++i)
        for (register int j = 0; j < K_STATE; ++j) vit->A[i][j] = log(vit->A[i][j]);
    for (register int i = 0; i < T_STATE; ++i)
        for (register int j = 0; j < K_STATE; ++j) vit->B[i][j] = log(vit->B[i][j]);

    return vit;
}

static inline void delete_vit(VIT *vit) {
    if (vit) free(vit);
}

static inline void printAns(VIT *vit) {
    printf("path: [");
    for (int i = 0; i < obserRouteLEN; ++i) printf("%d ", vit->Ans[i]);
    puts("]");
    printf("memory: %d\n", vit->memory_bytes);
}

int nvviter_checked(int L, int R, int midpoint, ElementType T1[2][K_STATE], int T2[2][K_STATE]) {
    int T = vit->Obroute[L];
    if (L == 0) {
        for (register int i = 0; i < K_STATE; ++i) T1[0][i] = vit->Pi[i] + vit->B[T][i];
    } else {
        register int state = vit->Ans[L - 1];
        for (register int i = 0; i < K_STATE; ++i) {
            T1[0][i] = vit->A[i][state] + vit->B[T][i];
            T2[0][i] = state;
        }
    }

    register ElementType score, tmp, ktmp;
    register int arg, cur = 0;
    for (register int j = L + 1; j <= R; ++j) {
        T = vit->Obroute[j];
        for (register int i = 0; i < K_STATE; ++i) {
            score = ElementTypeNegMin;
            arg = -1;
            tmp = vit->B[T][i];
            for (register int k = 0; k < K_STATE; ++k) {
                ktmp = tmp + T1[cur][k] + vit->A[i][k];
                if (ktmp > score) arg = k, score = ktmp;
            }
            T1[cur ^ 1][i] = score;
            T2[cur ^ 1][i] = (j > midpoint + 1 ? T2[cur][arg] : arg);
        }
        cur ^= 1;
    }

    int status = CONNECT_OK;
    arg = vit->Ans[R];
    if (L == 0 && R == obserRouteLEN - 1) {
        score = T1[cur][0];
        arg = 0;
        for (register int i = 1; i < K_STATE; ++i) {
            if (T1[cur][i] > score) arg = i, score = T1[cur][i];
        }
        vit->Ans[R] = arg;
    }

    if (arg < 0 || arg >= K_STATE || T1[cur][arg] == ElementTypeNegMin) {
        status = CONNECT_FAILED;
        score = T1[cur][0];
        arg = 0;
        for (register int i = 1; i < K_STATE; ++i) {
            if (T1[cur][i] > score) arg = i, score = T1[cur][i];
        }
    }

    int mid_state = T2[cur][arg];
    if (mid_state < 0 || mid_state >= K_STATE) {
        status = CONNECT_FAILED;
        mid_state = arg;
    }
    vit->Ans[midpoint] = mid_state;
    return status;
}

static int nvviter_ndivide_checked(int L, int R, int N, int *midpoint,
                                   ElementType T1[2][K_STATE],
                                   int trace[2][MAX_THREADS][K_STATE]) {
    if (N <= 0 || N > MAX_THREADS) return CONNECT_FAILED;
    for (int i = 0; i < N; ++i) {
        if (midpoint[i] < L || midpoint[i] > R) return CONNECT_FAILED;
    }

    int T = vit->Obroute[L];
    if (L == 0) {
        for (int i = 0; i < K_STATE; ++i) T1[0][i] = vit->Pi[i] + vit->B[T][i];
    } else {
        int state = vit->Ans[L - 1];
        if (state < 0 || state >= K_STATE) return CONNECT_FAILED;
        for (int i = 0; i < K_STATE; ++i) T1[0][i] = vit->A[i][state] + vit->B[T][i];
    }

    for (int b = 0; b < N; ++b) {
        for (int i = 0; i < K_STATE; ++i) trace[0][b][i] = -1;
    }
    for (int b = 0; b < N && midpoint[b] == L; ++b) {
        for (int i = 0; i < K_STATE; ++i) trace[0][b][i] = i;
    }

    int cur = 0;
    for (int j = L + 1; j <= R; ++j) {
        T = vit->Obroute[j];
        for (int i = 0; i < K_STATE; ++i) {
            ElementType score = ElementTypeNegMin;
            int arg = -1;
            ElementType tmp = vit->B[T][i];
            for (int k = 0; k < K_STATE; ++k) {
                ElementType ktmp = tmp + T1[cur][k] + vit->A[i][k];
                if (ktmp > score) {
                    arg = k;
                    score = ktmp;
                }
            }
            T1[cur ^ 1][i] = score;
            for (int b = 0; b < N; ++b) {
                if (j < midpoint[b]) {
                    trace[cur ^ 1][b][i] = -1;
                } else if (j == midpoint[b]) {
                    trace[cur ^ 1][b][i] = i;
                } else {
                    trace[cur ^ 1][b][i] = (arg >= 0) ? trace[cur][b][arg] : -1;
                }
            }
        }
        cur ^= 1;
    }

    ElementType score = T1[cur][0];
    int arg = 0;
    for (int i = 1; i < K_STATE; ++i) {
        if (T1[cur][i] > score) {
            arg = i;
            score = T1[cur][i];
        }
    }
    if (arg < 0 || arg >= K_STATE || score == ElementTypeNegMin) return CONNECT_FAILED;

    if (R == obserRouteLEN - 1) vit->Ans[R] = arg;
    for (int b = 0; b < N; ++b) {
        int state = (midpoint[b] == R) ? arg : trace[cur][b][arg];
        if (state < 0 || state >= K_STATE) return CONNECT_FAILED;
        vit->Ans[midpoint[b]] = state;
    }
    return CONNECT_OK;
}


static void reset_unified_pool(void) {
    atomic_store_explicit(&global_task_top, -1, memory_order_relaxed);
    atomic_store_explicit(&global_task_count, 0, memory_order_relaxed);
    atomic_store_explicit(&outstanding_tasks, 0, memory_order_relaxed);
    atomic_store_explicit(&full_fallback_requested, 0, memory_order_relaxed);
    atomic_store_explicit(&stop_requested, 0, memory_order_relaxed);
}

static void enqueue_global_task(UnifiedTask task) {
    if (atomic_load_explicit(&stop_requested, memory_order_acquire)) return;
    int idx = atomic_fetch_add_explicit(&global_task_count, 1, memory_order_relaxed);
    if (idx >= UNIFIED_MAX_TASKS) {
        fprintf(stderr, "[Error] Unified task pool overflow. Increase UNIFIED_MAX_TASKS.\n");
        exit(1);
    }

    atomic_fetch_add_explicit(&outstanding_tasks, 1, memory_order_release);
    global_tasks[idx].task = task;
    int old_top;
    do {
        old_top = atomic_load_explicit(&global_task_top, memory_order_acquire);
        atomic_store_explicit(&global_tasks[idx].next, old_top, memory_order_relaxed);
    } while (!atomic_compare_exchange_weak_explicit(
        &global_task_top, &old_top, idx, memory_order_release, memory_order_acquire));
}

static int pop_global_task(UnifiedTask *task) {
    int top;
    int next;
    do {
        top = atomic_load_explicit(&global_task_top, memory_order_acquire);
        if (top < 0) return 0;
        next = atomic_load_explicit(&global_tasks[top].next, memory_order_relaxed);
    } while (!atomic_compare_exchange_weak_explicit(
        &global_task_top, &top, next, memory_order_acquire, memory_order_relaxed));

    *task = global_tasks[top].task;
    return 1;
}

static inline void fill_work_task(UnifiedTask *task, int L, int R) {
    memset(task, 0, sizeof(*task));
    task->type = TASK_WORK;
    task->boundary_idx = -1;
    task->segment_idx = -1;
    task->L = L;
    task->R = R;
}

static void enqueue_local_work_task(int owner_id, int L, int R) {
    if (atomic_load_explicit(&stop_requested, memory_order_acquire)) return;
    atomic_fetch_add_explicit(&outstanding_tasks, 1, memory_order_release);
    push_bottom(&deques[owner_id], transQ(L, R));
}

static int take_encoded_work_task(int encoded_task, UnifiedTask *task) {
    if (encoded_task == -1) return 0;
    fill_work_task(task, transL(encoded_task), transR(encoded_task));
    return 1;
}

static inline void unified_cpu_pause(void) {
#if defined(__x86_64__) || defined(__i386__)
    _mm_pause();
#else
    sched_yield();
#endif
}

static inline void unified_idle_backoff(int idle_rounds, long *backoff_ns) {
#if !UNIFIED_BACKOFF_ENABLE_SLEEP
    (void)backoff_ns;
#endif
    if (idle_rounds < UNIFIED_IDLE_PAUSE_ROUNDS) {
        int pause_iters = 1 + idle_rounds / UNIFIED_STEAL_PROBE_INTERVAL;
        if (pause_iters > UNIFIED_BACKOFF_MAX_PAUSES) pause_iters = UNIFIED_BACKOFF_MAX_PAUSES;
        for (int i = 0; i < pause_iters; ++i) unified_cpu_pause();
        return;
    }
    if (idle_rounds < UNIFIED_IDLE_YIELD_ROUNDS) {
        sched_yield();
        return;
    }

#if UNIFIED_BACKOFF_ENABLE_SLEEP
    struct timespec req = {0, *backoff_ns};
    nanosleep(&req, NULL);
    if (*backoff_ns < UNIFIED_BACKOFF_MAX_NS) {
        long next_ns = (*backoff_ns) << 1;
        *backoff_ns = next_ns > UNIFIED_BACKOFF_MAX_NS ? UNIFIED_BACKOFF_MAX_NS : next_ns;
    }
#else
    sched_yield();
#endif
}

static inline int deque_maybe_has_work(WSDeque *q) {
    int t = atomic_load_explicit(&q->top, memory_order_acquire);
    int b = atomic_load_explicit(&q->bottom, memory_order_acquire);
    return t < b;
}

static int try_steal_victim(int my_id, int victim, UnifiedTask *task) {
    if (victim == my_id) return 0;
    if (!deque_maybe_has_work(&deques[victim])) return 0;
#if ENABLE_STATS
    scheduler_stats[my_id].steal_attempts++;
#endif
    int encoded_task = steal(&deques[victim]);
    if (take_encoded_work_task(encoded_task, task)) {
#if ENABLE_STATS
        scheduler_stats[my_id].steal_successes++;
#endif
        return 1;
    }
    return 0;
}

static int try_steal_one(int my_id, int *steal_cursor, UnifiedTask *task) {
    if (MAX_THREADS <= 1) return 0;
    int victim = *steal_cursor;
    for (int tries = 0; tries < MAX_THREADS; ++tries) {
        victim = (victim + 1) % MAX_THREADS;
        if (victim != my_id) break;
    }
    *steal_cursor = victim;
    return try_steal_victim(my_id, victim, task);
}

static int try_steal_all(int my_id, UnifiedTask *task) {
    for (int offset = 1; offset < MAX_THREADS; ++offset) {
        int victim = (my_id + offset) % MAX_THREADS;
        if (try_steal_victim(my_id, victim, task)) return 1;
    }
    return 0;
}

static int get_task(int my_id, UnifiedTask *task) {
    int idle_rounds = 0;
    int steal_cursor = my_id;
    long backoff_ns = UNIFIED_BACKOFF_MIN_NS;

    while (1) {
        if (atomic_load_explicit(&stop_requested, memory_order_acquire)) return 0;
        int encoded_task = pop_bottom(&deques[my_id]);
        if (take_encoded_work_task(encoded_task, task)) return 1;

        if (pop_global_task(task)) return 1;

        if (atomic_load_explicit(&outstanding_tasks, memory_order_acquire) == 0) return 0;

        if (try_steal_all(my_id, task)) return 1;

        if (idle_rounds >= UNIFIED_ACTIVE_STEAL_ROUNDS &&
            (idle_rounds % UNIFIED_STEAL_PROBE_INTERVAL) == 0) {
            if (try_steal_one(my_id, &steal_cursor, task)) return 1;
        }

        if (pop_global_task(task)) return 1;
        if (atomic_load_explicit(&stop_requested, memory_order_acquire)) return 0;
        if (atomic_load_explicit(&outstanding_tasks, memory_order_acquire) == 0) return 0;

        idle_rounds++;
#if ENABLE_STATS
        if ((idle_rounds % UNIFIED_IDLE_STAT_INTERVAL) == 0) scheduler_stats[my_id].idle_loops++;
#endif
        unified_idle_backoff(idle_rounds, &backoff_ns);
    }
}

static void finish_task(void) {
    atomic_fetch_sub_explicit(&outstanding_tasks, 1, memory_order_release);
}

static void request_stop_for_redivide(void) {
    atomic_store_explicit(&stop_requested, 1, memory_order_release);
}

static int pool_failure_requested(void) {
    return atomic_load_explicit(&stop_requested, memory_order_acquire) ||
        atomic_load_explicit(&full_fallback_requested, memory_order_acquire);
}

static int boundary_ready_atomic(int idx) {
    return idx < 0 || (idx < boundary_count &&
        atomic_load_explicit(&boundaries[idx].status, memory_order_acquire) == BOUNDARY_READY);
}

static void maybe_enqueue_segment_atomic(int segment_idx) {
    if (segment_idx < 0 || segment_idx >= segment_count) return;
    SegmentInfo *seg = &segments[segment_idx];
    if (!boundary_ready_atomic(seg->left_boundary_idx)) return;
    if (!boundary_ready_atomic(seg->right_boundary_idx)) return;

    int expected = SEGMENT_INIT;
    if (!atomic_compare_exchange_strong_explicit(
        &seg->status, &expected, SEGMENT_ENQUEUED, memory_order_acq_rel, memory_order_acquire)) {
        return;
    }

#if ENABLE_STATS
    atomic_fetch_add(&unified_stats.segments_enqueued, 1);
#endif
    UnifiedTask task = {0};
    task.type = TASK_WORK;
    task.segment_idx = segment_idx;
    task.boundary_idx = -1;
    task.L = seg->L;
    task.R = seg->R;
    enqueue_global_task(task);
}

static void publish_boundary_result(int boundary_idx, int state, int converged, int fallback, int lookahead_used) {
    boundaries[boundary_idx].state = state;
    boundaries[boundary_idx].converged = converged;
    boundaries[boundary_idx].fallback = fallback;
    boundaries[boundary_idx].lookahead_used = lookahead_used;
    atomic_store_explicit(&boundaries[boundary_idx].status, BOUNDARY_READY, memory_order_release);
#if ENABLE_STATS
    int ready_pos = atomic_fetch_add(&unified_stats.boundary_ready_count, 1);
    if (ready_pos >= 0 && ready_pos < MAX_THREADS) {
        unified_stats.boundary_ready_order[ready_pos] = boundaries[boundary_idx].target_idx;
    }
#endif
    maybe_enqueue_segment_atomic(boundary_idx);
    maybe_enqueue_segment_atomic(boundary_idx + 1);
}

static void publish_boundary_failure(int boundary_idx) {
    atomic_store_explicit(&boundaries[boundary_idx].status, BOUNDARY_FAILED, memory_order_release);
    request_stop_for_redivide();
}


void run_work_task(UnifiedTask *task, int my_id, ElementType T1[2][K_STATE], int T2[2][K_STATE]) {
    int L = task->L;
    int R = task->R;
    int segment_idx = task->segment_idx;

    while (R >= L && !atomic_load_explicit(&stop_requested, memory_order_acquire)) {
        if (L > 0) {
            int left_state = vit->Ans[L - 1];
            if (left_state < 0 || left_state >= K_STATE) {
                if (segment_idx >= 0) {
                    atomic_store_explicit(&segments[segment_idx].status, SEGMENT_FAILED, memory_order_release);
                } else {
                    atomic_store_explicit(&full_fallback_requested, 1, memory_order_release);
                }
                request_stop_for_redivide();
#if ENABLE_STATS
                atomic_fetch_add(&unified_stats.connect_failures, 1);
#endif
                return;
            }
        }
        if (!(L == 0 && R == obserRouteLEN - 1)) {
            int right_state = vit->Ans[R];
            if (right_state < 0 || right_state >= K_STATE) {
                if (segment_idx >= 0) {
                    atomic_store_explicit(&segments[segment_idx].status, SEGMENT_FAILED, memory_order_release);
                } else {
                    atomic_store_explicit(&full_fallback_requested, 1, memory_order_release);
                }
                request_stop_for_redivide();
#if ENABLE_STATS
                atomic_fetch_add(&unified_stats.connect_failures, 1);
#endif
                return;
            }
        }

        int mid = (L + R) >> 1;
#if ENABLE_STATS
        struct timespec active_start, active_end;
        clock_gettime(CLOCK_REALTIME, &active_start);
#endif
        int status = nvviter_checked(L, R, mid, T1, T2);
#if ENABLE_STATS
        clock_gettime(CLOCK_REALTIME, &active_end);
        scheduler_stats[my_id].tasks_done++;
        scheduler_stats[my_id].active_time += elapsed_seconds(active_start, active_end);
        if (status == CONNECT_OK) {
            atomic_fetch_add(&unified_stats.connect_successes, 1);
        } else {
            atomic_fetch_add(&unified_stats.connect_failures, 1);
        }
#endif
        if (segment_idx >= 0) {
            atomic_store_explicit(&segments[segment_idx].status, (status == CONNECT_OK) ? SEGMENT_DONE : SEGMENT_FAILED, memory_order_release);
            if (status != CONNECT_OK) {
                request_stop_for_redivide();
                return;
            }
            segment_idx = -1;
        } else if (status != CONNECT_OK) {
            atomic_store_explicit(&full_fallback_requested, 1, memory_order_release);
            request_stop_for_redivide();
            return;
        }
        if (R <= L + 1) return;

        if (R > mid + 1) {
            UnifiedTask right = {0};
            right.type = TASK_WORK;
            right.boundary_idx = -1;
            right.segment_idx = -1;
            right.L = mid + 1;
            right.R = R;
            enqueue_local_work_task(my_id, right.L, right.R);
        }

        // Work-first scheduling: keep the left child local and expose only the right child.
        R = mid;
    }
}

void run_boundary_task(UnifiedTask *task) {
    int boundary_idx = task->boundary_idx;
    int target = boundaries[boundary_idx].target_idx;
    int counted = target < obserRouteLEN - 1;

    int L = target - SW_WARM_UP;
    if (L < 0) L = 0;
    int R = target + SW_LOOK_AHEAD;
    if (R >= obserRouteLEN) R = obserRouteLEN - 1;

    ElementType T1[2][K_STATE];
    int T2[2][K_STATE];

    int T_obs = vit->Obroute[L];
    if (L == 0) {
        for (int i = 0; i < K_STATE; ++i) T1[0][i] = vit->Pi[i] + vit->B[T_obs][i];
    } else {
        for (int i = 0; i < K_STATE; ++i) T1[0][i] = vit->B[T_obs][i];
    }

    int cur = 0;
    int current_idx = L + 1;

    while (current_idx <= R) {
        T_obs = vit->Obroute[current_idx];
        for (int i = 0; i < K_STATE; ++i) {
            ElementType score = ElementTypeNegMin;
            int arg_max = -1;
            ElementType tmp = vit->B[T_obs][i];
            for (int k = 0; k < K_STATE; ++k) {
                ElementType ktmp = tmp + T1[cur][k] + vit->A[i][k];
                if (ktmp > score) {
                    score = ktmp;
                    arg_max = k;
                }
            }
            T1[cur ^ 1][i] = score;
            if (current_idx == target) {
                T2[cur ^ 1][i] = i;
            } else if (current_idx > target) {
                T2[cur ^ 1][i] = T2[cur][arg_max];
            }
        }
        cur ^= 1;

        if (current_idx >= target && target == obserRouteLEN - 1) {
            ElementType max_score = T1[cur][0];
            int best_state = 0;
            for (int i = 1; i < K_STATE; ++i) {
                if (T1[cur][i] > max_score) {
                    max_score = T1[cur][i];
                    best_state = i;
                }
            }
            vit->Ans[target] = best_state;
            publish_boundary_result(boundary_idx, best_state, 1, 0, current_idx - target);
            return;
        }

        if (current_idx > target) {
            int converged = 1;
            int first_traceback = T2[cur][0];
            for (int i = 1; i < K_STATE; ++i) {
                if (T2[cur][i] != first_traceback) {
                    converged = 0;
                    break;
                }
            }
            if (converged) {
                vit->Ans[target] = first_traceback;
                publish_boundary_result(boundary_idx, first_traceback, counted, 0, current_idx - target);
                return;
            }
        }
        current_idx++;
    }

    if (target < obserRouteLEN - 1 && current_idx > target) {
        ElementType max_score = T1[cur][0];
        int best_state = 0;
        for (int i = 1; i < K_STATE; ++i) {
            if (T1[cur][i] > max_score) {
                max_score = T1[cur][i];
                best_state = i;
            }
        }
        int fallback_state = T2[cur][best_state];
        if (fallback_state >= 0 && fallback_state < K_STATE) {
            vit->Ans[target] = fallback_state;
            publish_boundary_result(boundary_idx, fallback_state, 0, counted, (current_idx - 1) - target);
            return;
        }
    }

    publish_boundary_failure(boundary_idx);
}

void *worker(void *arg) {
    WorkerContext *ctx = (WorkerContext*)arg;
    int my_id = ctx->thread_id;
    ElementType T1[2][K_STATE];
    int T2[2][K_STATE];
    UnifiedTask task;

    while (get_task(my_id, &task)) {
        if (task.type == TASK_BOUNDARY) {
            run_boundary_task(&task);
        } else if (task.type == TASK_WORK) {
            run_work_task(&task, my_id, T1, T2);
        }
        finish_task();
    }
    return NULL;
}

void print_boundary_stats(double first_stage_time) {
#if ENABLE_STATS
    int boundary_total = 0, boundary_converged = 0, boundary_fallback = 0;
    int lookahead_sum = 0, max_lookahead_used = 0;
    printf("Fime: %lf \n", first_stage_time);
    printf("first_stage_time: %lf\n", first_stage_time);
    for (int i = 0; i < boundary_count; ++i) {
        if (!boundaries[i].counted) continue;
        boundary_total++;
        boundary_converged += boundaries[i].converged;
        boundary_fallback += boundaries[i].fallback;
        lookahead_sum += boundaries[i].lookahead_used;
        if (boundaries[i].lookahead_used > max_lookahead_used) max_lookahead_used = boundaries[i].lookahead_used;
    }
    double avg_lookahead_used = boundary_total ? (double)lookahead_sum / boundary_total : 0.0;
    printf("boundary_total: %d\n", boundary_total);
    printf("boundary_converged: %d\n", boundary_converged);
    printf("boundary_fallback: %d\n", boundary_fallback);
    printf("avg_lookahead_used: %lf\n", avg_lookahead_used);
    printf("max_lookahead_used: %d\n", max_lookahead_used);
    printf("boundary_targets: [");
    for (int i = 0; i < boundary_count; ++i) if (boundaries[i].counted) printf("%d ", boundaries[i].target_idx);
    puts("]");
    printf("boundary_answers: [");
    for (int i = 0; i < boundary_count; ++i) if (boundaries[i].counted) printf("%d ", boundaries[i].state);
    puts("]");
#else
    (void)first_stage_time;
#endif
}

void init_boundaries_and_segments(int *midpoint, int N) {
    boundary_count = N;
    segment_count = N;
    for (int i = 0; i < boundary_count; ++i) {
        boundaries[i].target_idx = midpoint[i];
        boundaries[i].state = -1;
        boundaries[i].counted = midpoint[i] < obserRouteLEN - 1;
        boundaries[i].converged = 0;
        boundaries[i].fallback = 0;
        boundaries[i].lookahead_used = 0;
        atomic_store_explicit(&boundaries[i].status, BOUNDARY_INIT, memory_order_relaxed);
    }
    for (int i = 0; i < segment_count; ++i) {
        segments[i].left_boundary_idx = i - 1;
        segments[i].right_boundary_idx = i;
        segments[i].L = (i == 0) ? 0 : boundaries[i - 1].target_idx + 1;
        segments[i].R = boundaries[i].target_idx;
        atomic_store_explicit(&segments[i].status, SEGMENT_INIT, memory_order_relaxed);
    }
}

static void reset_deques(void) {
    for (int i = 0; i < MAX_THREADS; i++) {
        atomic_store_explicit(&deques[i].top, 0, memory_order_relaxed);
        atomic_store_explicit(&deques[i].bottom, 0, memory_order_relaxed);
    }
}

static void reset_task_runtime(void) {
    atomic_store_explicit(&global_task_top, -1, memory_order_relaxed);
    atomic_store_explicit(&global_task_count, 0, memory_order_relaxed);
    atomic_store_explicit(&outstanding_tasks, 0, memory_order_relaxed);
    atomic_store_explicit(&full_fallback_requested, 0, memory_order_relaxed);
    atomic_store_explicit(&stop_requested, 0, memory_order_relaxed);
    reset_deques();
}

static void start_and_join_workers(void) {
    for (int i = 0; i < MAX_THREADS; i++) pthread_create(&workers[i].thread, NULL, worker, &workers[i]);
    for (int i = 0; i < MAX_THREADS; i++) pthread_join(workers[i].thread, NULL);
}

static int has_boundary_or_segment_failure(void) {
    if (pool_failure_requested()) return 1;
    for (int i = 0; i < boundary_count; ++i) {
        if (atomic_load_explicit(&boundaries[i].status, memory_order_acquire) == BOUNDARY_FAILED) return 1;
    }
    for (int i = 0; i < segment_count; ++i) {
        if (atomic_load_explicit(&segments[i].status, memory_order_acquire) == SEGMENT_FAILED) return 1;
    }
    return 0;
}

static int sequential_redivide_boundaries(void) {
    if (boundary_count <= 0) return CONNECT_FAILED;

    ElementType T1[2][K_STATE];
    int trace[2][MAX_THREADS][K_STATE];
    int midpoint[MAX_THREADS];
    for (int i = 0; i < boundary_count; ++i) midpoint[i] = boundaries[i].target_idx;

#if ENABLE_STATS
    atomic_fetch_add(&unified_stats.repair_tasks, 1);
    atomic_fetch_add(&unified_stats.fallback_full_runs, 1);
#endif
    int status = nvviter_ndivide_checked(0, obserRouteLEN - 1, boundary_count, midpoint, T1, trace);
    if (status != CONNECT_OK) return CONNECT_FAILED;

    for (int i = 0; i < boundary_count; ++i) {
        int state = vit->Ans[boundaries[i].target_idx];
        if (state < 0 || state >= K_STATE) return CONNECT_FAILED;
        boundaries[i].state = state;
        boundaries[i].converged = 1;
        boundaries[i].fallback = 1;
        boundaries[i].lookahead_used = 0;
        atomic_store_explicit(&boundaries[i].status, BOUNDARY_READY, memory_order_release);
    }
    return CONNECT_OK;
}

static void enqueue_all_segments_after_redivide(void) {
    for (int i = 0; i < segment_count; ++i) {
        atomic_store_explicit(&segments[i].status, SEGMENT_INIT, memory_order_release);
    }
    for (int i = 0; i < segment_count; ++i) {
        maybe_enqueue_segment_atomic(i);
    }
}

static int rerun_segments_after_redivide(void) {
    reset_task_runtime();
    enqueue_all_segments_after_redivide();
    start_and_join_workers();
    return has_boundary_or_segment_failure() ? CONNECT_FAILED : CONNECT_OK;
}


void calc() {
    int N = MAX_THREADS;
    for (int i = 0; i < obserRouteLEN; ++i) vit->Ans[i] = -1;

    atomic_init(&active_threads, MAX_THREADS);
#if ENABLE_STATS
    reset_scheduler_stats();
    reset_unified_stats();
#endif
    reset_unified_pool();
    for (int i = 0; i < MAX_THREADS; i++) {
        atomic_init(&deques[i].top, 0);
        atomic_init(&deques[i].bottom, 0);
        workers[i].thread_id = i;
    }

    int has_unified_boundaries = 0;
    if (N > 2 && obserRouteLEN >= N << 1) {
        int midpoint[N];
        int gap_length = (obserRouteLEN - 1) / N;
        int gap_extra = (obserRouteLEN - 1) % N;
        midpoint[0] = gap_length;
        if (gap_extra) { --gap_extra; ++midpoint[0]; }
        for (int i = 1; i + 1 < N; ++i) {
            midpoint[i] = midpoint[i - 1] + gap_length;
            if (gap_extra) { --gap_extra; ++midpoint[i]; }
        }
        if (midpoint[N - 2] + SW_LOOK_AHEAD < obserRouteLEN - 1) {
            midpoint[N - 1] = obserRouteLEN - 1;
        } else {
            N--;
            midpoint[N - 1] = obserRouteLEN - 1;
        }

        has_unified_boundaries = 1;
        init_boundaries_and_segments(midpoint, N);
        for (int i = 0; i < boundary_count; ++i) {
            UnifiedTask task = {0};
            task.type = TASK_BOUNDARY;
            task.boundary_idx = i;
            task.segment_idx = -1;
            task.L = boundaries[i].target_idx;
            task.R = boundaries[i].target_idx;
            enqueue_global_task(task);
        }
    } else {
        boundary_count = 0;
        segment_count = 0;
        UnifiedTask task = {0};
        task.type = TASK_WORK;
        task.boundary_idx = -1;
        task.segment_idx = -1;
        task.L = 0;
        task.R = obserRouteLEN - 1;
        enqueue_global_task(task);
    }

#if ENABLE_STATS
    struct timespec task_time_start, task_time_end;
    clock_gettime(CLOCK_REALTIME, &task_time_start);
#endif
    start_and_join_workers();

    if (has_unified_boundaries && has_boundary_or_segment_failure()) {
        if (sequential_redivide_boundaries() != CONNECT_OK || rerun_segments_after_redivide() != CONNECT_OK) {
            fprintf(stderr, "[Error] Re-divide recovery failed; input data or model contains an unreachable state transition.\n");
            exit(1);
        }
    } else if (!has_unified_boundaries && has_boundary_or_segment_failure()) {
        fprintf(stderr, "[Error] Sequential whole-range task failed; input data or model contains an unreachable state transition.\n");
        exit(1);
    }

#if ENABLE_STATS
    clock_gettime(CLOCK_REALTIME, &task_time_end);
    double task_stage_time = elapsed_seconds(task_time_start, task_time_end);
    print_boundary_stats(0.0);
    print_scheduler_stats(task_stage_time);
    print_unified_stats();
#endif
}


long long predict_memory() {
    long long predicted = 0;

    long long vit_size = 0;
    vit_size += (long long)K_STATE * sizeof(ElementType);
    vit_size += (long long)K_STATE * K_STATE * sizeof(ElementType);
    vit_size += (long long)T_STATE * K_STATE * sizeof(ElementType);
    vit_size += (long long)obserRouteLEN * sizeof(int);
    vit_size += (long long)obserRouteLEN * sizeof(int);
    vit_size += sizeof(int);
    vit_size = (vit_size + 7) & ~7;
    predicted += vit_size;

    long long single_deque_size = 0;
    single_deque_size += CACHE_LINE_SIZE;
    single_deque_size += CACHE_LINE_SIZE;
    single_deque_size += (long long)WS_Q_SIZE * sizeof(atomic_int);
    single_deque_size += CACHE_LINE_SIZE;
    single_deque_size = (single_deque_size + CACHE_LINE_SIZE - 1) & ~(CACHE_LINE_SIZE - 1);
    predicted += single_deque_size * MAX_THREADS;

    long long worker_ctx_size = 0;
    worker_ctx_size += sizeof(pthread_t);
    worker_ctx_size += sizeof(int);
    worker_ctx_size = (worker_ctx_size + 7) & ~7;
    predicted += worker_ctx_size * MAX_THREADS;
    predicted += CACHE_LINE_SIZE;

    if (MAX_THREADS > 2 && obserRouteLEN >= (MAX_THREADS << 1)) {
        predicted += MAX_THREADS * sizeof(int);
        predicted += MAX_THREADS * sizeof(pthread_t);
        predicted += MAX_THREADS * sizeof(SW_Task);
    }

    long long single_thread_arrays = (2 * K_STATE * sizeof(ElementType)) + (2 * K_STATE * sizeof(int));
    predicted += (MAX_THREADS * 2) * single_thread_arrays;
    predicted += 2500 * 1024;

    return predicted;
}

int main(int argc, char *argv[]) {
    const char *target_file = (argc > 1) ? argv[1] : NULL;
#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
    if (target_file == NULL) target_file = "DR1_MJSW0_SA1_B.txt";
#endif

    vit = create_vit(target_file);
    struct timespec time1 = {0, 0}, time2 = {0, 0};

    clock_gettime(CLOCK_REALTIME, &time1);
    calc();
    clock_gettime(CLOCK_REALTIME, &time2);

    printf("time: %lf \n", (time2.tv_sec - time1.tv_sec) + (time2.tv_nsec - time1.tv_nsec) * 1e-9);
    vit->memory_bytes = (int)predict_memory();
    printAns(vit);

    struct rusage usage;
    if (getrusage(RUSAGE_SELF, &usage) == 0) {
        printf("User CPU time: %ld.%06ld seconds\n", usage.ru_utime.tv_sec, usage.ru_utime.tv_usec);
        printf("System CPU time: %ld.%06ld seconds\n", usage.ru_stime.tv_sec, usage.ru_stime.tv_usec);
        printf("Max RSS memory: %ld KB\n", usage.ru_maxrss);
        printf("Page faults (hard): %ld\n", usage.ru_majflt);
    }

    delete_vit(vit);
    return 0;
}
