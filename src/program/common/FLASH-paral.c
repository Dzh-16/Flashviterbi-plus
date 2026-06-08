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
#define CONNECT_OK 1
#define CONNECT_FAILED 0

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
    int failed;
} SW_Task;

VIT *vit;
WSDeque deques[MAX_THREADS];
WorkerContext workers[MAX_THREADS];
alignas(CACHE_LINE_SIZE) atomic_int active_threads;
atomic_int segment_failure_requested;

#if ENABLE_STATS
typedef struct {
    long long tasks_done;
    long long steal_attempts;
    long long steal_successes;
    long long idle_loops;
    double active_time;
} SchedulerStats;

SchedulerStats scheduler_stats[MAX_THREADS];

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


static int answer_states_valid(void) {
    for (int i = 0; i < obserRouteLEN; ++i) {
        if (vit->Ans[i] < 0 || vit->Ans[i] >= K_STATE) return 0;
    }
    return 1;
}

void nvviter(int L, int R, int midpoint, ElementType T1[2][K_STATE], int T2[2][K_STATE]) {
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
    if (L == R)
    {
        if (L == 0 || vit->Ans[L] < 0 || vit->Ans[L] >= K_STATE)
        {
            ElementType best_score = T1[0][0];
            int best_state = 0;
            for (register int i = 1; i < K_STATE; ++i)
            {
                if (T1[0][i] > best_score)
                    best_state = i, best_score = T1[0][i];
            }
            vit->Ans[L] = best_state;
        }
        return;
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

    arg = vit->Ans[R];
    if (L == 0 && R == obserRouteLEN - 1) {
        score = T1[cur][0];
        arg = 0;
        for (register int i = 1; i < K_STATE; ++i) {
            if (T1[cur][i] > score) arg = i, score = T1[cur][i];
        }
        vit->Ans[R] = arg;
    }
    vit->Ans[midpoint] = T2[cur][arg];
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
    if (L == R) {
        if (vit->Ans[L] >= 0 && vit->Ans[L] < K_STATE) return CONNECT_OK;

        ElementType best_score = T1[0][0];
        int best_state = 0;
        for (register int i = 1; i < K_STATE; ++i) {
            if (T1[0][i] > best_score) best_state = i, best_score = T1[0][i];
        }
        if (best_score == ElementTypeNegMin || best_state < 0 || best_state >= K_STATE) return CONNECT_FAILED;
        vit->Ans[L] = best_state;
        return CONNECT_OK;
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
void *worker(void *arg) {
    WorkerContext *ctx = (WorkerContext*)arg;
    int my_id = ctx->thread_id;

    ElementType T1[2][K_STATE];
    int T2[2][K_STATE];
    int is_active = 1;
#if ENABLE_STATS
    struct timespec active_start, active_end;
#endif

    while (1) {
        if (atomic_load_explicit(&segment_failure_requested, memory_order_acquire)) return NULL;
        int task = pop_bottom(&deques[my_id]);

        if (task == -1) {
            for (int i = 1; i < MAX_THREADS; ++i) {
                int victim = (my_id + i) % MAX_THREADS;
#if ENABLE_STATS
                scheduler_stats[my_id].steal_attempts++;
#endif
                task = steal(&deques[victim]);
                if (task != -1) {
#if ENABLE_STATS
                    scheduler_stats[my_id].steal_successes++;
#endif
                    break;
                }
            }
        }

        if (task != -1) {
            if (!is_active) {
                atomic_fetch_add_explicit(&active_threads, 1, memory_order_seq_cst);
                is_active = 1;
            }

            int L = transL(task), R = transR(task);
            int mid = (L + R) >> 1;
#if ENABLE_STATS
            clock_gettime(CLOCK_REALTIME, &active_start);
#endif
            int status = nvviter_checked(L, R, mid, T1, T2);
#if ENABLE_STATS
            clock_gettime(CLOCK_REALTIME, &active_end);
            scheduler_stats[my_id].tasks_done++;
            scheduler_stats[my_id].active_time += elapsed_seconds(active_start, active_end);
#endif
            if (status != CONNECT_OK) {
                atomic_store_explicit(&segment_failure_requested, 1, memory_order_release);
                return NULL;
            }
            if (atomic_load_explicit(&segment_failure_requested, memory_order_acquire)) return NULL;
            if (R <= L + 1) continue;

            push_bottom(&deques[my_id], transQ(L, mid));
            if (R > mid + 1) push_bottom(&deques[my_id], transQ(mid + 1, R));
        } else {
            if (is_active) {
                atomic_fetch_sub_explicit(&active_threads, 1, memory_order_seq_cst);
                is_active = 0;
            }

            if (atomic_load_explicit(&active_threads, memory_order_seq_cst) == 0) break;

#if ENABLE_STATS
            scheduler_stats[my_id].idle_loops++;
#endif
            #if defined(__x86_64__) || defined(__i386__)
                _mm_pause();
            #elif defined(__aarch64__)
                __asm__ volatile("yield" ::: "memory");
            #else
                sched_yield();
            #endif
        }
    }
    return NULL;
}

void* sw_worker(void* arg) {
    SW_Task* task = (SW_Task*)arg;
    int target = task->target_idx;
    task->failed = 0;
#if ENABLE_STATS
    task->counted = target < obserRouteLEN - 1;
    task->converged = 0;
    task->fallback = 0;
    task->lookahead_used = 0;
    task->answer_state = -1;
#endif

    int L = target - SW_WARM_UP;
    if (L < 0) L = 0;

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

    while (current_idx < obserRouteLEN) {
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

        if (target == obserRouteLEN - 1 && current_idx >= target) {
            ElementType max_score = T1[cur][0];
            int best_state = 0;
            for (int i = 1; i < K_STATE; ++i) {
                if (T1[cur][i] > max_score) {
                    max_score = T1[cur][i];
                    best_state = i;
                }
            }
            if (max_score != ElementTypeNegMin && best_state >= 0 && best_state < K_STATE) {
                vit->Ans[target] = best_state;
#if ENABLE_STATS
                task->answer_state = best_state;
#endif
                return NULL;
            }
            task->failed = 1;
            return NULL;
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
#if ENABLE_STATS
                if (task->counted) {
                    task->converged = 1;
                    task->lookahead_used = current_idx - target;
                    task->answer_state = first_traceback;
                }
#endif
                return NULL;
            }
        }

        current_idx++;
    }

    task->failed = 1;
#if ENABLE_STATS
    if (task->counted) task->lookahead_used = (current_idx - 1) - target;
#endif
    return NULL;
}


static void reset_segment_runtime(void) {
    atomic_store_explicit(&active_threads, MAX_THREADS, memory_order_relaxed);
    atomic_store_explicit(&segment_failure_requested, 0, memory_order_relaxed);
    for (int i = 0; i < MAX_THREADS; ++i) {
        atomic_store_explicit(&deques[i].top, 0, memory_order_relaxed);
        atomic_store_explicit(&deques[i].bottom, 0, memory_order_relaxed);
    }
}

static void enqueue_segment_roots(int N, int *midpoint, int has_boundaries) {
    if (!has_boundaries) {
        push_bottom(&deques[0], transQ(0, obserRouteLEN - 1));
        return;
    }
    push_bottom(&deques[0], transQ(0, midpoint[0]));
    for (int i = 0; i + 2 < N; ++i) {
        push_bottom(&deques[i + 1], transQ(midpoint[i] + 1, midpoint[i + 1]));
    }
    push_bottom(&deques[N - 1], transQ(midpoint[N - 2] + 1, obserRouteLEN - 1));
}

static void run_segment_workers(void) {
    for (int i = 0; i < MAX_THREADS; ++i) pthread_create(&workers[i].thread, NULL, worker, &workers[i]);
    for (int i = 0; i < MAX_THREADS; ++i) pthread_join(workers[i].thread, NULL);
}

void calc() {
    int N = MAX_THREADS;
    int midpoint[MAX_THREADS];
    int has_segment_boundaries = 0;
    for (int i = 0; i < obserRouteLEN; ++i) vit->Ans[i] = -1;

    atomic_init(&active_threads, MAX_THREADS);
#if ENABLE_STATS
    reset_scheduler_stats();
#endif
    for (int i = 0; i < MAX_THREADS; i++) {
        atomic_init(&deques[i].top, 0);
        atomic_init(&deques[i].bottom, 0);
        workers[i].thread_id = i;
    }

    if (N > 2 && obserRouteLEN >= N << 1) {
        has_segment_boundaries = 1;
        struct timespec time3 = {0, 0}, time4 = {0, 0};
        clock_gettime(CLOCK_REALTIME, &time3);

        int gap_length = (obserRouteLEN - 1) / N;
        int gap_extra = (obserRouteLEN - 1) % N;
        midpoint[0] = gap_length;
        if (gap_extra) { --gap_extra; ++midpoint[0]; }
        for (int i = 1; i + 1 < N; ++i) {
            midpoint[i] = midpoint[i - 1] + gap_length;
            if (gap_extra) { --gap_extra; ++midpoint[i]; }
        }

        midpoint[N - 1] = obserRouteLEN - 1;

        pthread_t sw_threads[N];
        SW_Task sw_tasks[N];
        for (int i = 0; i < N; ++i) {
            sw_tasks[i].target_idx = midpoint[i];
            pthread_create(&sw_threads[i], NULL, sw_worker, &sw_tasks[i]);
        }

        for (int i = 0; i < N; ++i) pthread_join(sw_threads[i], NULL);

        int boundary_redivide = 0;
        for (int i = 0; i < N; ++i) {
            if (sw_tasks[i].failed) {
                boundary_redivide = 1;
                break;
            }
        }
        if (boundary_redivide) {
            ElementType redivide_scores[2][K_STATE];
            int redivide_trace[2][MAX_THREADS][K_STATE];
            if (nvviter_ndivide_checked(0, obserRouteLEN - 1, N, midpoint,
                                        redivide_scores, redivide_trace) != CONNECT_OK) {
                fprintf(stderr, "[Error] FLASH-paral boundary re-divide failed; input data or model contains an unreachable path.\n");
                exit(1);
            }
#if ENABLE_STATS
            for (int i = 0; i < N; ++i) sw_tasks[i].answer_state = vit->Ans[midpoint[i]];
#endif
        }

        clock_gettime(CLOCK_REALTIME, &time4);
        double first_stage_time = (time4.tv_sec - time3.tv_sec) + (time4.tv_nsec - time3.tv_nsec) * 1e-9;
        printf("Fime: %lf \n", first_stage_time);
#if ENABLE_STATS
        int boundary_total = 0, boundary_converged = 0, boundary_fallback = 0;
        int lookahead_sum = 0, max_lookahead_used = 0;
        for (int i = 0; i < N; ++i) {
            if (!sw_tasks[i].counted) continue;
            boundary_total++;
            boundary_converged += sw_tasks[i].converged;
            boundary_fallback += sw_tasks[i].fallback;
            lookahead_sum += sw_tasks[i].lookahead_used;
            if (sw_tasks[i].lookahead_used > max_lookahead_used) max_lookahead_used = sw_tasks[i].lookahead_used;
        }
        double avg_lookahead_used = boundary_total ? (double)lookahead_sum / boundary_total : 0.0;
        printf("first_stage_time: %lf\n", first_stage_time);
        printf("boundary_total: %d\n", boundary_total);
        printf("boundary_converged: %d\n", boundary_converged);
        printf("boundary_fallback: %d\n", boundary_fallback);
        printf("repair_tasks: %d\n", boundary_redivide);
        printf("avg_lookahead_used: %lf\n", avg_lookahead_used);
        printf("max_lookahead_used: %d\n", max_lookahead_used);
        printf("boundary_targets: [");
        for (int i = 0; i < N; ++i) if (sw_tasks[i].counted) printf("%d ", sw_tasks[i].target_idx);
        puts("]");
        printf("boundary_answers: [");
        for (int i = 0; i < N; ++i) if (sw_tasks[i].counted) printf("%d ", sw_tasks[i].answer_state);
        puts("]");
#endif

    }

    reset_segment_runtime();
    enqueue_segment_roots(N, midpoint, has_segment_boundaries);

#if ENABLE_STATS
    struct timespec task_time_start, task_time_end;
    clock_gettime(CLOCK_REALTIME, &task_time_start);
#endif
    run_segment_workers();
    if (atomic_load_explicit(&segment_failure_requested, memory_order_acquire)) {
        if (!has_segment_boundaries) {
            fprintf(stderr, "[Error] FLASH-paral whole-range segment connection failed.\n");
            exit(1);
        }
        ElementType repair_scores[2][K_STATE];
        int repair_trace[2][MAX_THREADS][K_STATE];
        if (nvviter_ndivide_checked(0, obserRouteLEN - 1, N, midpoint, repair_scores, repair_trace) != CONNECT_OK) {
            fprintf(stderr, "[Error] FLASH-paral segment recovery re-divide failed.\n");
            exit(1);
        }
        reset_segment_runtime();
        enqueue_segment_roots(N, midpoint, 1);
        run_segment_workers();
        if (atomic_load_explicit(&segment_failure_requested, memory_order_acquire)) {
            fprintf(stderr, "[Error] FLASH-paral segment connection failed after re-divide.\n");
            exit(1);
        }
    }
    if (!answer_states_valid()) {
        fprintf(stderr, "[Error] FLASH-paral segment connection produced an invalid path.\n");
        exit(1);
    }
#if ENABLE_STATS
    clock_gettime(CLOCK_REALTIME, &task_time_end);
    print_scheduler_stats(elapsed_seconds(task_time_start, task_time_end));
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
