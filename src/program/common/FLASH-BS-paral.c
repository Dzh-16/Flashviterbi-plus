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

// Parameter set
#define FLASH_DATA_MODE_SIMU 0
#define FLASH_DATA_MODE_REAL 1

#ifndef FLASH_DATA_MODE
#define FLASH_DATA_MODE FLASH_DATA_MODE_SIMU
#endif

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

#ifndef BEAM_SEARCH_WIDTH
#define BEAM_SEARCH_WIDTH K_STATE
#endif

const int BeamSearchWidth = BEAM_SEARCH_WIDTH;
const char data_path[] = DATA_PATH_LITERAL;
const char data_suffix[] = DATA_SUFFIX_LITERAL;
// Sliding Window parameters
#ifndef SW_WARM_UP
#define SW_WARM_UP 30
#endif

#ifndef SW_LOOK_AHEAD
#define SW_LOOK_AHEAD 30
#endif

#ifndef ENABLE_STATS
#define ENABLE_STATS 1
#endif

#define CACHE_LINE_SIZE 64

// Work-Stealing Deque 配置 (容量必须是 2 的幂)
#define WS_Q_SIZE 1024
#define WS_Q_MASK (WS_Q_SIZE - 1)

typedef double ElementType;
typedef int Status;
const ElementType ElementTypeNegMin = -DBL_MAX;
#define CONNECT_OK 1
#define CONNECT_FAILED 0

// 1. 实现标准的 Chase-Lev Lock-Free Deque
typedef struct {
    alignas(CACHE_LINE_SIZE) atomic_int top;
    alignas(CACHE_LINE_SIZE) atomic_int bottom;
    atomic_int tasks[WS_Q_SIZE];
    char padding[CACHE_LINE_SIZE]; // 防止不同线程队列产生伪共享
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

const int disdis = (1<<14)-1;
static inline int transQ(int L, int R) { return (L<<14) | R; }
static inline int transL(int q) { return q >> 14; }
static inline int transR(int q) { return q & disdis; }

/// Max heap related ///////////////////////////////////////////////////////////////////////////////////////////////////////////
typedef struct element
{
    ElementType Value;
    int State;
    int T3_State;
} element;

void insert_binary_tree(element *heap, ElementType Value, int State, int T3_State)
{
    (*heap).Value = Value;
    (*heap).State = State;
    (*heap).T3_State = T3_State;
}

void initial_heap_element(element *heap)
{
    (*heap).Value = 0;
    (*heap).State = -1;
    (*heap).T3_State = -1;
}

int Find_T3_State(element **heap, int state)
{
    int total = (*heap)[0].Value; 

    for (int i = 1; i <= total; i++)
    {
        if ((*heap)[i].State == state)
        {
            return (*heap)[i].T3_State; 
        }
    }
    return -1; 
}

void print_heap_element(element **heap)
{
    for (int i = 1; i < BeamSearchWidth + 1; i++)
    {
        printf("heap element is %lf,state is %d,T3 state is %d\n", (*((*heap) + i)).Value, (*((*heap) + i)).State, (*((*heap) + i)).T3_State);
    }
}

void create_min_heap(element **heap)
{
    int total = (**heap).Value;
    int child = 2, parent = 1;
    for (int node = total / 2; node > 0; node--)
    {
        parent = node;
        child = 2 * node;
        element temp = *((*heap) + parent);    
        for (; child <= total; child *= 2)
        {
            if (child + 1 <= total && (*((*heap) + child)).Value > (*((*heap) + child + 1)).Value)      
            {
                child++;
            }
            if (temp.Value <= (*((*heap) + child)).Value)      
            { 
                break;
            }
            *((*heap) + parent) = *((*heap) + child);
            parent = child;
        }
        *((*heap) + parent) = temp;     
    }
}

void replace_min_heap_element(element **heap, ElementType newValue, int newState, int newT3_State)
{
    (*heap)[1].Value = newValue;
    (*heap)[1].State = newState;
    (*heap)[1].T3_State = newT3_State;

    int total = (*heap)[0].Value; 
    int parent = 1;
    int child = 2;

    while (child <= total)
    {
        if (child + 1 <= total && (*heap)[child].Value > (*heap)[child + 1].Value)
        {
            child++;
        }

        if ((*heap)[parent].Value <= (*heap)[child].Value)
        {
            break;
        }

        element temp = (*heap)[parent];
        (*heap)[parent] = (*heap)[child];
        (*heap)[child] = temp;

        parent = child;
        child *= 2;
    }
}

Status generate_state_heap(ElementType probability_i, int i, element **heap_total, int T3_State)
{
    element *num = *heap_total;      
    element *position = *heap_total; 
    position = position + i + 1;     
    if (i < BeamSearchWidth - 1)
    { 
        insert_binary_tree(position, probability_i, i, T3_State);
        (*num).Value++;
        return 0;
    }
    else if (i == BeamSearchWidth - 1)
    { 
        insert_binary_tree(position, probability_i, i, T3_State);
        (*num).Value++;
        create_min_heap(heap_total);
        return 0;
    }
    else
    { 
        if (probability_i > (*heap_total)[1].Value)
        {
            replace_min_heap_element(heap_total, probability_i, i, T3_State);
            return 1;
        }
        else
        {
            return 2;
        }
    }
}
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

// --- Work-Stealing Deque 操作 ---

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
    } else {
        atomic_store_explicit(&q->bottom, b + 1, memory_order_relaxed);
        return -1;
    }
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

void InitElement(VIT *vit, const char *stype, const char *specific_file) {
    char path[512];
    build_path(path, sizeof(path), stype, specific_file);
    FILE *fpRead = fopen(path, "r");
    if (fpRead == NULL) { fprintf(stderr, "[Error] Cannot open file: %s\n", path); exit(1); }
    if (strcmp(stype, "Pi") == 0) {
        for (int i = 0; i < K_STATE; ++i) fscanf(fpRead, "%lf", &(vit->Pi[i]));
    } else if (strcmp(stype, "A") == 0) {
        for (int i = 0; i < K_STATE; ++i)
            for (int j = 0; j < K_STATE; ++j) fscanf(fpRead, "%lf", &(vit->A[j][i]));
    } else if (strcmp(stype, "B") == 0) {
#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
        for (int t = 0; t < T_STATE; ++t)
            for (int s = 0; s < K_STATE; ++s) fscanf(fpRead, "%lf", &(vit->B[t][s]));
#else
        for (int s = 0; s < K_STATE; ++s)
            for (int t = 0; t < T_STATE; ++t) fscanf(fpRead, "%lf", &(vit->B[t][s]));
#endif
    } else if (strcmp(stype, "ob") == 0) {
        for (int i = 0; i < obserRouteLEN; ++i) fscanf(fpRead, "%d", &(vit->Obroute[i]));
    } else {
        fprintf(stderr, "[Error] Unknown matrix type: %s\n", stype); fclose(fpRead); exit(1);
    }
    fclose(fpRead);
}

VIT* create_vit(const char *b_file) {
    VIT* vit = (VIT*)malloc(sizeof(VIT));
    if (vit == NULL) { perror("malloc failed"); exit(1); }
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

#ifdef FLASH_HAS_ATOMIC_Q
    for (int i = 0; i < obserRouteLEN; ++i) atomic_init(&vit->Q[i], 0);
#endif

    for (register int i = 0; i < K_STATE; ++i) vit->Pi[i] = log(vit->Pi[i]);
    for (register int i = 0; i < K_STATE; ++i)
        for (register int j = 0; j < K_STATE; ++j) vit->A[i][j] = log(vit->A[i][j]);
    for (register int i = 0; i < T_STATE; ++i)
        for (register int j = 0; j < K_STATE; ++j) vit->B[i][j] = log(vit->B[i][j]);

    return vit;
}

static inline void delete_vit(VIT *vit)
{
    if(vit != NULL) free(vit);
}

static inline void printAns(VIT *vit)
{
    printf("path: [");
    for(int i = 0; i < obserRouteLEN; ++i)
        printf("%d ",vit->Ans[i]);
    puts("]");
    printf("memory: %d\n",vit->memory_bytes);
}

static int answer_states_valid(void)
{
    for (int i = 0; i < obserRouteLEN; ++i) {
        if (vit->Ans[i] < 0 || vit->Ans[i] >= K_STATE) return 0;
    }
    return 1;
}

static int nvviter_ndivide_checked(int L, int R, int segment_total, int *midpoint,
                                   element H[2][MAX_THREADS][BeamSearchWidth+1])
{
    int split_count = segment_total - 1;
    if (segment_total <= 1 || segment_total > MAX_THREADS) return CONNECT_FAILED;

    int T = vit->Obroute[L];
    for (int i = 0; i < split_count; ++i) {
        if (midpoint[i] < L || midpoint[i] >= R) return CONNECT_FAILED;
        initial_heap_element(H[0][i]);
    }

    if (L == 0) {
        for (int i = 0; i < K_STATE; ++i) {
            ElementType value = vit->Pi[i] + vit->B[T][i];
            for (int b = 0; b < split_count; ++b) {
                element *heap = H[0][b];
                generate_state_heap(value, i, &heap, -1);
            }
        }
    } else {
        int state = vit->Ans[L - 1];
        if (state < 0 || state >= K_STATE) return CONNECT_FAILED;
        for (int i = 0; i < K_STATE; ++i) {
            ElementType value = vit->A[i][state] + vit->B[T][i];
            for (int b = 0; b < split_count; ++b) {
                element *heap = H[0][b];
                generate_state_heap(value, i, &heap, -1);
            }
        }
    }

    int cur = 0;
    for (int j = L + 1, p = -1; j <= R; ++j) {
        T = vit->Obroute[j];
        while (p + 2 < segment_total && j > midpoint[p + 1] + 1) ++p;
        for (int b = 0; b < split_count; ++b) initial_heap_element(H[cur ^ 1][b]);

        for (int i = 0; i < K_STATE; ++i) {
            ElementType score = ElementTypeNegMin;
            int arg = -1;
            ElementType emission = vit->B[T][i];
            for (int k = 0; k < BeamSearchWidth; ++k) {
                int pre_state = H[cur][0][k + 1].State;
                if (pre_state < 0 || pre_state >= K_STATE) continue;
                ElementType candidate = emission + H[cur][0][k + 1].Value + vit->A[i][pre_state];
                if (candidate > score) {
                    arg = k;
                    score = candidate;
                }
            }
            for (int b = 0; b < split_count; ++b) {
                int trace_state = -1;
                if (arg >= 0) {
                    trace_state = (b <= p) ? H[cur][b][arg + 1].T3_State : H[cur][b][arg + 1].State;
                }
                element *heap = H[cur ^ 1][b];
                generate_state_heap(score, i, &heap, trace_state);
            }
        }
        cur ^= 1;
    }

    ElementType score = H[cur][0][1].Value;
    int arg = 0;
    for (int i = 1; i < BeamSearchWidth; ++i) {
        if (H[cur][0][i + 1].Value > score) {
            arg = i;
            score = H[cur][0][i + 1].Value;
        }
    }
    int end_state = H[cur][0][arg + 1].State;
    if (score == ElementTypeNegMin || end_state < 0 || end_state >= K_STATE) return CONNECT_FAILED;
    vit->Ans[R] = end_state;

    for (int b = 0; b < split_count; ++b) {
        int state = H[cur][b][arg + 1].T3_State;
        if (state < 0 || state >= K_STATE) return CONNECT_FAILED;
        vit->Ans[midpoint[b]] = state;
    }
    return CONNECT_OK;
}

void nvviter(int L, int R, int midpoint, element H[2][BeamSearchWidth+1])
{
    int T = vit->Obroute[L];

    initial_heap_element(H[0]);

    if(L == 0)
    {
        element *Hpre = H[0];
        ElementType tmp;
        for(register int i = 0; i < K_STATE; ++i)
        {
            tmp = (vit->Pi[i]) + (vit->B[T][i]);
            generate_state_heap(tmp, i, &Hpre, -1);
        }
    }
    else
    {
        element *Hpre = H[0];
        ElementType tmp;
        register int state = vit->Ans[L-1];
        for(register int i = 0; i < K_STATE; ++i)
        {
            tmp = (vit->A[i][state]) + (vit->B[T][i]);
            generate_state_heap(tmp, i, &Hpre, -1);
        }
    }
    if (L == R)
    {
        if (L == 0 || vit->Ans[L] < 0 || vit->Ans[L] >= K_STATE)
        {
            int total = (int)H[0][0].Value;
            if (total > 0)
            {
                int best = 1;
                for (register int i = 2; i <= total; ++i)
                {
                    if (H[0][i].Value > H[0][best].Value) best = i;
                }
                if (H[0][best].State >= 0 && H[0][best].State < K_STATE)
                    vit->Ans[L] = H[0][best].State;
            }
        }
        return;
    }


    register ElementType score, tmp, ktmp;
    register int arg, cur = 0;
    for(register int j = L+1; j <= R; ++j)
    {
        T = vit->Obroute[j];

        initial_heap_element(H[cur^1]);

        for(register int i = 0; i < K_STATE; ++i)
        {
            score = ElementTypeNegMin; arg = -1; tmp = (vit->B[T][i]);
            for(register int k = 0; k < BeamSearchWidth; ++k)
            {
                int preState = H[cur][k+1].State;
                if (preState < 0 || preState >= K_STATE) continue;
                ktmp = tmp + H[cur][k+1].Value + (vit->A[i][preState]);
                if(ktmp > score)
                    arg = k, score = ktmp;
            }
            int trace_state = -1;
            if (arg >= 0) trace_state = (j > midpoint+1 ? H[cur][arg+1].T3_State : H[cur][arg+1].State);
            element *Hcur = H[cur^1];
            generate_state_heap(score, i, &Hcur, trace_state);
        }

        cur ^= 1;
    }

    if(L == 0 && R == obserRouteLEN-1)
    {
        score = H[cur][1].Value; arg = 0;
        for(register int i = 1; i < BeamSearchWidth; ++i)
        {
            if(H[cur][i+1].Value > score)
                arg = i, score = H[cur][i+1].Value;
        }

        int end_state = H[cur][arg+1].State;
        int mid_state = H[cur][arg+1].T3_State;
        if (score == ElementTypeNegMin || end_state < 0 || end_state >= K_STATE ||
            mid_state < 0 || mid_state >= K_STATE) {
            vit->Ans[R] = -1;
            vit->Ans[midpoint] = -1;
        } else {
            vit->Ans[R] = end_state;
            vit->Ans[midpoint] = mid_state;
        }
    }
    else
    {
        arg = vit->Ans[R];
        element *Hcur = H[cur];
        vit->Ans[midpoint] = Find_T3_State(&Hcur,arg);
    }
}


static int nvviter_checked(int L, int R, int midpoint, element H[2][BeamSearchWidth+1]) {
    if (L > 0) {
        int left_state = vit->Ans[L - 1];
        if (left_state < 0 || left_state >= K_STATE) return CONNECT_FAILED;
    }
    if (!(L == 0 && R == obserRouteLEN - 1)) {
        int right_state = vit->Ans[R];
        if (right_state < 0 || right_state >= K_STATE) return CONNECT_FAILED;
    }

    nvviter(L, R, midpoint, H);
    int mid_state = vit->Ans[midpoint];
    if (mid_state >= 0 && mid_state < K_STATE) return CONNECT_OK;

    return CONNECT_FAILED;
}
// 2. 滑动窗口边界探测线程 (利用代码一原生的 Beam Search / Min-heap 特性)
typedef struct {
    int target_idx;
    int counted;
    int converged;
    int fallback;
    int failed;
    int lookahead_used;
    int answer_state;
} SW_Task;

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
    
    element H[2][BeamSearchWidth+1];
    int T_obs = vit->Obroute[L];
    int cur = 0;

    initial_heap_element(H[0]);

    if (L == 0) {
        element *Hpre = H[0];
        ElementType tmp;
        for (register int i = 0; i < K_STATE; ++i) {
            tmp = (vit->Pi[i]) + (vit->B[T_obs][i]);
            generate_state_heap(tmp, i, &Hpre, -1);
        }
    } else {
        element *Hpre = H[0];
        ElementType tmp;
        for (register int i = 0; i < K_STATE; ++i) {
            tmp = (vit->B[T_obs][i]); // 若非零点起始，则假定均匀分布
            generate_state_heap(tmp, i, &Hpre, -1);
        }
    }

    register ElementType score, tmp, ktmp;
    register int arg_max;
    int current_idx = L + 1;

    while (current_idx < obserRouteLEN) {
        T_obs = vit->Obroute[current_idx];
        initial_heap_element(H[cur^1]);

        for (register int i = 0; i < K_STATE; ++i) {
            score = ElementTypeNegMin; arg_max = -1; tmp = (vit->B[T_obs][i]);
            
            for (register int k = 0; k < BeamSearchWidth; ++k) {
                int preState = H[cur][k+1].State;
                if (preState < 0 || preState >= K_STATE) continue;
                ktmp = tmp + H[cur][k+1].Value + (vit->A[i][preState]);
                if (ktmp > score) {
                    arg_max = k;
                    score = ktmp;
                }
            }

            int pass_T3_State = -1;
            if (arg_max >= 0) {
                pass_T3_State = (current_idx > target + 1) ? H[cur][arg_max+1].T3_State : H[cur][arg_max+1].State;
            }
            element *Hcur = H[cur^1];
            generate_state_heap(score, i, &Hcur, pass_T3_State);
        }

        cur ^= 1;

        // 序列末端没有未来窗口；直接使用完整 Beam 路径的最终 State。
        if (target == obserRouteLEN - 1 && current_idx >= target) {
            score = H[cur][1].Value;
            arg_max = 0;
            for (int i = 1; i < BeamSearchWidth; ++i) {
                if (H[cur][i + 1].Value > score) {
                    arg_max = i;
                    score = H[cur][i + 1].Value;
                }
            }
            int best_state = H[cur][arg_max + 1].State;
            if (score != ElementTypeNegMin && best_state >= 0 && best_state < K_STATE) {
                vit->Ans[target] = best_state;
#if ENABLE_STATS
                task->converged = 1;
                task->lookahead_used = 0;
                task->answer_state = best_state;
#endif
                return NULL;
            }
            task->failed = 1;
#if ENABLE_STATS
            task->lookahead_used = 0;
            task->answer_state = -1;
#endif
            return NULL;
        }

        // 越过 Look-ahead 最小距离后，检查 Beam 内部元素是否收敛于同一 Target
        if (current_idx > target) {
            int converged = 1;
            int total_elements = H[cur][0].Value;
            if (total_elements > 0) {
                int first_traceback = H[cur][1].T3_State;
                for (int i = 2; i <= total_elements; ++i) {
                    if (H[cur][i].T3_State != first_traceback) {
                        converged = 0;
                        break;
                    }
                }
                
                // 完全收敛则提前斩断，写入全局结果并退出
                if (converged && first_traceback >= 0 && first_traceback < K_STATE) {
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
        }
        current_idx++;
    }

    // 不收敛时不再从最佳局部 Beam 路径猜测 boundary。
    // 主线程会使用整段 checked ndivide 统一重算全部 boundary。
    task->failed = 1;
#if ENABLE_STATS
    task->lookahead_used = (current_idx - 1) - target;
    task->answer_state = -1;
#endif
    return NULL;
}

void *worker(void *arg) {
    WorkerContext *ctx = (WorkerContext*)arg;
    int my_id = ctx->thread_id;
    
    element H[2][BeamSearchWidth+1];
    int is_active = 1;
#if ENABLE_STATS
    struct timespec active_start, active_end;
#endif

    while (1) {
        if (atomic_load_explicit(&segment_failure_requested, memory_order_acquire)) return NULL;
        // 先尝试从自己的本地队列底部弹出任务 (无锁，速度极快)
        int task = pop_bottom(&deques[my_id]);
        
        // 自己没活了，去偷别人的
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
                } // 偷到了，马上开工
            }
        }

        if (task != -1) {
            // 拿到任务了，唤醒自己状态
            if (!is_active) {
                atomic_fetch_add_explicit(&active_threads, 1, memory_order_seq_cst);
                is_active = 1;
            }

            int L = transL(task), R = transR(task);
            int mid = (L + R) >> 1;
#if ENABLE_STATS
            clock_gettime(CLOCK_REALTIME, &active_start);
#endif
            int status = nvviter_checked(L, R, mid, H);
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

            // 拆分出的新任务放到自己的本地队列
            push_bottom(&deques[my_id], transQ(L, mid));
            if (R > mid + 1) {
                push_bottom(&deques[my_id], transQ(mid + 1, R));
            }
        } else {
            // 本地没活，且偷不到，宣布自己陷入沉睡
            if (is_active) {
                atomic_fetch_sub_explicit(&active_threads, 1, memory_order_seq_cst);
                is_active = 0;
            }
            
            // 分布式终止检测：如果所有人都在沉睡，说明任务已被彻底消化完毕
            if (atomic_load_explicit(&active_threads, memory_order_seq_cst) == 0) {
                break;
            }

#if ENABLE_STATS
            scheduler_stats[my_id].idle_loops++;
#endif
            // 轻量级流水线暂停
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
        
        // 1. 均匀划分断点，保证负载均衡
        int gap_length = (obserRouteLEN - 1) / N;
        int gap_extra = (obserRouteLEN - 1) % N;
        midpoint[0] = gap_length;
        if(gap_extra) { --gap_extra; ++midpoint[0]; }
        for(int i = 1; i + 1 < N; ++i) {
            midpoint[i] = midpoint[i-1] + gap_length;
            if(gap_extra) { --gap_extra; ++midpoint[i]; }
        }
        midpoint[N - 1] = obserRouteLEN - 1;

        // 2. 并行派发 N 个线程进行滑动窗口计算，破译锚点
        pthread_t sw_threads[N];
        SW_Task sw_tasks[N];
        for(int i = 0; i < N; ++i) {
            sw_tasks[i].target_idx = midpoint[i];
            pthread_create(&sw_threads[i], NULL, sw_worker, &sw_tasks[i]);
        }
        
        // 主线程等待所有滑动窗口线程完成边界破译
        for(int i = 0; i < N; ++i) {
            pthread_join(sw_threads[i], NULL);
        }

        int boundary_redivide = 0;
        for (int i = 0; i < N; ++i) {
            if (sw_tasks[i].failed) {
                boundary_redivide = 1;
                break;
            }
        }
        if (boundary_redivide) {
            element H[2][MAX_THREADS][BeamSearchWidth+1];
            if (nvviter_ndivide_checked(0, obserRouteLEN - 1, N, midpoint, H) != CONNECT_OK) {
                fprintf(stderr, "[Error] BS re-divide recovery failed; input data or model contains an unreachable state transition under the beam.\n");
                exit(1);
            }
#if ENABLE_STATS
            for (int i = 0; i < N; ++i) {
                sw_tasks[i].answer_state = vit->Ans[midpoint[i]];
            }
#endif
        }

        clock_gettime(CLOCK_REALTIME, &time4);
        double first_stage_time = (time4.tv_sec - time3.tv_sec) + (time4.tv_nsec - time3.tv_nsec)*1e-9;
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

    // 启动多线程
#if ENABLE_STATS
    struct timespec task_time_start, task_time_end;
    clock_gettime(CLOCK_REALTIME, &task_time_start);
#endif
    run_segment_workers();
    if (atomic_load_explicit(&segment_failure_requested, memory_order_acquire)) {
        if (!has_segment_boundaries) {
            fprintf(stderr, "[Error] BS whole-range segment connection failed under the beam.\n");
            exit(1);
        }
        element repair_H[2][MAX_THREADS][BeamSearchWidth + 1];
        if (nvviter_ndivide_checked(0, obserRouteLEN - 1, N, midpoint, repair_H) != CONNECT_OK) {
            fprintf(stderr, "[Error] BS segment recovery re-divide failed under the beam.\n");
            exit(1);
        }
        reset_segment_runtime();
        enqueue_segment_roots(N, midpoint, 1);
        run_segment_workers();
        if (atomic_load_explicit(&segment_failure_requested, memory_order_acquire)) {
            fprintf(stderr, "[Error] BS segment connection failed after re-divide.\n");
            exit(1);
        }
    }
    if (!answer_states_valid()) {
        fprintf(stderr, "[Error] BS segment connection failed after boundary resolution; input data or model contains an unreachable state transition under the beam.\n");
        exit(1);
    }
#if ENABLE_STATS
    clock_gettime(CLOCK_REALTIME, &task_time_end);
    print_scheduler_stats(elapsed_seconds(task_time_start, task_time_end));
#endif
}

long long predict_memory() {
    long long predicted = 0;

    // 1. 堆内存：VIT 结构体内部各字段详细拆解
    long long vit_size = 0;
    vit_size += (long long)K_STATE * sizeof(ElementType);               // Pi 数组
    vit_size += (long long)K_STATE * K_STATE * sizeof(ElementType);     // A 二维数组
    vit_size += (long long)T_STATE * K_STATE * sizeof(ElementType);     // B 二维数组
    vit_size += (long long)obserRouteLEN * sizeof(int);                 // Obroute 数组
    vit_size += (long long)obserRouteLEN * sizeof(int);                 // Ans 数组
    vit_size += sizeof(int);                                            // memory_bytes 变量
    vit_size = (vit_size + 7) & ~7;                                     // 8字节对齐
    predicted += vit_size;

    // 2. 全局/BSS段：Lock-free 数据结构与线程池控制块
    long long global_size = 0;
    
    // 2.1 deques 数组 (每个 WSDeque 受到 alignas(64) 严格对齐)
    long long single_deque_size = 0;
    single_deque_size += CACHE_LINE_SIZE;                               // top (alignas 64)
    single_deque_size += CACHE_LINE_SIZE;                               // bottom (alignas 64)
    single_deque_size += (long long)WS_Q_SIZE * sizeof(atomic_int);     // tasks 数组
    single_deque_size += CACHE_LINE_SIZE;                               // 尾部防伪共享的 padding
    // 整体按缓存行大小对齐 (向上取整)
    single_deque_size = (single_deque_size + CACHE_LINE_SIZE - 1) & ~(CACHE_LINE_SIZE - 1); 
    global_size += single_deque_size * MAX_THREADS;

    // 2.2 workers 数组 (WorkerContext 结构体)
    long long worker_ctx_size = 0;
    worker_ctx_size += sizeof(pthread_t);                               // thread
    worker_ctx_size += sizeof(int);                                     // thread_id
    worker_ctx_size = (worker_ctx_size + 7) & ~7;                       // 8字节对齐
    global_size += worker_ctx_size * MAX_THREADS;

    // 2.3 active_threads 全局原子变量 (alignas 64)
    global_size += CACHE_LINE_SIZE; 
    predicted += global_size;

    // 3. 主线程栈内存：calc() 函数中的 VLA (变长数组) 开销
    long long main_stack = 0;
    if (MAX_THREADS > 2 && obserRouteLEN >= (MAX_THREADS << 1)) {
        main_stack += MAX_THREADS * sizeof(int);                        // midpoint[N]
        main_stack += MAX_THREADS * sizeof(pthread_t);                  // sw_threads[N]
        main_stack += MAX_THREADS * sizeof(int);                    // sw_tasks[N]
    }
    predicted += main_stack;

    // 4. 子线程栈内存：worker 与 sw_worker 线程的局部核心变量
    // 当前代码使用的是带有 BeamSearch 剪枝的最小堆，核心结构是 element H[2][BeamSearchWidth+1]
    // 结构体 element 包含一个 ElementType (8字节) 和两个 int (4字节 + 4字节) -> 总计 16字节
    long long single_thread_arrays = 2 * (BeamSearchWidth + 1) * sizeof(element);
    
    // 考虑到 sw_worker (滑动窗口) 和 worker (窃取引擎) 先后创建
    // 尽管时间上错开，但物理内存(RSS)由于缺页中断被分配后，通常不会立刻归还操作系统。
    // 因此这里计算 MAX_THREADS * 2 的量来估算实际 RSS 的峰值水位线。
    long long thread_stacks = (MAX_THREADS * 2) * single_thread_arrays;
    predicted += thread_stacks;

    // 5. OS 及库函数基础环境开销估算 (libc, libpthread 等)
    // pthread 即使不完全提交默认栈(通常 8MB)，在缺页中断发生时也会占用若干页表的物理内存
    long long os_overhead = 2500 * 1024; // 约 2.5 MB (经验固定值)
    predicted += os_overhead;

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
    
    printf("time: %lf \n", (time2.tv_sec - time1.tv_sec) + (time2.tv_nsec - time1.tv_nsec)*1e-9);
    vit->memory_bytes = predict_memory();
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