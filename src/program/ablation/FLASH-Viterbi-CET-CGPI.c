#define _POSIX_C_SOURCE 199309L

#include<stdio.h>
#include<string.h>
#include<stdlib.h>
#include<math.h>
#include<float.h>
#include<limits.h>
#include<stdint.h>
#include<time.h>
#include<pthread.h>
#include "program/flash_workspace_memory_accounting.h"

#define FLASH_DATA_MODE_SIMU 0
#define FLASH_DATA_MODE_REAL 1

#ifndef FLASH_DATA_MODE
#define FLASH_DATA_MODE FLASH_DATA_MODE_SIMU
#endif

#ifndef K_STATE
#define K_STATE 2048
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
#define MAX_THREADS 30
#endif

#ifndef ENABLE_P2_WINDOW_INIT
#define ENABLE_P2_WINDOW_INIT 0
#endif
#if ENABLE_P2_WINDOW_INIT != 0 && ENABLE_P2_WINDOW_INIT != 1
#error "ENABLE_P2_WINDOW_INIT must be 0 or 1"
#endif

#define A2_USE_WINDOW_INITIALIZATION(n) \
    (((n) > 2 || ((n) == 2 && ENABLE_P2_WINDOW_INIT)) && \
     obserRouteLEN > ((n) << 1))

#ifndef EARLY_WORK_MIN_LEN
#define EARLY_WORK_MIN_LEN 60
#endif
#ifndef EARLY_CHECK_INTERVAL
#define EARLY_CHECK_INTERVAL 4
#endif
#ifndef EARLY_CHECK_START_GAP
#define EARLY_CHECK_START_GAP 12
#endif
#ifndef EARLY_MIN_SAVED_STEPS
#define EARLY_MIN_SAVED_STEPS 4
#endif
#ifndef SW_WARM_UP
#define SW_WARM_UP 30
#endif
#ifndef BOUNDARY_PROBE_MIN
#define BOUNDARY_PROBE_MIN 32
#endif
#ifndef BOUNDARY_PROBE_DMAX_PERCENT
#define BOUNDARY_PROBE_DMAX_PERCENT 200
#endif
#ifndef BOUNDARY_PROBE_CONFIRM_STEPS
#define BOUNDARY_PROBE_CONFIRM_STEPS 1
#endif
#ifndef INTERVAL_MERGE_MAX_SPAN_PERCENT
#define INTERVAL_MERGE_MAX_SPAN_PERCENT 60
#endif
#ifndef LOCAL_RECOVERY_MAX_GLOBAL_COST_PERCENT
#define LOCAL_RECOVERY_MAX_GLOBAL_COST_PERCENT 50
#endif

#ifndef DATA_PATH_LITERAL
#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
#define DATA_PATH_LITERAL "../../input/real/"
#else
#define DATA_PATH_LITERAL "./data/"
#endif
#endif

#ifndef DATA_SUFFIX_LITERAL
#define DATA_SUFFIX_LITERAL "K2048_T512_pA0.253_pB1.000_s26_rand"
#endif
const char data_path[] = DATA_PATH_LITERAL;
const char data_suffix[] = DATA_SUFFIX_LITERAL;

typedef double ElementType;
const ElementType ElementTypeNegMin = -DBL_MAX;

#define ENABLE_MODEL_PRELOG 0
#define ENABLE_ADAPTIVE_A_STORE 1
#define ENABLE_PRELOG_SPARSE 0
#define MODEL_SCORE(value) (value)
#include "program/flash_plus_transition_config.h"

static inline ElementType log_prob(ElementType x)
{
    return x > 0.0 ? log(x) : ElementTypeNegMin;
}

static inline ElementType init_score(ElementType a, ElementType b)
{
    ElementType la = log_prob(a), lb = log_prob(b);
    if(la == ElementTypeNegMin || lb == ElementTypeNegMin)
        return ElementTypeNegMin;
    return la + lb;
}

static __attribute__((always_inline)) inline ElementType
a1_pure_log_prob(ElementType x)
{
    return x > 0.0 ? log(x) : ElementTypeNegMin;
}

static __attribute__((always_inline)) inline ElementType
a1_pure_init_score(ElementType a, ElementType b)
{
    ElementType la = a1_pure_log_prob(a);
    ElementType lb = a1_pure_log_prob(b);
    return (la == ElementTypeNegMin || lb == ElementTypeNegMin)
        ? ElementTypeNegMin : la + lb;
}

typedef struct {
    int L;
    int R;
} INTERVAL;

typedef struct {
    ElementType Pi[K_STATE];
    ElementType (*A)[K_STATE];
    ElementType B[K_STATE][T_STATE];
    int Obroute[obserRouteLEN];

    int Ans[obserRouteLEN];
    uint32_t *a_sparse_offsets;
    uint32_t *a_sparse_key_offsets;
    SparseStateIndex *a_sparse_previous;
    ElementType *a_sparse_values;
    uint64_t *a_sparse_bitmap;
    SparseRankIndex *a_sparse_bitmap_rank;
    unsigned char *a_sparse_column_kind;
    uint32_t a_nonzero_count;
    uint32_t a_list_entry_count;
    uint32_t a_bitmap_column_count;
    int use_sparse_transition_kernel;
    long long memory_bytes;
    INTERVAL Q[obserRouteLEN];
} VIT;

typedef struct {
    int target;
    int status;
} LegacyBoundary;

enum {
    A2_BOUNDARY_INIT = 0,
    A2_BOUNDARY_READY = 1,
    A2_BOUNDARY_FAILED = 2,
    A2_BOUNDARY_REMOVED = 3
};

enum {
    A2_SEGMENT_INIT = 0,
    A2_SEGMENT_RUNNING = 1,
    A2_SEGMENT_DONE = 2,
    A2_SEGMENT_FAILED = 3,
    A2_SEGMENT_RECOVERING = 4
};

enum {
    A2_SEGMENT_FAILURE_NONE = 0,
    A2_SEGMENT_FAILURE_ROOT_CONNECT = 1,
    A2_SEGMENT_FAILURE_DEEP_CONNECT = 2,
    A2_SEGMENT_FAILURE_INVALID_LEFT = 3,
    A2_SEGMENT_FAILURE_INVALID_RIGHT = 4
};

typedef struct {
    int L;
    int R;
    int status;
    int failure_kind;
    int first_failed_L;
    int first_failed_R;
} A2Segment;

typedef struct {
    int first_failed;
    int last_failed;
    int right_anchor;
    int L;
    int R;
} A2RecoveryRegion;

typedef struct {
    int region_count;
    int total_span;
    A2RecoveryRegion regions[MAX_THREADS];
} A2RecoveryPlan;

static LegacyBoundary ablation_boundaries[MAX_THREADS];
static A2Segment ablation_segments[MAX_THREADS];
static int ablation_boundary_count;
static int ablation_boundary_failed;
static int ablation_segment_count;
static int ablation_segment_failed;
static int ablation_recovery_mode;
enum {
    ABLATION_RECOVERY_NONE = 0,
    ABLATION_RECOVERY_INTERVAL_MERGE = 2,
    ABLATION_RECOVERY_GLOBAL_NO_ANCHOR = 3,
    ABLATION_RECOVERY_GLOBAL_COST = 4,
    ABLATION_RECOVERY_GLOBAL_UNATTRIBUTED = 5,
    ABLATION_RECOVERY_GLOBAL_LOCAL_RETRY_FAILED = 6,
    ABLATION_RECOVERY_RESERVED_MIXED_LOCAL = 7
};

typedef struct
{
    pthread_mutex_t lock;
    pthread_cond_t  cond;
    pthread_t threads[MAX_THREADS];
    int qH, qT;
    int pending_tasks;
    int shutdown;
} ThreadPool;

VIT *vit;
ThreadPool pool;
#include "program/flash_plus_sparse_transition_store.h"
#include "program/ablation/flash_ablation_model_io.h"
#include "program/ablation/flash_cet_full_kernel.h"

static void nvviterNdivideImpl(int L, int R, int *N, int *midpoint,
                              int preserve_midpoints,
                              ElementType T1[2][K_STATE],
                              int T2[2][(*N) - 1][K_STATE])
{
    int T = vit->Obroute[L];
    if(!preserve_midpoints) {
        int gap_length = (R - L) / (*N), gap_extra = (R - L) % (*N);
        midpoint[0] = L + gap_length;
        if(gap_extra) --gap_extra, ++midpoint[0];
        for(register int i = 1; i+1 < (*N); ++i)
        {
            midpoint[i] = midpoint[i-1] + gap_length;
            if(gap_extra) --gap_extra, ++midpoint[i];
        }
    }

    int trace_count = *N - 1;
    unsigned char trace_resolved[trace_count];
    unsigned char trace_check[trace_count];
    unsigned char trace_converged[trace_count];
    int active_trace[trace_count];
    int trace_next_check[trace_count];
    int trace_common[trace_count];
    int trace_reachable[trace_count];
    for(int q = 0; q < trace_count; ++q) {
        trace_resolved[q] = 0;
        trace_check[q] = 0;
        trace_next_check[q] = midpoint[q] + EARLY_CHECK_START_GAP;
    }
    int active_trace_count = 0;
    int trace_last_check = R - EARLY_MIN_SAVED_STEPS;

    if(L == 0)
    {
        for(register int i = 0; i < K_STATE; ++i)
        {
            T1[0][i] = init_score(vit->Pi[i], vit->B[i][T]);
        }
    }
    else
    {
        register int state = vit->Ans[L-1];
        if(state < 0 || state >= K_STATE)
        {
            for(register int i = 0; i < K_STATE; ++i)
                T1[0][i] = ElementTypeNegMin;
            for(register int j = 0; j+1 < (*N); ++j)
                for(register int i = 0; i < K_STATE; ++i)
                    T2[0][j][i] = -1;
        }
        else
        {
        for(register int i = 0; i < K_STATE; ++i)
        {
            T1[0][i] = init_score(transition_score_at(vit, state, i),
                                  vit->B[i][T]);
        }
        for(register int j = 0; j+1 < (*N); ++j)
            for(register int i = 0; i < K_STATE; ++i)
            T2[0][j][i] = state;
        }
    }

    register ElementType score;
    int arg;
    register int cur = 0;
    for(register int j = L+1, p = -1; j <= R; ++j)
    {
        T = vit->Obroute[j];

        int previous_p = p;
        while(p+2 < (*N) && j > midpoint[p+1]+1) ++p;

        for(int q = previous_p + 1; q <= p; ++q) {
            active_trace[active_trace_count++] = q;
            if(trace_next_check[q] < j) trace_next_check[q] = j;
        }
        int any_trace_check = 0;
        for(int a = 0; a < active_trace_count; ++a) {
            int q = active_trace[a];
            trace_check[q] = j == trace_next_check[q] &&
                             j <= trace_last_check;
            if(trace_check[q]) {
                any_trace_check = 1;
                trace_converged[q] = 1;
                trace_common[q] = -1;
                trace_reachable[q] = 0;
            }
        }

        for(register int i = 0; i < K_STATE; ++i)
        {
            score = a1_no_prelog_best(T1[cur], i, T, &arg);
            T1[cur^1][i] = score;

            if(any_trace_check) {
                for(register int a = 0; a < active_trace_count; ++a) {
                    int k = active_trace[a];
                    int trace = arg >= 0 ? T2[cur][k][arg] : -1;
                    T2[cur^1][k][i] = trace;
                    if(trace_check[k] && trace_converged[k] && arg >= 0) {
                        if(!trace_reachable[k]) trace_common[k] = trace;
                        else if(trace != trace_common[k]) trace_converged[k] = 0;
                        if(trace < 0 || trace >= K_STATE)
                            trace_converged[k] = 0;
                        trace_reachable[k] = 1;
                    }
                }
            } else {
                for(register int a = 0; a < active_trace_count; ++a) {
                    int k = active_trace[a];
                    T2[cur^1][k][i] = arg >= 0 ? T2[cur][k][arg] : -1;
                }
            }
            for(register int k = p+1; k+1 < (*N); ++k)
                T2[cur^1][k][i] = arg;
        }

        for(int a = 0; a < active_trace_count;) {
            int q = active_trace[a];
            if(!trace_check[q]) {
                ++a;
                continue;
            }

            if(trace_converged[q] && trace_reachable[q]) {
                trace_resolved[q] = 1;
                vit->Ans[midpoint[q]] = trace_common[q];

                --active_trace_count;
                for(int move = a; move < active_trace_count; ++move)
                    active_trace[move] = active_trace[move + 1];
                continue;
            } else {
                trace_next_check[q] += EARLY_CHECK_INTERVAL;
            }
            ++a;
        }

        cur ^= 1;
    }

    arg = vit->Ans[R];
    if(L == 0 && R == obserRouteLEN-1)
    {
        score = T1[cur][0]; arg = 0;
        for(register int i = 1; i < K_STATE; ++i)
        {
            if(T1[cur][i] > score)
                arg = i, score = T1[cur][i];
        }

        vit->Ans[R] = arg;
    }

    for(register int i = 0; i+1 < (*N); ++i)
    {
        if(trace_resolved[i]) continue;
        vit->Ans[midpoint[i]] = arg >= 0 ? T2[cur][i][arg] : -1;
    }
}

void nvviterNdivide(int L, int R, int *N, int *midpoint,
                    ElementType T1[2][K_STATE],
                    int T2[2][(*N) - 1][K_STATE])
{
    nvviterNdivideImpl(L, R, N, midpoint, 0, T1, T2);
}

void nvviter(int L, int R, int midpoint, ElementType T1[2][K_STATE], int T2[2][K_STATE])
{
    int T = vit->Obroute[L];

    if(L == 0)
    {
        for(register int i = 0; i < K_STATE; ++i)
        {
            T1[0][i] = init_score(vit->Pi[i], vit->B[i][T]);
        }
    }
    else
    {
        register int state = vit->Ans[L-1];
        if(state < 0 || state >= K_STATE)
        {
            for(register int i = 0; i < K_STATE; ++i)
            {
                T1[0][i] = ElementTypeNegMin;
                T2[0][i] = -1;
            }
        }
        else
        {
        for(register int i = 0; i < K_STATE; ++i)
        {
            T1[0][i] = init_score(transition_score_at(vit, state, i),
                                  vit->B[i][T]);
            T2[0][i] = state;
        }
        }
    }

    register ElementType score;
    int arg;
    register int cur = 0;
    for(register int j = L+1; j <= R; ++j)
    {
        T = vit->Obroute[j];

        for(register int i = 0; i < K_STATE; ++i)
        {
            score = a1_no_prelog_best(T1[cur], i, T, &arg);

            T1[cur^1][i] = score;
            T2[cur^1][i] = arg >= 0 ? (j > midpoint+1 ? T2[cur][arg] : arg) : -1;
        }

        cur ^= 1;
    }

    arg = vit->Ans[R];
    if(L == 0 && R == obserRouteLEN-1)
    {
        score = T1[cur][0]; arg = 0;
        for(register int i = 1; i < K_STATE; ++i)
        {
            if(T1[cur][i] > score)
                arg = i, score = T1[cur][i];
        }

        vit->Ans[R] = arg;
    }

    vit->Ans[midpoint] = arg >= 0 ? T2[cur][arg] : -1;
}

static int a2_state_valid_at(int t)
{
    int state = vit->Ans[t];
    if(state < 0 || state >= K_STATE ||
       !(vit->B[state][vit->Obroute[t]] > 0.0)) return 0;
    if(t == 0) return vit->Pi[state] > 0.0;
    int previous = vit->Ans[t - 1];
    return previous >= 0 && previous < K_STATE &&
           transition_score_at(vit, previous, state) > 0.0;
}

static int a2_nvviter_checked(int L, int R, int midpoint,
                              ElementType T1[2][K_STATE],
                              int T2[2][K_STATE])
{
    if(L < 0 || R < L || R >= obserRouteLEN ||
       midpoint < L || midpoint > R) return 0;
    if(L == R) return a2_state_valid_at(L);

    if(L > 0 && (vit->Ans[L - 1] < 0 || vit->Ans[L - 1] >= K_STATE)) return 0;
    if(!(L == 0 && R == obserRouteLEN - 1) &&
       (vit->Ans[R] < 0 || vit->Ans[R] >= K_STATE)) return 0;

    nvviter(L, R, midpoint, T1, T2);
    int right = vit->Ans[R];
    int cur = (R - L) & 1;
    if(right < 0 || right >= K_STATE ||
       T1[cur][right] == ElementTypeNegMin ||
       !isfinite(T1[cur][right])) return 0;
    return vit->Ans[midpoint] >= 0 && vit->Ans[midpoint] < K_STATE;
}

static int a2_output_path_valid(void)
{
    for(int t = 0; t < obserRouteLEN; ++t)
        if(!a2_state_valid_at(t)) return 0;
    return 1;
}

enum {
    WORK_CONNECT_FAILED = 0,
    WORK_CONNECT_FULL_OK = 1,
    WORK_CONNECT_EARLY_OK = 2
};

static __attribute__((cold, noinline)) int
a1_sparse_convergence_status(const ElementType *score, const int *trace,
                             int *common_state)
{
    int reachable = 0;
    int common = -1;
    int converged = 1;
    int unreachable = 0;

    for(int i = 0; i < K_STATE; ++i) {
        if(!isfinite(score[i]) || trace[i] < 0 || trace[i] >= K_STATE) {
            ++unreachable;
            continue;
        }
        if(!reachable) common = trace[i];
        else if(trace[i] != common) converged = 0;
        reachable = 1;
    }

    if(!reachable) return -1;
    if(!converged) return 0;
    *common_state = common;
    return 1;
}

static int nvviter_converge(int L, int R, int midpoint,
                            ElementType T1[2][K_STATE],
                            int T2[2][K_STATE], int *steps_executed)
{
    int observation = vit->Obroute[L];
    int full_range = (L == 0 && R == obserRouteLEN - 1);
    if(steps_executed != NULL) *steps_executed = R - L + 1;

    if(L == 0) {
        for(int i = 0; i < K_STATE; ++i)
            T1[0][i] = a1_pure_init_score(vit->Pi[i],
                                           vit->B[i][observation]);
    } else {
        int state = vit->Ans[L - 1];
        if(state < 0 || state >= K_STATE) return WORK_CONNECT_FAILED;
        for(int i = 0; i < K_STATE; ++i)
            T1[0][i] = a1_pure_init_score(transition_score_at(vit, state, i),
                                           vit->B[i][observation]);
    }

    int cur = 0;

    for(int j = L + 1; j < midpoint; ++j) {
        observation = vit->Obroute[j];
        ElementType *prev_score = T1[cur];
        ElementType *next_score = T1[cur ^ 1];
        for(int i = 0; i < K_STATE; ++i)
            next_score[i] = a1_no_prelog_best(
                prev_score, i, observation, NULL);

        cur ^= 1;
    }

    if(midpoint == L) {
        for(int i = 0; i < K_STATE; ++i) T2[cur][i] = i;
    } else {
        observation = vit->Obroute[midpoint];
        ElementType *prev_score = T1[cur];
        ElementType *next_score = T1[cur ^ 1];
        int *next_trace = T2[cur ^ 1];
        for(int i = 0; i < K_STATE; ++i) {
            ElementType score = a1_no_prelog_best(
                prev_score, i, observation, NULL);
            next_score[i] = score;
            next_trace[i] = i;
        }

        cur ^= 1;
    }

    int last_check = R - EARLY_MIN_SAVED_STEPS;
    int next_check = midpoint + EARLY_CHECK_START_GAP;
    if(next_check > last_check) next_check = R + 1;

    for(int j = midpoint + 1; j <= R; ++j) {
        observation = vit->Obroute[j];
        int check = !full_range && j == next_check && j <= last_check;
        int converged = check;
        int common = -1;
        int reachable = 0;
        int all_reachable = check;
        ElementType *prev_score = T1[cur];
        ElementType *next_score = T1[cur ^ 1];
        int *prev_trace = T2[cur];
        int *next_trace = T2[cur ^ 1];

        for(int i = 0; i < K_STATE; ++i) {
            int arg = -1;
            ElementType score = a1_no_prelog_best(
                prev_score, i, observation, &arg);
            next_score[i] = score;
            int trace = arg >= 0 ? prev_trace[arg] : -1;
            next_trace[i] = trace;

            if(check && arg < 0) {
                all_reachable = 0;
            } else if(check && converged) {
                if(!reachable) common = trace;
                else if(trace != common) converged = 0;
                if(trace < 0 || trace >= K_STATE) converged = 0;
                reachable = 1;
            }
        }

        if(check && !all_reachable) {
            int sparse_status = a1_sparse_convergence_status(
                next_score, next_trace, &common);
            converged = sparse_status == 1;
            reachable = sparse_status >= 0;
        }
        cur ^= 1;

        if(!check) continue;

        if(!(converged && reachable)) {
            next_check += EARLY_CHECK_INTERVAL;
            continue;
        }

        vit->Ans[midpoint] = common;
        if(steps_executed != NULL) *steps_executed = j - L + 1;
        return WORK_CONNECT_EARLY_OK;
    }

    int arg = vit->Ans[R];
    if(full_range) {
        ElementType score = T1[cur][0];
        arg = 0;
        for(int i = 1; i < K_STATE; ++i)
            if(T1[cur][i] > score) arg = i, score = T1[cur][i];
        vit->Ans[R] = arg;
    }
    if(arg < 0 || arg >= K_STATE
       || !isfinite(T1[cur][arg])
      )
        return WORK_CONNECT_FAILED;
    vit->Ans[midpoint] = T2[cur][arg];
    return vit->Ans[midpoint] >= 0 && vit->Ans[midpoint] < K_STATE
        ? WORK_CONNECT_FULL_OK : WORK_CONNECT_FAILED;
}

typedef struct {
    int worker_id;
} LegacyBoundaryWorker;

static int legacy_boundary_score_step(const ElementType *prev_score,
                                      ElementType *next_score, int observation)
{
    int any_reachable = 0;
    for(int i = 0; i < K_STATE; ++i) {
        int arg = -1;
        ElementType score = a1_no_prelog_best(
            prev_score, i, observation, &arg);
        next_score[i] = score;
        if(
           arg >= 0
          ) any_reachable = 1;
    }

    return any_reachable;
}

static int legacy_boundary_probe_step(const ElementType *prev_score,
                                      ElementType *next_score,
                                      const int *prev_trace, int *next_trace,
                                      int observation, int *common_state)
{
    int reachable = 0;
    int converged = 1;
    int common = -1;
    int all_reachable = 1;
    for(int i = 0; i < K_STATE; ++i) {
        int arg = -1;
        ElementType score = a1_no_prelog_best(
            prev_score, i, observation, &arg);
        next_score[i] = score;
        int trace = arg >= 0 ? prev_trace[arg] : -1;
        next_trace[i] = trace;
        if(arg < 0) all_reachable = 0;

        if(converged && arg >= 0) {
            if(!reachable) common = trace;
            else if(trace != common) converged = 0;
            if(trace < 0 || trace >= K_STATE) converged = 0;
            reachable = 1;
        }
    }

    if(!all_reachable)
        return a1_sparse_convergence_status(
            next_score, next_trace, common_state);
    if(!reachable) return -1;
    if(!converged) return 0;
    *common_state = common;
    return 1;
}

static int legacy_boundary_probe_distance(int target)
{
    int remaining = obserRouteLEN - 1 - target;
    if(remaining <= 0) return 0;
    int partitions = ablation_boundary_count > 0
        ? ablation_boundary_count : MAX_THREADS;
    int span = (obserRouteLEN + partitions - 1) / partitions;
    long long distance = ((long long)BOUNDARY_PROBE_DMAX_PERCENT * span + 99) / 100;
    if(distance < BOUNDARY_PROBE_MIN) distance = BOUNDARY_PROBE_MIN;
    return distance < remaining ? (int)distance : remaining;
}

static int run_legacy_boundary(int boundary_idx,
                               ElementType T1[2][K_STATE],
                               int T2[2][K_STATE])
{
    int target = ablation_boundaries[boundary_idx].target;
    int base_end = target + legacy_boundary_probe_distance(target);
    if(base_end >= obserRouteLEN) base_end = obserRouteLEN - 1;
    int probe_end = base_end + BOUNDARY_PROBE_CONFIRM_STEPS;
    if(probe_end >= obserRouteLEN) probe_end = obserRouteLEN - 1;

    int L = target - SW_WARM_UP;
    if(L < 0) L = 0;
    int observation = vit->Obroute[L];
    if(L == 0) {
        for(int i = 0; i < K_STATE; ++i)
            T1[0][i] = init_score(vit->Pi[i], vit->B[i][observation]);
    } else {
        for(int i = 0; i < K_STATE; ++i)
            T1[0][i] = log_prob(vit->B[i][observation]);
    }

    int cur = 0;
    int current = L + 1;
    while(current < target) {

        observation = vit->Obroute[current++];
        if(!legacy_boundary_score_step(T1[cur], T1[cur ^ 1], observation))
            return 0;
        cur ^= 1;
    }

    if(current == target) {

        observation = vit->Obroute[current++];
        if(!legacy_boundary_score_step(T1[cur], T1[cur ^ 1], observation))
            return 0;
        for(int i = 0; i < K_STATE; ++i) T2[cur ^ 1][i] = i;
        cur ^= 1;
    } else {
        if(target > 0) return 0;
        for(int i = 0; i < K_STATE; ++i) T2[cur][i] = i;
    }

    if(target == obserRouteLEN - 1) {
        ElementType score = T1[cur][0];
        int state = 0;
        for(int i = 1; i < K_STATE; ++i)
            if(T1[cur][i] > score) state = i, score = T1[cur][i];
        if(score == ElementTypeNegMin) return 0;
        
        vit->Ans[target] = state;

        return 1;
    }

    while(current <= probe_end) {

        observation = vit->Obroute[current++];
        int common = -1;
        int status = legacy_boundary_probe_step(
            T1[cur], T1[cur ^ 1], T2[cur], T2[cur ^ 1], observation, &common);
        cur ^= 1;
        if(status < 0) return 0;
        if(status > 0  ) {
            vit->Ans[target] = common;

            return 1;
        }
    }

    return 0;
}

static void *legacy_boundary_worker(void *raw)
{
    LegacyBoundaryWorker *ctx = raw;
    ElementType T1[2][K_STATE];
    int T2[2][K_STATE];
    int used = 0;
    for(int idx = ctx->worker_id; idx < ablation_boundary_count;
        idx += MAX_THREADS) {
        used = 1;
        int ready = run_legacy_boundary(idx, T1, T2);
        ablation_boundaries[idx].status = ready
            ? A2_BOUNDARY_READY : A2_BOUNDARY_FAILED;
        if(!ready) __sync_lock_test_and_set(&ablation_boundary_failed, 1);
    }

    return NULL;
}

static void run_parallel_boundaries(const int *midpoint, int count)
{
    ablation_boundary_count = count;
    ablation_boundary_failed = 0;

    for(int i = 0; i + 1 < count; ++i) {
        ablation_boundaries[i].target = midpoint[i];
        ablation_boundaries[i].status = A2_BOUNDARY_INIT;
    }
    ablation_boundaries[count - 1].target = obserRouteLEN - 1;
    ablation_boundaries[count - 1].status = A2_BOUNDARY_INIT;

    pthread_t threads[MAX_THREADS];
    LegacyBoundaryWorker workers[MAX_THREADS];
    for(int i = 0; i < count; ++i) workers[i].worker_id = i;
    for(int i = 1; i < count; ++i)
        pthread_create(&threads[i], NULL, legacy_boundary_worker, &workers[i]);
    legacy_boundary_worker(&workers[0]);
    for(int i = 1; i < count; ++i) pthread_join(threads[i], NULL);
}

static int build_boundary_recovery_plan(A2RecoveryPlan *plan)
{
    memset(plan, 0, sizeof(*plan));
    for(int first = 0; first < ablation_boundary_count;) {
        if(ablation_boundaries[first].status == A2_BOUNDARY_READY) {
            ++first;
            continue;
        }
        int last = first;
        while(last + 1 < ablation_boundary_count &&
              ablation_boundaries[last + 1].status == A2_BOUNDARY_FAILED)
            ++last;
        int right_anchor = last + 1;
        if(right_anchor >= ablation_boundary_count ||
           ablation_boundaries[right_anchor].status != A2_BOUNDARY_READY) {
            ablation_recovery_mode = ABLATION_RECOVERY_GLOBAL_NO_ANCHOR;
            return 0;
        }
        if(first > 0 &&
           ablation_boundaries[first - 1].status != A2_BOUNDARY_READY) {
            ablation_recovery_mode = ABLATION_RECOVERY_GLOBAL_NO_ANCHOR;
            return 0;
        }

        int L = first == 0 ? 0 : ablation_boundaries[first - 1].target + 1;
        int R = ablation_boundaries[right_anchor].target;
        A2RecoveryRegion *region = &plan->regions[plan->region_count++];
        region->first_failed = first;
        region->last_failed = last;
        region->right_anchor = right_anchor;
        region->L = L;
        region->R = R;
        plan->total_span += R - L + 1;
        first = right_anchor;
    }
    int above_soft_limit = (long long)plan->total_span * 100 >
        (long long)obserRouteLEN * INTERVAL_MERGE_MAX_SPAN_PERCENT;
    int cheaper_than_global = LOCAL_RECOVERY_MAX_GLOBAL_COST_PERCENT > 0 &&
        (long long)plan->total_span * 100 <
            2LL * obserRouteLEN * LOCAL_RECOVERY_MAX_GLOBAL_COST_PERCENT;
    if((INTERVAL_MERGE_MAX_SPAN_PERCENT == 0 && plan->total_span > 0) ||
       (above_soft_limit && !cheaper_than_global)) {
        ablation_recovery_mode = ABLATION_RECOVERY_GLOBAL_COST;
        return 0;
    }
    return plan->region_count > 0;
}

static int recover_failed_boundaries(void)
{
    A2RecoveryPlan plan;
    if(!build_boundary_recovery_plan(&plan)) return 0;

    for(int r = 0; r < plan.region_count; ++r) {
        const A2RecoveryRegion *region = &plan.regions[r];
        int failed_count = region->last_failed - region->first_failed + 1;
        int local_N = failed_count + 1;
        int local_midpoint[failed_count];
        ElementType T1[2][K_STATE];
        int T2[2][failed_count][K_STATE];
        for(int j = 0; j < failed_count; ++j)
            local_midpoint[j] =
                ablation_boundaries[region->first_failed + j].target;
        nvviterNdivideImpl(region->L, region->R, &local_N,
                          local_midpoint, 1, T1, T2);

        for(int j = region->first_failed; j <= region->last_failed; ++j) {
            int state = vit->Ans[ablation_boundaries[j].target];
            if(state < 0 || state >= K_STATE) {
                ablation_recovery_mode =
                    ABLATION_RECOVERY_GLOBAL_LOCAL_RETRY_FAILED;
                return 0;
            }
            ablation_boundaries[j].status = A2_BOUNDARY_READY;
        }
    }
    ablation_recovery_mode = ABLATION_RECOVERY_INTERVAL_MERGE;

    return 1;
}

static void global_redivide(int N, int *midpoint)
{
    ElementType T1[2][K_STATE];
    int T2[2][N - 1][K_STATE];

    nvviterNdivide(0, obserRouteLEN - 1, &N, midpoint, T1, T2);
    for(int i = 0; i < ablation_boundary_count; ++i)
        ablation_boundaries[i].status = A2_BOUNDARY_READY;
    if(ablation_recovery_mode < ABLATION_RECOVERY_GLOBAL_NO_ANCHOR ||
       ablation_recovery_mode > ABLATION_RECOVERY_GLOBAL_LOCAL_RETRY_FAILED)
        ablation_recovery_mode = ABLATION_RECOVERY_GLOBAL_UNATTRIBUTED;
}

static void initialize_ablation_segments(const int *midpoint, int count)
{
    ablation_segment_count = count;
    ablation_segment_failed = 0;
    for(int i = 0; i < count; ++i) {
        ablation_segments[i].L = i == 0 ? 0 : midpoint[i - 1] + 1;
        ablation_segments[i].R = i + 1 == count
            ? obserRouteLEN - 1 : midpoint[i];
        ablation_segments[i].status = A2_SEGMENT_RUNNING;
        ablation_segments[i].failure_kind = A2_SEGMENT_FAILURE_NONE;
        ablation_segments[i].first_failed_L = -1;
        ablation_segments[i].first_failed_R = -1;
    }
}

static void finalize_ablation_segments(void)
{
    for(int i = 0; i < ablation_segment_count; ++i)
        if(ablation_segments[i].status == A2_SEGMENT_RUNNING)
            ablation_segments[i].status = A2_SEGMENT_DONE;
}

static void record_ablation_segment_failure(int L, int R)
{
    int segment_idx = -1;
    for(int i = 0; i < ablation_segment_count; ++i) {
        if(L >= ablation_segments[i].L && R <= ablation_segments[i].R) {
            segment_idx = i;
            break;
        }
    }
    if(segment_idx >= 0) {
        A2Segment *segment = &ablation_segments[segment_idx];
        int kind;
        if(L > 0 && (vit->Ans[L - 1] < 0 || vit->Ans[L - 1] >= K_STATE))
            kind = A2_SEGMENT_FAILURE_INVALID_LEFT;
        else if(!(L == 0 && R == obserRouteLEN - 1) &&
                (vit->Ans[R] < 0 || vit->Ans[R] >= K_STATE))
            kind = A2_SEGMENT_FAILURE_INVALID_RIGHT;
        else
            kind = L == segment->L && R == segment->R
                ? A2_SEGMENT_FAILURE_ROOT_CONNECT
                : A2_SEGMENT_FAILURE_DEEP_CONNECT;
        if(__sync_bool_compare_and_swap(&segment->failure_kind,
                                        A2_SEGMENT_FAILURE_NONE, kind)) {
            segment->first_failed_L = L;
            segment->first_failed_R = R;
        }
        __sync_lock_test_and_set(&segment->status, A2_SEGMENT_FAILED);
    }
    __sync_lock_test_and_set(&ablation_segment_failed, 1);
}

static int a2_recompute_segment_impl(int L, int R,
                                     ElementType T1[2][K_STATE],
                                     int T2[2][K_STATE])
{
    if(R < L) return 0;
    if(R == L) {
        if(L == 0 && obserRouteLEN == 1) {
            int observation = vit->Obroute[0];
            ElementType best = ElementTypeNegMin;
            int state = -1;
            for(int i = 0; i < K_STATE; ++i) {
                ElementType value = init_score(vit->Pi[i],
                                               vit->B[i][observation]);
                if(value > best) best = value, state = i;
            }
            vit->Ans[0] = state;
        }
        return vit->Ans[R] >= 0 && vit->Ans[R] < K_STATE;
    }
    int midpoint = (L + R) >> 1;
    if(!a2_nvviter_checked(L, R, midpoint, T1, T2)) return 0;
    if(!a2_recompute_segment_impl(L, midpoint, T1, T2)) return 0;
    return midpoint + 1 > R ||
        a2_recompute_segment_impl(midpoint + 1, R, T1, T2);
}

static int a2_recompute_segment(int L, int R)
{
    ElementType T1[2][K_STATE];
    int T2[2][K_STATE];
    return a2_recompute_segment_impl(L, R, T1, T2);
}

static int a2_reconstruct_whole_range(void)
{
    for(int t = 0; t < obserRouteLEN; ++t) vit->Ans[t] = -1;

    if(!a2_recompute_segment(0, obserRouteLEN - 1)) return 0;
    return a2_output_path_valid();
}

#include "program/ablation/flash_cgpi_interval_recovery.h"

void *worker(void *arg)
{
    ThreadPool* pool = (ThreadPool*)arg;
    ElementType T1[2][K_STATE];
    int T2[2][K_STATE];
    while(1)
    {
        pthread_mutex_lock(&pool->lock);

        while (pool->qH == pool->qT && !pool->shutdown)
        {
            pthread_cond_wait(&pool->cond, &pool->lock);
        }

        if (pool->shutdown)
        {
            pthread_mutex_unlock(&pool->lock);
            pthread_exit(NULL);
        }

        int L = vit->Q[++(pool->qT)].L, R = vit->Q[pool->qT].R;

        pthread_mutex_unlock(&pool->lock);

        int mid = (L + R) >> 1;
        int status;
        if(R - L + 1 >= EARLY_WORK_MIN_LEN) {
            status = nvviter_converge(L, R, mid, T1, T2,
                                      NULL
                                      );
        } else {
            status = a2_nvviter_checked(L, R, mid, T1, T2)
                ? WORK_CONNECT_FULL_OK : WORK_CONNECT_FAILED;
        }
        
        if(status == WORK_CONNECT_FAILED) {
            record_ablation_segment_failure(L, R);
        }

        pthread_mutex_lock(&pool->lock);

        int child_count = 0;
        if(status != WORK_CONNECT_FAILED && R > L + 1) {
            vit->Q[++(pool->qH)].L = L, vit->Q[pool->qH].R = mid;
            ++child_count;
            if(R > mid + 1) {
                vit->Q[++(pool->qH)].L = mid+1, vit->Q[pool->qH].R = R;
                ++child_count;
            }
        }
        pool->pending_tasks += child_count - 1;
        if(pool->pending_tasks == 0)
            pool->shutdown = 1;

        pthread_mutex_unlock(&pool->lock);

        pthread_cond_broadcast(&(pool->cond));
    }
}

static inline void addQ(int *qH, int L, int R)
{
    vit->Q[++(*qH)].L = L;
    vit->Q[*qH].R = R;
}

static inline void ThreadPoolInit()
{
    pool.pending_tasks = pool.qH - pool.qT;
    pool.shutdown = pool.pending_tasks == 0;
    pthread_mutex_init(&pool.lock, NULL);
    pthread_cond_init(&pool.cond, NULL);

    for (int i = 0; i < MAX_THREADS; i++) {
        pthread_create(&pool.threads[i], NULL, worker, &pool);
    }
}

static inline void ThreadPoolDestory()
{
    for (int i = 0; i < MAX_THREADS; i++) {
        pthread_join(pool.threads[i], NULL);
    }

    pthread_mutex_destroy(&pool.lock);
    pthread_cond_destroy(&pool.cond);
}

void calc()
{
    int N = MAX_THREADS;
    ablation_recovery_mode = ABLATION_RECOVERY_NONE;

    if (A2_USE_WINDOW_INITIALIZATION(N))
    {
        int midpoint[N-1];
        int gap_length = (obserRouteLEN - 1) / N;
        int gap_extra = (obserRouteLEN - 1) % N;
        midpoint[0] = gap_length;
        if(gap_extra) --gap_extra, ++midpoint[0];
        for(int i = 1; i + 1 < N; ++i) {
            midpoint[i] = midpoint[i - 1] + gap_length;
            if(gap_extra) --gap_extra, ++midpoint[i];
        }

        run_parallel_boundaries(midpoint, N);
        if(ablation_boundary_failed) {
            if(!recover_failed_boundaries()) global_redivide(N, midpoint);
        }

        initialize_ablation_segments(midpoint, N);

        pool.qH = pool.qT = N-2;
        addQ(&(pool.qH), 0, midpoint[0]);
        for(register int i = 0; i+2 < N; ++i)
            addQ(&(pool.qH), midpoint[i]+1, midpoint[i+1]);
        addQ(&(pool.qH), midpoint[N-2]+1, obserRouteLEN-1);

    }
    else {
        initialize_ablation_segments(NULL, 1);
        pool.qH = pool.qT = -1,
        addQ(&(pool.qH), 0, obserRouteLEN-1);
    }

    ThreadPoolInit();
    ThreadPoolDestory();
    finalize_ablation_segments();

    if(ablation_segment_failed && A2_USE_WINDOW_INITIALIZATION(N)) {
        
        if(recover_failed_segments()) {
            ablation_segment_failed = 0;
        } else {
            int midpoint[N - 1];
            global_redivide(N, midpoint);
            initialize_ablation_segments(midpoint, N);
            pool.qH = pool.qT = N - 2;
            addQ(&(pool.qH), 0, midpoint[0]);
            for(int i = 0; i + 2 < N; ++i)
                addQ(&(pool.qH), midpoint[i] + 1, midpoint[i + 1]);
            addQ(&(pool.qH), midpoint[N - 2] + 1, obserRouteLEN - 1);
            ThreadPoolInit();
            ThreadPoolDestory();
            finalize_ablation_segments();
            if(ablation_segment_failed) {
                if(!a2_reconstruct_whole_range()) {
                    fprintf(stderr,
                            "[Error] A2 global recovery could not connect all intervals.\n");
                    exit(2);
                }
                ablation_segment_failed = 0;
            }
        }
    } else if(ablation_segment_failed) {
        if(!a2_reconstruct_whole_range()) {
            fprintf(stderr,
                    "[Error] A2 whole-range calculation has no reachable path.\n");
            exit(2);
        }
        ablation_segment_failed = 0;
    }

    long long persistent_memory = LOGICAL_BYTES(1, VIT *)
        + LOGICAL_LEGACY_THREAD_POOL_MEMORY(MAX_THREADS)
        + LOGICAL_BYTES(1, int)
        + LOGICAL_INTERVAL_QUEUE_MEMORY(obserRouteLEN)
        + 2LL * LOGICAL_BYTES(MAX_THREADS, int)
        + 6LL * LOGICAL_BYTES(MAX_THREADS, int)
        + 5LL * LOGICAL_BYTES(1, int);

    long long worker_memory = (long long)MAX_THREADS
        * LOGICAL_FULL_WORKER_SCRATCH(K_STATE);
    long long scratch_peak = worker_memory;
    if(A2_USE_WINDOW_INITIALIZATION(N)) {
        int trace_count = N - 1;
        long long calc_midpoint = LOGICAL_BYTES(trace_count, int);
        long long boundary_memory = calc_midpoint
            + (long long)N * LOGICAL_FULL_WORKER_SCRATCH(K_STATE)
            + LOGICAL_BYTES(MAX_THREADS, pthread_t)
            + LOGICAL_BYTES(MAX_THREADS, int);

        long long recovery_memory = calc_midpoint
            + LOGICAL_BYTES(trace_count, int)
            + 8LL * LOGICAL_BYTES(MAX_THREADS, int)
            + 2LL * LOGICAL_BYTES(K_STATE, ElementType)
            + 2LL * LOGICAL_BYTES((long long)trace_count * K_STATE, int)
            + LOGICAL_NDIVIDE_RETIREMENT_MEMORY(trace_count);
        scratch_peak = LOGICAL_MAX3(worker_memory, boundary_memory,
                                    recovery_memory);
    }
    vit->memory_bytes = persistent_memory + scratch_peak;
}

int main(int argc, char *argv[]) {
    const char *target_file = argc > 1 ? argv[1] : NULL;
#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
    if (target_file == NULL) {
        fprintf(stderr, "Supply the emission-matrix filename as the first argument.\n");
        return 1;
    }
#endif
    VIT *model = create_vit(target_file);
    vit = model;
    struct timespec started, ended;
    clock_gettime(CLOCK_MONOTONIC, &started);
    calc();
    clock_gettime(CLOCK_MONOTONIC, &ended);
    double elapsed = (ended.tv_sec - started.tv_sec)
                   + (ended.tv_nsec - started.tv_nsec) * 1e-9;
    printf("time: %.9f\n", elapsed);
    printf("memory: %lld\n", (long long)model->memory_bytes);
    printAns(model);
    delete_vit(model);
    return 0;
}
