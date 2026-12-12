#define _POSIX_C_SOURCE 199309L
#include<stdio.h>
#include<string.h>
#include<stdlib.h>
#include<math.h>
#include<float.h>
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
#define MAX_THREADS 16
#endif

#ifndef BEAM_SEARCH_WIDTH
#define BEAM_SEARCH_WIDTH 500
#endif

#ifndef ENABLE_BS_SPARSE_KERNEL
#define ENABLE_BS_SPARSE_KERNEL 1
#endif
#define ENABLE_MODEL_PRELOG 0
#define CONVERGENT_SPARSE_A_STORE 1
#include "program/flash_bs_plus_execution_path_policy.h"
#include "program/flash_bs_plus_sparse_config.h"
#define MODEL_SCORE(value) (value)
#define A_LAYOUT_BEAM_WIDTH BEAM_SEARCH_WIDTH
#include "program/flash_plus_transition_config.h"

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

const int BeamSearchWidth = BEAM_SEARCH_WIDTH;
const char data_path[] = DATA_PATH_LITERAL;
const char data_suffix[] = DATA_SUFFIX_LITERAL;

typedef double ElementType;
typedef int Status;
const ElementType ElementTypeNegMin = -DBL_MAX;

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
    BSSparseStateIndex *a_sparse_previous;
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

typedef struct {
    int worker_id;
} LegacyBoundaryWorker;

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
typedef struct element
{
    ElementType Value;
    int State;
    int T3_State;
} element;

#include "program/flash_plus_sparse_transition_store.h"
#define BS_SPARSE_A_SCORE(previous, current) \
    log_prob(transition_score_at(vit, (previous), (current)))
#define BS_SPARSE_STORED_SCORE(value) log_prob(value)
#include "program/flash_bs_plus_sparse_kernel.h"

#include "program/ablation/flash_cet_beam_heap.h"

#include "program/ablation/flash_ablation_model_io.h"

static int nvviterNdivideImpl(int L, int R, int *N, int *midpoint,
                             int preserve_midpoints,
                             element H[2][(*N)-1][BeamSearchWidth+1])
{
    int trace_count = *N - 1;
    int T = vit->Obroute[L];
    if(!preserve_midpoints) {
        int gap_length = (R - L) / (*N), gap_extra = (R - L) % (*N);
        midpoint[0] = L + gap_length;
        if(gap_extra) --gap_extra, ++midpoint[0];
        for(int i = 1; i + 1 < (*N); ++i) {
            midpoint[i] = midpoint[i - 1] + gap_length;
            if(gap_extra) --gap_extra, ++midpoint[i];
        }
    }

    unsigned char trace_resolved[trace_count];
    int trace_next_check[trace_count];
    for(int q = 0; q < trace_count; ++q) {
        trace_resolved[q] = 0;
        trace_next_check[q] = midpoint[q] + EARLY_CHECK_START_GAP;
        initial_heap_element(H[0][q]);
    }

    for(int i = 0; i < K_STATE; ++i) {
        ElementType value = L == 0
            ? init_score(vit->Pi[i], vit->B[i][T])
            : init_score(transition_score_at(vit, vit->Ans[L - 1], i),
                         vit->B[i][T]);
        for(int q = 0; q < trace_count; ++q) {
            element *heap = H[0][q];
            generate_state_heap(value, i, &heap, -1);
        }
    }

    int cur = 0;
    int p = -1;
    int trace_last_check = R - EARLY_MIN_SAVED_STEPS;
    for(int j = L + 1; j <= R; ++j) {
        T = vit->Obroute[j];
        while(p + 2 < (*N) && j > midpoint[p + 1] + 1) ++p;

        initial_heap_element(H[cur ^ 1][0]);
        for(int q = 1; q < trace_count; ++q)
            if(!trace_resolved[q]) initial_heap_element(H[cur ^ 1][q]);

        int total = (int)H[cur][0][0].Value;
#if ENABLE_BS_SPARSE_KERNEL
        bs_sparse_prepare_beam(H[cur][0], total);
#endif
        for(int i = 0; i < K_STATE; ++i) {
            ElementType emission = log_prob(vit->B[i][T]);
            ElementType score;
            int arg = -1;
#if ENABLE_BS_SPARSE_KERNEL
            score = bs_sparse_best_transition(H[cur][0], total, i,
                                              emission, &arg);
#else
            score = ElementTypeNegMin;
            int best_pre_state = K_STATE;
            for(int k = 0; k < total; ++k) {
                int pre_state = H[cur][0][k + 1].State;
                ElementType transition = pre_state >= 0 && pre_state < K_STATE
                    ? log_prob(transition_score_at(vit, pre_state, i))
                    : ElementTypeNegMin;
                if(emission == ElementTypeNegMin ||
                   H[cur][0][k + 1].Value == ElementTypeNegMin ||
                   transition == ElementTypeNegMin) continue;
                ElementType candidate = emission + H[cur][0][k + 1].Value
                                      + transition;
                if(candidate > score ||
                   (candidate == score && pre_state < best_pre_state)) {
                    score = candidate;
                    arg = k;
                    best_pre_state = pre_state;
                }
            }
#endif
            if(arg < 0) continue;

            element *carrier = H[cur ^ 1][0];
            int carrier_trace = trace_resolved[0] ? -1
                : (0 <= p ? H[cur][0][arg + 1].T3_State
                          : H[cur][0][arg + 1].State);
            generate_state_heap(score, i, &carrier, carrier_trace);
            for(int q = 1; q < trace_count; ++q) {
                if(trace_resolved[q]) continue;
                element *heap = H[cur ^ 1][q];
                int trace = q <= p ? H[cur][q][arg + 1].T3_State
                                   : H[cur][q][arg + 1].State;
                generate_state_heap(score, i, &heap, trace);
            }
        }
#if ENABLE_BS_SPARSE_KERNEL
        bs_sparse_release_beam(H[cur][0], total);
#endif

        int next = cur ^ 1;
        for(int q = 0; q < trace_count; ++q) {
            if(trace_resolved[q] || j != trace_next_check[q] ||
               j > trace_last_check) continue;

            int heap_total = (int)H[next][q][0].Value;
            int common = -1;
            int converged = heap_total > 0;
            for(int h = 1; h <= heap_total; ++h) {
                int trace = H[next][q][h].T3_State;
                if(h == 1) common = trace;
                else if(trace != common) {
                    converged = 0;
                    break;
                }
                if(trace < 0 || trace >= K_STATE) {
                    converged = 0;
                    break;
                }
            }
            if(converged) {
                trace_resolved[q] = 1;
                vit->Ans[midpoint[q]] = common;

            } else {
                trace_next_check[q] += EARLY_CHECK_INTERVAL;
            }
        }
        cur = next;
    }

    int end_index;
    if(L == 0 && R == obserRouteLEN - 1) {
        end_index = best_heap_index(H[cur][0]);
        if(end_index < 0) return 0;
        vit->Ans[R] = H[cur][0][end_index].State;
    }
    int end_state = vit->Ans[R];
    if(end_state < 0 || end_state >= K_STATE) return 0;
    for(int q = 0; q < trace_count; ++q) {
        if(trace_resolved[q]) continue;
        element *heap = H[cur][q];
        int state = Find_T3_State(&heap, end_state);
        if(state < 0 || state >= K_STATE) return 0;
        vit->Ans[midpoint[q]] = state;
    }
    return 1;
}

static int nvviterNdivide(int L, int R, int *N, int *midpoint,
                          element H[2][(*N)-1][BeamSearchWidth+1])
{
    return nvviterNdivideImpl(L, R, N, midpoint, 0, H);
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
            tmp = init_score(vit->Pi[i], vit->B[i][T]);
            generate_state_heap(tmp, i, &Hpre, -1);
        }
    }
    else
    {
        element *Hpre = H[0];
        ElementType tmp;
        register int state = vit->Ans[L-1];
        if(state < 0 || state >= K_STATE)
            return;
        for(register int i = 0; i < K_STATE; ++i)
        {
            tmp = init_score(transition_score_at(vit, state, i), vit->B[i][T]);
            generate_state_heap(tmp, i, &Hpre, -1);
        }
    }

    ElementType score, tmp;
    int arg;
    int cur = 0;
    for(register int j = L+1; j <= R; ++j)
    {
        T = vit->Obroute[j];

        initial_heap_element(H[cur^1]);
        int total = (int)H[cur][0].Value;
#if ENABLE_BS_SPARSE_KERNEL
        bs_sparse_prepare_beam(H[cur], total);
#endif

        for(register int i = 0; i < K_STATE; ++i)
        {
            arg = -1; tmp = log_prob(vit->B[i][T]);
#if ENABLE_BS_SPARSE_KERNEL
            score = bs_sparse_best_transition(H[cur], total, i, tmp, &arg);
#else
            score = ElementTypeNegMin;
            int best_pre_state = K_STATE;
            for(register int k = 0; k < total; ++k)
            {
                int preState = H[cur][k+1].State;
                ElementType trans = (preState >= 0 && preState < K_STATE)
                    ? log_prob(transition_score_at(vit, preState, i))
                    : ElementTypeNegMin;
                if(tmp == ElementTypeNegMin || H[cur][k+1].Value == ElementTypeNegMin || trans == ElementTypeNegMin)
                    continue;
                ElementType candidate = tmp + H[cur][k+1].Value + trans;
                if(candidate > score ||
                   (candidate == score && preState < best_pre_state))
                    arg = k, score = candidate, best_pre_state = preState;
            }
#endif
            if(arg < 0)
                continue;
            element *Hcur = H[cur^1];
            generate_state_heap(score, i, &Hcur,  (j > midpoint+1 ? H[cur][arg+1].T3_State : H[cur][arg+1].State));
        }
#if ENABLE_BS_SPARSE_KERNEL
        bs_sparse_release_beam(H[cur], total);
#endif

        cur ^= 1;
    }

    if(L == 0 && R == obserRouteLEN-1)
    {
        arg = best_heap_index(H[cur]);
        if(arg < 0)
            return;

        vit->Ans[R] = H[cur][arg].State;
        vit->Ans[midpoint] = H[cur][arg].T3_State;
    }
    else
    {
        arg = vit->Ans[R];
        element *Hcur = H[cur];
        vit->Ans[midpoint] = Find_T3_State(&Hcur,arg);
    }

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
                              element H[2][BeamSearchWidth+1])
{
    if(L < 0 || R < L || R >= obserRouteLEN ||
       midpoint < L || midpoint > R) return 0;
    if(L == R) return a2_state_valid_at(L);

    if(L > 0 && (vit->Ans[L - 1] < 0 || vit->Ans[L - 1] >= K_STATE)) return 0;
    if(!(L == 0 && R == obserRouteLEN - 1) &&
       (vit->Ans[R] < 0 || vit->Ans[R] >= K_STATE)) return 0;

    nvviter(L, R, midpoint, H);
    int right = vit->Ans[R];
    int cur = (R - L) & 1;
    if(right < 0 || right >= K_STATE ||
       (int)H[cur][0].Value <= 0) return 0;
    int right_found = 0;
    for(int h = 1; h <= (int)H[cur][0].Value; ++h)
        if(H[cur][h].State == right &&
           H[cur][h].Value != ElementTypeNegMin &&
           isfinite(H[cur][h].Value)) {
            right_found = 1;
            break;
        }
    return right_found && vit->Ans[midpoint] >= 0 &&
           vit->Ans[midpoint] < K_STATE;
}

static int a2_output_path_valid(void)
{
    for(int t = 0; t < obserRouteLEN; ++t)
        if(!a2_state_valid_at(t)) return 0;
    return 1;
}

typedef enum {
    WORK_CONNECT_FAILED = 0,
    WORK_CONNECT_FULL_OK = 1,
    WORK_CONNECT_EARLY_OK = 2
} WorkConnectStatus;

static WorkConnectStatus finish_midpoint_from_known_right(
    int L, int R, int midpoint, int cur,
    element H[2][BeamSearchWidth+1])
{
    if(L == 0 && R == obserRouteLEN - 1) {
        int best = best_heap_index(H[cur]);
        if(best < 0) return WORK_CONNECT_FAILED;
        int end_state = H[cur][best].State;
        int mid_state = H[cur][best].T3_State;
        if(end_state < 0 || end_state >= K_STATE ||
           mid_state < 0 || mid_state >= K_STATE)
            return WORK_CONNECT_FAILED;
        vit->Ans[R] = end_state;
        vit->Ans[midpoint] = mid_state;
        return WORK_CONNECT_FULL_OK;
    }
    int right_state = vit->Ans[R];
    if(right_state < 0 || right_state >= K_STATE)
        return WORK_CONNECT_FAILED;
    element *heap = H[cur];
    int mid_state = Find_T3_State(&heap, right_state);
    if(mid_state < 0 || mid_state >= K_STATE)
        return WORK_CONNECT_FAILED;
    vit->Ans[midpoint] = mid_state;
    return WORK_CONNECT_FULL_OK;
}

static int bs_advance_heap(const element *previous, element *next,
                           int observation, int propagate_trace,
                           int identity_trace)
{
    initial_heap_element(next);
    int total = (int)previous[0].Value;
    int any_reachable = 0;
#if ENABLE_BS_SPARSE_KERNEL
    bs_sparse_prepare_beam(previous, total);
#endif
    for(int current = 0; current < K_STATE; ++current) {
        ElementType emission = log_prob(vit->B[current][observation]);
        ElementType score;
        int arg = -1;
#if ENABLE_BS_SPARSE_KERNEL
        score = bs_sparse_best_transition(previous, total, current,
                                          emission, &arg);
#else
        score = ElementTypeNegMin;
        for(int k = 0; k < total; ++k) {
            int predecessor = previous[k + 1].State;
            ElementType transition = predecessor >= 0 && predecessor < K_STATE
                ? log_prob(transition_score_at(vit, predecessor, current))
                : ElementTypeNegMin;
            if(emission == ElementTypeNegMin ||
               previous[k + 1].Value == ElementTypeNegMin ||
               transition == ElementTypeNegMin) continue;
            ElementType candidate = emission + previous[k + 1].Value
                                  + transition;
            if(candidate > score) score = candidate, arg = k;
        }
#endif
        if(arg >= 0) {
            int trace = identity_trace ? current
                : (propagate_trace ? previous[arg + 1].T3_State : -1);
            element *heap = next;
            generate_state_heap(score, current, &heap, trace);
            any_reachable = 1;
        }
    }
#if ENABLE_BS_SPARSE_KERNEL
    bs_sparse_release_beam(previous, total);
#endif
    return any_reachable;
}

static WorkConnectStatus nvviter_converge(
    int L, int R, int midpoint, element H[2][BeamSearchWidth+1],
    int *steps_executed)
{
    if(steps_executed) *steps_executed = R - L + 1;
    if(midpoint < L || midpoint >= R ||
       (L == 0 && R == obserRouteLEN - 1)) {
        nvviter(L, R, midpoint, H);
        return WORK_CONNECT_FULL_OK;
    }

    int observation = vit->Obroute[L];
    initial_heap_element(H[0]);
    if(L == 0) {
        for(int i = 0; i < K_STATE; ++i) {
            element *heap = H[0];
            generate_state_heap(init_score(vit->Pi[i], vit->B[i][observation]),
                                i, &heap, -1);
        }
    } else {
        int state = vit->Ans[L - 1];
        if(state < 0 || state >= K_STATE) return WORK_CONNECT_FAILED;
        for(int i = 0; i < K_STATE; ++i) {
            element *heap = H[0];
            generate_state_heap(init_score(transition_score_at(vit, state, i),
                                           vit->B[i][observation]),
                                i, &heap, -1);
        }
    }

    int cur = 0;
    for(int j = L + 1; j < midpoint; ++j) {
        if(!bs_advance_heap(H[cur], H[cur ^ 1], vit->Obroute[j], 0, 0))
            return WORK_CONNECT_FAILED;
        cur ^= 1;
    }
    if(midpoint == L) {
        int total = (int)H[cur][0].Value;
        for(int h = 1; h <= total; ++h)
            H[cur][h].T3_State = H[cur][h].State;
    } else {
        if(!bs_advance_heap(H[cur], H[cur ^ 1], vit->Obroute[midpoint], 0, 1))
            return WORK_CONNECT_FAILED;
        cur ^= 1;
    }

    int last_check = R - EARLY_MIN_SAVED_STEPS;
    int next_check = midpoint + EARLY_CHECK_START_GAP;
    int check_ordinal = 0;
    if(next_check > last_check) next_check = R + 1;
    for(int j = midpoint + 1; j <= R; ++j) {
        if(!bs_advance_heap(H[cur], H[cur ^ 1], vit->Obroute[j], 1, 0))
            return WORK_CONNECT_FAILED;
        cur ^= 1;
        if(j != next_check || j > last_check) continue;

        ++check_ordinal;
        int total = (int)H[cur][0].Value;
        int common = -1;
        int converged = total > 0;
        for(int h = 1; h <= total; ++h) {
            int trace = H[cur][h].T3_State;
            if(h == 1) common = trace;
            else if(trace != common) {
                converged = 0;
                break;
            }
            if(trace < 0 || trace >= K_STATE) {
                converged = 0;
                break;
            }
        }
        if(converged) {
            vit->Ans[midpoint] = common;
            if(steps_executed) *steps_executed = j - L + 1;
            return WORK_CONNECT_EARLY_OK;
        }
        next_check += EARLY_CHECK_INTERVAL;
    }
    return finish_midpoint_from_known_right(L, R, midpoint, cur, H);
}

static int boundary_probe_status(const element *heap, int *common_state)
{
    int total = (int)heap[0].Value;
    int common = -1;
    if(total <= 0) return -1;
    for(int h = 1; h <= total; ++h) {
        int trace = heap[h].T3_State;
        if(trace < 0 || trace >= K_STATE) return 0;
        if(h == 1) common = trace;
        else if(trace != common) return 0;
    }
    *common_state = common;
    return 1;
}

static int boundary_probe_distance(int target)
{
    int remaining = obserRouteLEN - 1 - target;
    if(remaining <= 0) return 0;
    int partitions = ablation_boundary_count > 0
        ? ablation_boundary_count : MAX_THREADS;
    int span = (obserRouteLEN + partitions - 1) / partitions;
    long long distance =
        ((long long)BOUNDARY_PROBE_DMAX_PERCENT * span + 99) / 100;
    if(distance < BOUNDARY_PROBE_MIN) distance = BOUNDARY_PROBE_MIN;
    return distance < remaining ? (int)distance : remaining;
}

static int run_boundary(int boundary_idx,
                        element H[2][BeamSearchWidth+1])
{
    int target = ablation_boundaries[boundary_idx].target;
    int base_end = target + boundary_probe_distance(target);
    if(base_end >= obserRouteLEN) base_end = obserRouteLEN - 1;
    int probe_end = base_end + BOUNDARY_PROBE_CONFIRM_STEPS;
    if(probe_end >= obserRouteLEN) probe_end = obserRouteLEN - 1;

    int L = target - SW_WARM_UP;
    if(L < 0) L = 0;
    int observation = vit->Obroute[L];
    initial_heap_element(H[0]);
    for(int i = 0; i < K_STATE; ++i) {
        ElementType value = L == 0
            ? init_score(vit->Pi[i], vit->B[i][observation])
            : log_prob(vit->B[i][observation]);
        element *heap = H[0];
        generate_state_heap(value, i, &heap, -1);
    }

    int cur = 0;
    int current = L + 1;
    while(current < target) {

        if(!bs_advance_heap(H[cur], H[cur ^ 1],
                            vit->Obroute[current++], 0, 0))
            return 0;
        cur ^= 1;
    }
    if(current == target) {

        if(!bs_advance_heap(H[cur], H[cur ^ 1],
                            vit->Obroute[current++], 0, 1))
            return 0;
        cur ^= 1;
    } else {
        if(target > 0) return 0;
        int total = (int)H[cur][0].Value;
        for(int h = 1; h <= total; ++h)
            H[cur][h].T3_State = H[cur][h].State;
    }

    if(target == obserRouteLEN - 1) {
        int best = best_heap_index(H[cur]);
        if(best < 0) return 0;
        
        vit->Ans[target] = H[cur][best].State;

        return vit->Ans[target] >= 0 && vit->Ans[target] < K_STATE;
    }

    while(current <= probe_end) {

        if(!bs_advance_heap(H[cur], H[cur ^ 1],
                            vit->Obroute[current++], 1, 0))
            return 0;
        cur ^= 1;
        int common = -1;
        int status = boundary_probe_status(H[cur], &common);
        if(status < 0) return 0;
        if(status > 0 ) {
            vit->Ans[target] = common;

            return 1;
        }
    }

    return 0;
}

static void *boundary_worker(void *raw)
{
    LegacyBoundaryWorker *ctx = raw;
    element H[2][BeamSearchWidth+1];
    for(int idx = ctx->worker_id; idx < ablation_boundary_count;
        idx += MAX_THREADS) {
        int ready = run_boundary(idx, H);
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
        pthread_create(&threads[i], NULL, boundary_worker, &workers[i]);
    boundary_worker(&workers[0]);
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

        int L = first == 0 ? 0
            : ablation_boundaries[first - 1].target + 1;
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
        element H[2][failed_count][BeamSearchWidth+1];
        for(int j = 0; j < failed_count; ++j)
            local_midpoint[j] =
                ablation_boundaries[region->first_failed + j].target;
        if(!nvviterNdivideImpl(region->L, region->R, &local_N,
                              local_midpoint, 1, H)) {
            ablation_recovery_mode =
                ABLATION_RECOVERY_GLOBAL_LOCAL_RETRY_FAILED;
            return 0;
        }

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

static int global_redivide(int N, int *midpoint)
{
    element H[2][N - 1][BeamSearchWidth+1];

    if(!nvviterNdivide(0, obserRouteLEN - 1, &N, midpoint, H)) return 0;
    for(int i = 0; i < ablation_boundary_count; ++i)
        ablation_boundaries[i].status = A2_BOUNDARY_READY;
    if(ablation_recovery_mode < ABLATION_RECOVERY_GLOBAL_NO_ANCHOR ||
       ablation_recovery_mode > ABLATION_RECOVERY_GLOBAL_LOCAL_RETRY_FAILED)
        ablation_recovery_mode = ABLATION_RECOVERY_GLOBAL_UNATTRIBUTED;
    return 1;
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

static int a2_recompute_segment_impl(
    int L, int R, element H[2][BeamSearchWidth+1])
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
    if(!a2_nvviter_checked(L, R, midpoint, H)) return 0;
    if(!a2_recompute_segment_impl(L, midpoint, H)) return 0;
    return midpoint + 1 > R ||
        a2_recompute_segment_impl(midpoint + 1, R, H);
}

static int a2_recompute_segment(int L, int R)
{
    element H[2][BeamSearchWidth+1];
    return a2_recompute_segment_impl(L, R, H);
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
    element H[2][BeamSearchWidth+1];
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
        int task_steps = R - L + 1;

        WorkConnectStatus status;
        if(task_steps >= EARLY_WORK_MIN_LEN)
            status = nvviter_converge(L, R, mid, H, &task_steps);
        else {
            status = a2_nvviter_checked(L, R, mid, H)
                ? WORK_CONNECT_FULL_OK : WORK_CONNECT_FAILED;
        }

        if(status == WORK_CONNECT_EARLY_OK) {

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
            if(!recover_failed_boundaries() &&
               !global_redivide(N, midpoint)) {
                fprintf(stderr, "[Error] BS-A2 recovery failed.\n");
                exit(2);
            }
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
            if(!global_redivide(N, midpoint)) {
                fprintf(stderr, "[Error] BS-A2 global recovery failed.\n");
                exit(2);
            }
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
                            "[Error] BS-A2 global recovery could not connect all intervals.\n");
                    exit(2);
                }
                ablation_segment_failed = 0;
            }
        }
    } else if(ablation_segment_failed) {
        if(!a2_reconstruct_whole_range()) {
            fprintf(stderr,
                    "[Error] BS-A2 whole-range calculation has no reachable path.\n");
            exit(2);
        }
        ablation_segment_failed = 0;
    }

    long long element_memory = LOGICAL_BYTES(1, ElementType)
                               + 2LL * LOGICAL_BYTES(1, int);
    long long persistent_memory = LOGICAL_BYTES(1, VIT *)
        + LOGICAL_LEGACY_THREAD_POOL_MEMORY(MAX_THREADS)
        + LOGICAL_BYTES(1, int)
        + LOGICAL_INTERVAL_QUEUE_MEMORY(obserRouteLEN)
        + 2LL * LOGICAL_BYTES(MAX_THREADS, int)
        + 6LL * LOGICAL_BYTES(MAX_THREADS, int)
        + 5LL * LOGICAL_BYTES(1, int);
    long long worker_memory = 2LL * MAX_THREADS
        * (BeamSearchWidth + 1LL) * element_memory;
    long long scratch_peak = worker_memory;
    if(A2_USE_WINDOW_INITIALIZATION(N)) {
        int trace_count = N - 1;
        long long calc_midpoint = LOGICAL_BYTES(trace_count, int);
        long long boundary_memory = calc_midpoint
            + 2LL * N * (BeamSearchWidth + 1LL) * element_memory
            + LOGICAL_BYTES(MAX_THREADS, pthread_t)
            + LOGICAL_BYTES(MAX_THREADS, int);
        long long recovery_memory = calc_midpoint
            + LOGICAL_BYTES(trace_count, int)
            + 8LL * LOGICAL_BYTES(MAX_THREADS, int)
            + 2LL * trace_count * (BeamSearchWidth + 1LL) * element_memory
            + LOGICAL_BYTES(trace_count, unsigned char)
            + LOGICAL_BYTES(trace_count, int);
        scratch_peak = LOGICAL_MAX3(worker_memory, boundary_memory,
                                    recovery_memory);
    }
    vit->memory_bytes = persistent_memory + scratch_peak
                      + bs_sparse_logical_memory();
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
