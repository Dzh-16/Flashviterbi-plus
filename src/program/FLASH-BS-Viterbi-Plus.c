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
#include <stdint.h>

#if defined(__x86_64__) || defined(__i386__)
    #include <immintrin.h>
#endif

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

#include "flash_plus_config.h"

#ifndef ENABLE_P2_WINDOW_INIT
#define ENABLE_P2_WINDOW_INIT 0
#endif
#if ENABLE_P2_WINDOW_INIT != 0 && ENABLE_P2_WINDOW_INIT != 1
#error "ENABLE_P2_WINDOW_INIT must be 0 or 1"
#endif

#ifndef CONVERGENT_PLAN
#define CONVERGENT_PLAN 0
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

#define STRINGIFY_VALUE_INNER(x) #x
#define STRINGIFY_VALUE(x) STRINGIFY_VALUE_INNER(x)
#define REAL_A_FILENAME "A_" STRINGIFY_VALUE(K_STATE) ".txt"
#define REAL_PI_FILENAME "Pi_" STRINGIFY_VALUE(K_STATE) ".txt"

#ifndef BEAM_SEARCH_WIDTH
#define BEAM_SEARCH_WIDTH K_STATE
#endif

#ifndef ENABLE_MODEL_PRELOG
#define ENABLE_MODEL_PRELOG 1
#endif
#if ENABLE_MODEL_PRELOG != 0 && ENABLE_MODEL_PRELOG != 1
#error "ENABLE_MODEL_PRELOG must be 0 or 1"
#endif

#ifndef ENABLE_BS_SPARSE_KERNEL
#define ENABLE_BS_SPARSE_KERNEL 1
#endif
#define CONVERGENT_SPARSE_A_STORE 1
#include "flash_bs_plus_execution_path_policy.h"
#include "flash_bs_plus_sparse_config.h"

#define A_LAYOUT_BEAM_WIDTH BEAM_SEARCH_WIDTH
#include "flash_plus_transition_config.h"

const int BeamSearchWidth = BEAM_SEARCH_WIDTH;
const char data_path[] = DATA_PATH_LITERAL;
const char data_suffix[] = DATA_SUFFIX_LITERAL;

#include "flash_plus_data_layout.h"
#include "flash_plus_runtime_state.h"
#include "flash_plus_sparse_transition_store.h"

typedef struct {
    ElementType Value;
    int State;
    int T3_State;
} element;

#if ENABLE_BS_SPARSE_KERNEL
#define BS_SPARSE_A_SCORE(previous, current) A_SCORE((previous), (current))
#endif
#include "flash_bs_plus_sparse_kernel.h"

static inline void set_heap_element(element *heap, ElementType value,
                                    int state, int trace_state)
{
    heap->Value = value;
    heap->State = state;
    heap->T3_State = trace_state;
}

static inline void initial_heap_element(element *heap)
{
    heap->Value = 0;
    heap->State = -1;
    heap->T3_State = -1;
}

static int find_trace_state(const element *heap, int state)
{
    int total = (int)heap[0].Value;

    for (int i = 1; i <= total; i++)
    {
        if (heap[i].State == state) return heap[i].T3_State;
    }
    return -1;
}

static inline void create_min_heap(element *heap)
{
    int total = (int)heap[0].Value;
    for (int node = total / 2; node > 0; node--)
    {
        int parent = node;
        int child = 2 * node;
        element temp = heap[parent];
        for (; child <= total; child *= 2)
        {
            if (child + 1 <= total && heap[child].Value > heap[child + 1].Value)
            {
                child++;
            }
            if (temp.Value <= heap[child].Value)
            {
                break;
            }
            heap[parent] = heap[child];
            parent = child;
        }
        heap[parent] = temp;
    }
}

static inline void replace_min_heap_element(element *heap, ElementType newValue, int newState, int newT3_State)
{
    heap[1].Value = newValue;
    heap[1].State = newState;
    heap[1].T3_State = newT3_State;

    int total = (int)heap[0].Value;
    int parent = 1;
    int child = 2;

    while (child <= total)
    {
        if (child + 1 <= total && heap[child].Value > heap[child + 1].Value)
        {
            child++;
        }

        if (heap[parent].Value <= heap[child].Value)
        {
            break;
        }

        element temp = heap[parent];
        heap[parent] = heap[child];
        heap[child] = temp;

        parent = child;
        child *= 2;
    }
}

static inline void generate_state_heap(ElementType probability_i, int i,
                                       element *heap, int T3_State)
{
    int total = (int)heap[0].Value;
    if (i < BeamSearchWidth - 1)
    {
        set_heap_element(heap + i + 1, probability_i, i, T3_State);
        heap[0].Value = total + 1;
        return;
    }
    else if (i == BeamSearchWidth - 1)
    {
        set_heap_element(heap + i + 1, probability_i, i, T3_State);
        heap[0].Value = total + 1;
        create_min_heap(heap);
        return;
    }
    else
    {
        if (probability_i > heap[1].Value)
        {
            replace_min_heap_element(heap, probability_i, i, T3_State);
            return;
        }
    }
}

static void ndivide_create_min_heap(element *heap,
                                    int trace[BEAM_SEARCH_WIDTH + 1][MAX_THREADS],
                                    int active_trace_count)
{
    int total = (int)heap[0].Value;
    for (int node = total / 2; node > 0; --node) {
        int parent = node;
        int child = parent * 2;
        element saved = heap[parent];
        int saved_trace[MAX_THREADS];
        for (int a = 0; a < active_trace_count; ++a)
            saved_trace[a] = trace[parent][a];

        while (child <= total) {
            if (child + 1 <= total && heap[child].Value > heap[child + 1].Value) ++child;
            if (saved.Value <= heap[child].Value) break;
            heap[parent] = heap[child];
            for (int a = 0; a < active_trace_count; ++a)
                trace[parent][a] = trace[child][a];
            parent = child;
            child *= 2;
        }
        heap[parent] = saved;
        for (int a = 0; a < active_trace_count; ++a)
            trace[parent][a] = saved_trace[a];
    }
}

static void ndivide_replace_min_heap(element *heap,
                                     int trace[BEAM_SEARCH_WIDTH + 1][MAX_THREADS],
                                     ElementType value, int state,
                                     const int candidate_trace[MAX_THREADS],
                                     int active_trace_count)
{
    heap[1].Value = value;
    heap[1].State = state;
    heap[1].T3_State = -1;
    for (int a = 0; a < active_trace_count; ++a)
        trace[1][a] = candidate_trace[a];

    int total = (int)heap[0].Value;
    int parent = 1;
    int child = 2;
    while (child <= total) {
        if (child + 1 <= total && heap[child].Value > heap[child + 1].Value) ++child;
        if (heap[parent].Value <= heap[child].Value) break;

        element tmp = heap[parent];
        heap[parent] = heap[child];
        heap[child] = tmp;
        for (int a = 0; a < active_trace_count; ++a) {
            int tmp_trace = trace[parent][a];
            trace[parent][a] = trace[child][a];
            trace[child][a] = tmp_trace;
        }
        parent = child;
        child *= 2;
    }
}

static void ndivide_generate_state_heap(
    ElementType value, int state, element *heap,
    int trace[BEAM_SEARCH_WIDTH + 1][MAX_THREADS],
    const int candidate_trace[MAX_THREADS], int active_trace_count)
{
    if (state < BEAM_SEARCH_WIDTH - 1) {
        set_heap_element(heap + state + 1, value, state, -1);
        for (int a = 0; a < active_trace_count; ++a)
            trace[state + 1][a] = candidate_trace[a];
        heap[0].Value = (int)heap[0].Value + 1;
    } else if (state == BEAM_SEARCH_WIDTH - 1) {
        set_heap_element(heap + state + 1, value, state, -1);
        for (int a = 0; a < active_trace_count; ++a)
            trace[state + 1][a] = candidate_trace[a];
        heap[0].Value = (int)heap[0].Value + 1;
        ndivide_create_min_heap(heap, trace, active_trace_count);
    } else if (value > heap[1].Value) {
        ndivide_replace_min_heap(heap, trace, value, state, candidate_trace,
                                 active_trace_count);
    }
}

#include "flash_plus_work_stealing_deque.h"
#include "flash_plus_model_io.h"

static HOT_FUNCTION void nvviter(int L, int R, int midpoint,
                                 element H[2][BeamSearchWidth + 1])
{
    int T = vit->Obroute[L];

    initial_heap_element(H[0]);

    if(L == 0)
    {
        ElementType tmp;
        for (register int i = 0; i < K_STATE; ++i)
        {
            tmp = (vit->Pi[i]) + (vit->B[T][i]);
            generate_state_heap(tmp, i, H[0], -1);
        }
    }
    else
    {
        ElementType tmp;
        register int state = vit->Ans[L-1];
        for (register int i = 0; i < K_STATE; ++i)
        {
            tmp = transition_score_at(vit, state, i) + vit->B[T][i];
            generate_state_heap(tmp, i, H[0], -1);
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

    register ElementType score, tmp;
#if !ENABLE_BS_SPARSE_KERNEL
    register ElementType ktmp;
#endif
#if ENABLE_BS_SPARSE_KERNEL
    int arg;
    register int cur = 0;
#else
    register int arg, cur = 0;
#endif
    for (register int j = L+1; j <= R; ++j)
    {
        T = vit->Obroute[j];
        int next = cur ^ 1;
        element *prev_heap = H[cur];
        element *next_heap = H[next];
        const ElementType *emission = vit->B[T];
        initial_heap_element(next_heap);
#if ENABLE_BS_SPARSE_KERNEL
        int total = (int)prev_heap[0].Value;
        bs_sparse_prepare_beam(prev_heap, total);
#endif

        for (register int i = 0; i < K_STATE; ++i)
        {
            arg = -1; tmp = emission[i];
#if ENABLE_BS_SPARSE_KERNEL
            score = bs_sparse_best_transition(prev_heap, total, i, tmp, &arg);
#else
            score = ElementTypeNegMin;
            CACHE_A_CURRENT_ROW(a_row, i);
            for (register int k = 0; k < BeamSearchWidth; ++k)
            {
                int preState = prev_heap[k+1].State;
                ktmp = tmp + prev_heap[k+1].Value + A_CACHED_CURRENT(a_row, preState, i);
                if(ktmp > score)
                    arg = k, score = ktmp;
            }
#endif
            generate_state_heap(score, i, next_heap,
                                arg < 0 ? -1 :
                                (j > midpoint+1 ? prev_heap[arg+1].T3_State :
                                                  prev_heap[arg+1].State));
        }
#if ENABLE_BS_SPARSE_KERNEL
        bs_sparse_release_beam(prev_heap, total);
#endif

        cur = next;
    }

    if(L == 0 && R == obserRouteLEN-1)
    {
        score = H[cur][1].Value; arg = 0;
        for (register int i = 1; i < BeamSearchWidth; ++i)
        {
            if(H[cur][i+1].Value > score)
                arg = i, score = H[cur][i+1].Value;
        }

        vit->Ans[R] = H[cur][arg+1].State;
        vit->Ans[midpoint] = H[cur][arg+1].T3_State;
    }
    else
    {
        arg = vit->Ans[R];
        element *Hcur = H[cur];
        vit->Ans[midpoint] = find_trace_state(Hcur, arg);
    }
}

static HOT_FUNCTION int nvviter_checked(int L, int R, int midpoint, element H[2][BeamSearchWidth+1]) {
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
    if (mid_state < 0 || mid_state >= K_STATE) return CONNECT_FAILED;

    if (L == R) {
        int total = (int)H[0][0].Value;
        for (int i = 1; i <= total; ++i) {
            if (H[0][i].State == mid_state &&
                H[0][i].Value != ElementTypeNegMin &&
                isfinite(H[0][i].Value))
                return CONNECT_OK;
        }
        return CONNECT_FAILED;
    }

    return CONNECT_OK;

}

static WorkConnectStatus finish_bs_midpoint_from_known_right(int L, int R, int midpoint,
                                                             int cur,
                                                             element H[2][BeamSearchWidth+1]) {
    int arg = -1;

    if (L == 0 && R == obserRouteLEN - 1) {
        ElementType score = H[cur][1].Value;
        arg = 0;
        for (int i = 1; i < BeamSearchWidth; ++i) {
            if (H[cur][i + 1].Value > score) {
                arg = i;
                score = H[cur][i + 1].Value;
            }
        }
        int end_state = H[cur][arg + 1].State;
        int mid_state = H[cur][arg + 1].T3_State;
        if (end_state < 0 || end_state >= K_STATE || mid_state < 0 || mid_state >= K_STATE) {
            return WORK_CONNECT_FAILED;
        }
        vit->Ans[R] = end_state;
        vit->Ans[midpoint] = mid_state;
        return WORK_CONNECT_FULL_OK;
    }

    arg = vit->Ans[R];
    if (arg < 0 || arg >= K_STATE) return WORK_CONNECT_FAILED;
    element *Hcur = H[cur];
    int mid_state = find_trace_state(Hcur, arg);
    if (mid_state < 0 || mid_state >= K_STATE) return WORK_CONNECT_FAILED;
    vit->Ans[midpoint] = mid_state;
    return WORK_CONNECT_FULL_OK;
}

static HOT_FUNCTION WorkConnectStatus nvviter_converge_checked_status(int L, int R, int midpoint,
                                                         element H[2][BeamSearchWidth+1]
                                                         ) {
    if (midpoint < L || midpoint >= R) {
        return nvviter_checked(L, R, midpoint, H) ? WORK_CONNECT_FULL_OK : WORK_CONNECT_FAILED;
    }

    int T = vit->Obroute[L];
    initial_heap_element(H[0]);

    if (L == 0) {
        for (int i = 0; i < K_STATE; ++i) {
            ElementType tmp = vit->Pi[i] + vit->B[T][i];
            generate_state_heap(tmp, i, H[0], -1);
        }
    } else {
        int state = vit->Ans[L - 1];
        if (state < 0 || state >= K_STATE) return WORK_CONNECT_FAILED;
        for (int i = 0; i < K_STATE; ++i) {
            ElementType tmp = transition_score_at(vit, state, i)
                            + vit->B[T][i];
            generate_state_heap(tmp, i, H[0], -1);
        }
    }

    int cur = 0;
    for (int j = L + 1; j < midpoint; ++j) {
        T = vit->Obroute[j];
        int next = cur ^ 1;
        element *prev_heap = H[cur];
        element *next_heap = H[next];
        const ElementType *emission = vit->B[T];
        initial_heap_element(next_heap);
#if ENABLE_BS_SPARSE_KERNEL
        int total = (int)prev_heap[0].Value;
        bs_sparse_prepare_beam(prev_heap, total);
#endif
        for (int i = 0; i < K_STATE; ++i) {
            ElementType score;
            int arg = -1;
            ElementType tmp = emission[i];
#if ENABLE_BS_SPARSE_KERNEL
            score = bs_sparse_best_transition(prev_heap, total, i, tmp, &arg);
#else
            score = ElementTypeNegMin;
            CACHE_A_CURRENT_ROW(a_row, i);
            for (int k = 0; k < BeamSearchWidth; ++k) {
                int pre_state = prev_heap[k + 1].State;
                if (pre_state < 0 || pre_state >= K_STATE) continue;
                ElementType ktmp = tmp + prev_heap[k + 1].Value + A_CACHED_CURRENT(a_row, pre_state, i);
                if (ktmp > score) {
                    arg = k;
                    score = ktmp;
                }
            }
#endif
            generate_state_heap(score, i, next_heap,
                                (arg >= 0) ? prev_heap[arg + 1].T3_State : -1);
        }
#if ENABLE_BS_SPARSE_KERNEL
        bs_sparse_release_beam(prev_heap, total);
#endif
        cur = next;
    }

    if (midpoint == L) {
        for (int i = 1; i <= (int)H[cur][0].Value; ++i) {
            H[cur][i].T3_State = H[cur][i].State;
        }
    } else {
        T = vit->Obroute[midpoint];
        int next = cur ^ 1;
        element *prev_heap = H[cur];
        element *next_heap = H[next];
        const ElementType *emission = vit->B[T];
        initial_heap_element(next_heap);
#if ENABLE_BS_SPARSE_KERNEL
        int total = (int)prev_heap[0].Value;
        bs_sparse_prepare_beam(prev_heap, total);
#endif
        for (int i = 0; i < K_STATE; ++i) {
            ElementType score;
            int arg = -1;
            ElementType tmp = emission[i];
#if ENABLE_BS_SPARSE_KERNEL
            score = bs_sparse_best_transition(prev_heap, total, i, tmp, &arg);
#else
            score = ElementTypeNegMin;
            CACHE_A_CURRENT_ROW(a_row, i);
            for (int k = 0; k < BeamSearchWidth; ++k) {
                int pre_state = prev_heap[k + 1].State;
                if (pre_state < 0 || pre_state >= K_STATE) continue;
                ElementType ktmp = tmp + prev_heap[k + 1].Value + A_CACHED_CURRENT(a_row, pre_state, i);
                if (ktmp > score) {
                    arg = k;
                    score = ktmp;
                }
            }
#endif
            generate_state_heap(score, i, next_heap, (arg >= 0) ? i : -1);
        }
#if ENABLE_BS_SPARSE_KERNEL
        bs_sparse_release_beam(prev_heap, total);
#endif
        cur = next;
    }

    int last_check_j = R - EARLY_MIN_SAVED_STEPS;
    int next_check_j = midpoint + EARLY_CHECK_START_GAP;
    if (next_check_j > last_check_j) next_check_j = R + 1;

    for (int j = midpoint + 1; j <= R; ++j) {
        T = vit->Obroute[j];
        int next = cur ^ 1;
        int check_this = (j == next_check_j && j <= last_check_j);
        int converged = check_this;
        int converged_state = -1;
        element *prev_heap = H[cur];
        element *next_heap = H[next];
        const ElementType *emission = vit->B[T];
        initial_heap_element(next_heap);
#if ENABLE_BS_SPARSE_KERNEL
        int total = (int)prev_heap[0].Value;
        bs_sparse_prepare_beam(prev_heap, total);
#endif

        for (int i = 0; i < K_STATE; ++i) {
            ElementType score;
            int arg = -1;
            ElementType tmp = emission[i];
#if ENABLE_BS_SPARSE_KERNEL
            score = bs_sparse_best_transition(prev_heap, total, i, tmp, &arg);
#else
            score = ElementTypeNegMin;
            CACHE_A_CURRENT_ROW(a_row, i);
            for (int k = 0; k < BeamSearchWidth; ++k) {
                int pre_state = prev_heap[k + 1].State;
                if (pre_state < 0 || pre_state >= K_STATE) continue;
                ElementType ktmp = tmp + prev_heap[k + 1].Value + A_CACHED_CURRENT(a_row, pre_state, i);
                if (ktmp > score) {
                    arg = k;
                    score = ktmp;
                }
            }
#endif
            generate_state_heap(score, i, next_heap,
                                (arg >= 0) ? prev_heap[arg + 1].T3_State : -1);
        }
#if ENABLE_BS_SPARSE_KERNEL
        bs_sparse_release_beam(prev_heap, total);
#endif
        cur = next;

        if (check_this) {
            int total = (int)H[cur][0].Value;
            if (total <= 0) converged = 0;
            for (int i = 1; i <= total; ++i) {
                int trace_value = H[cur][i].T3_State;
                if (i == 1) {
                    converged_state = trace_value;
                    if (converged_state < 0 || converged_state >= K_STATE) converged = 0;
                } else if (converged && trace_value != converged_state) {
                    converged = 0;
                }

                if (!converged) break;
            }
            if (converged) {
                vit->Ans[midpoint] = converged_state;
                return WORK_CONNECT_EARLY_OK;
            }
            next_check_j += EARLY_CHECK_INTERVAL;
        }
    }

    return finish_bs_midpoint_from_known_right(L, R, midpoint, cur, H);
}

static HOT_FUNCTION int nvviter_ndivide_checked(int L, int R, int segment_total, int *midpoint) {
    int split_count = segment_total - 1;
    if (segment_total <= 0 || segment_total > MAX_THREADS) return CONNECT_FAILED;
    if (split_count <= 0) return CONNECT_FAILED;

    int T = vit->Obroute[L];
    element shared_heap[2][BEAM_SEARCH_WIDTH + 1];
    int trace[2][BEAM_SEARCH_WIDTH + 1][MAX_THREADS];
    int initial_trace[MAX_THREADS];

    int active_trace[MAX_THREADS];
    int active_trace_count = split_count;
    int trace_next_check[MAX_THREADS];
    int trace_last_check = R - EARLY_MIN_SAVED_STEPS;
    for (int i = 0; i < split_count; ++i) {
        if (midpoint[i] < L || midpoint[i] >= R) return CONNECT_FAILED;
        initial_trace[i] = -1;
        active_trace[i] = i;
        trace_next_check[i] = midpoint[i] + EARLY_CHECK_START_GAP;
    }
    initial_heap_element(shared_heap[0]);

    if (L == 0) {
        ElementType tmp;
        for (int i = 0; i < K_STATE; ++i) {
            tmp = vit->Pi[i] + vit->B[T][i];
            ndivide_generate_state_heap(tmp, i, shared_heap[0], trace[0],
                                        initial_trace, active_trace_count);
        }
    } else {
        int state = vit->Ans[L - 1];
        if (state < 0 || state >= K_STATE) return CONNECT_FAILED;
        ElementType tmp;
        for (int i = 0; i < K_STATE; ++i) {
            tmp = transition_score_at(vit, state, i) + vit->B[T][i];
            ndivide_generate_state_heap(tmp, i, shared_heap[0], trace[0],
                                        initial_trace, active_trace_count);
        }
    }

    ElementType score, tmp;
#if !ENABLE_BS_SPARSE_KERNEL
    ElementType ktmp;
#endif
    int arg, cur = 0;
    for (int j = L + 1, p = -1; j <= R; ++j) {
        T = vit->Obroute[j];
        while (p + 2 < segment_total && j > midpoint[p + 1] + 1) ++p;
        int next = cur ^ 1;
        element *prev_heap = shared_heap[cur];
        element *next_heap = shared_heap[next];
        int (*prev_trace)[MAX_THREADS] = trace[cur];
        int (*next_trace)[MAX_THREADS] = trace[next];
        const ElementType *emission = vit->B[T];
        initial_heap_element(next_heap);
#if ENABLE_BS_SPARSE_KERNEL
        int total = (int)prev_heap[0].Value;
        bs_sparse_prepare_beam(prev_heap, total);
#endif

        for (int i = 0; i < K_STATE; ++i) {
            arg = -1;
            tmp = emission[i];
#if ENABLE_BS_SPARSE_KERNEL
            score = bs_sparse_best_transition(prev_heap, total, i, tmp, &arg);
#else
            score = ElementTypeNegMin;
            CACHE_A_CURRENT_ROW(a_row, i);
            for (int k = 0; k < BEAM_SEARCH_WIDTH; ++k) {
                int preState = prev_heap[k + 1].State;
                if (preState < 0 || preState >= K_STATE) continue;
                ktmp = tmp + prev_heap[k + 1].Value + A_CACHED_CURRENT(a_row, preState, i);
                if (ktmp > score) {
                    arg = k;
                    score = ktmp;
                }
            }
#endif

            if (i >= BEAM_SEARCH_WIDTH && score <= next_heap[1].Value) continue;
            int candidate_trace[MAX_THREADS];
            if (arg < 0) {
                for (int a = 0; a < active_trace_count; ++a)
                    candidate_trace[a] = -1;
            } else {
                for (int a = 0; a < active_trace_count; ++a) {
                    int b = active_trace[a];
                    candidate_trace[a] = (b <= p)
                        ? prev_trace[arg + 1][a]
                        : prev_heap[arg + 1].State;
                }
            }
            ndivide_generate_state_heap(score, i, next_heap, next_trace,
                                        candidate_trace, active_trace_count);
        }
#if ENABLE_BS_SPARSE_KERNEL
        bs_sparse_release_beam(prev_heap, total);
#endif

        for (int a = 0; a < active_trace_count;) {
            int b = active_trace[a];
            if (b > p || j != trace_next_check[b] || j > trace_last_check) {
                ++a;
                continue;
            }
            int total = (int)next_heap[0].Value;
            int common = -1;
            int converged = total > 0;
            for (int h = 1; h <= total; ++h) {
                int value = next_trace[h][a];
                if (h == 1) common = value;
                else if (value != common) {
                    converged = 0;
                    break;
                }
                if (value < 0 || value >= K_STATE) {
                    converged = 0;
                    break;
                }
            }
            if (converged) {
                vit->Ans[midpoint[b]] = common;
                --active_trace_count;
                for (int move = a; move < active_trace_count; ++move)
                    active_trace[move] = active_trace[move + 1];

                for (int h = 1; h <= total; ++h)
                    for (int move = a; move < active_trace_count; ++move)
                        next_trace[h][move] = next_trace[h][move + 1];
            } else {
                trace_next_check[b] += EARLY_CHECK_INTERVAL;
                ++a;
            }
        }
        cur = next;
    }

    score = shared_heap[cur][1].Value;
    arg = 0;
    for (int i = 1; i < BEAM_SEARCH_WIDTH; ++i) {
        if (shared_heap[cur][i + 1].Value > score) {
            arg = i;
            score = shared_heap[cur][i + 1].Value;
        }
    }
    int end_state = shared_heap[cur][arg + 1].State;
    if (end_state < 0 || end_state >= K_STATE) return CONNECT_FAILED;
    vit->Ans[R] = end_state;

    for (int a = 0; a < active_trace_count; ++a) {
        int i = active_trace[a];
        int state = trace[cur][arg + 1][a];
        if (state < 0 || state >= K_STATE) return CONNECT_FAILED;
        vit->Ans[midpoint[i]] = state;
    }
    return CONNECT_OK;
}

#include "flash_plus_task_scheduling.h"

static HOT_FUNCTION int boundary_heap_score_step(const element *prev_heap,
                                                  element *next_heap,
                                                  const ElementType *emission) {
    int any_reachable = 0;
    initial_heap_element(next_heap);
#if ENABLE_BS_SPARSE_KERNEL
    int total = (int)prev_heap[0].Value;
    bs_sparse_prepare_beam(prev_heap, total);
#endif
    for (int i = 0; i < K_STATE; ++i) {
        ElementType score;
        int reachable = 0;
        ElementType tmp = emission[i];
#if ENABLE_BS_SPARSE_KERNEL
        score = bs_sparse_best_score(prev_heap, total, i, tmp, &reachable);
#else
        score = ElementTypeNegMin;
#if A_LAYOUT_SELECTED == A_LAYOUT_TRANSPOSED
        const ElementType *a_row = vit->A[i];
#endif
        for (int k = 0; k < BeamSearchWidth; ++k) {
            int pre_state = prev_heap[k + 1].State;
            if (pre_state < 0 || pre_state >= K_STATE) continue;
#if A_LAYOUT_SELECTED == A_LAYOUT_TRANSPOSED
            ElementType candidate = tmp + prev_heap[k + 1].Value + a_row[pre_state];
#else
            ElementType candidate = tmp + prev_heap[k + 1].Value + vit->A[pre_state][i];
#endif
            if (candidate > score) {
                score = candidate;
                reachable = 1;
            }
        }
#endif
        if (!any_reachable && reachable) any_reachable = 1;
        generate_state_heap(score, i, next_heap, -1);
    }
#if ENABLE_BS_SPARSE_KERNEL
    bs_sparse_release_beam(prev_heap, total);
#endif
    return any_reachable;
}

static HOT_FUNCTION int boundary_heap_probe_step(const element *prev_heap,
                                                  element *next_heap,
                                                  const ElementType *emission) {
    int any_reachable = 0;
    initial_heap_element(next_heap);
#if ENABLE_BS_SPARSE_KERNEL
    int total = (int)prev_heap[0].Value;
    bs_sparse_prepare_beam(prev_heap, total);
#endif
    for (int i = 0; i < K_STATE; ++i) {
        ElementType score;
        int arg_max = -1;
        ElementType tmp = emission[i];
#if ENABLE_BS_SPARSE_KERNEL
        score = bs_sparse_best_transition(prev_heap, total, i, tmp, &arg_max);
#else
        score = ElementTypeNegMin;
#if A_LAYOUT_SELECTED == A_LAYOUT_TRANSPOSED
        const ElementType *a_row = vit->A[i];
#endif
        for (int k = 0; k < BeamSearchWidth; ++k) {
            int pre_state = prev_heap[k + 1].State;
            if (pre_state < 0 || pre_state >= K_STATE) continue;
#if A_LAYOUT_SELECTED == A_LAYOUT_TRANSPOSED
            ElementType candidate = tmp + prev_heap[k + 1].Value + a_row[pre_state];
#else
            ElementType candidate = tmp + prev_heap[k + 1].Value + vit->A[pre_state][i];
#endif
            if (candidate > score) {
                score = candidate;
                arg_max = k;
            }
        }
#endif
        if (!any_reachable && arg_max >= 0) any_reachable = 1;
        int trace = arg_max >= 0 ? prev_heap[arg_max + 1].T3_State : -1;
        generate_state_heap(score, i, next_heap, trace);
    }
#if ENABLE_BS_SPARSE_KERNEL
    bs_sparse_release_beam(prev_heap, total);
#endif
    return any_reachable;
}

static int boundary_heap_probe_status(const element *heap, int *common_state) {
    int total = (int)heap[0].Value;
    int first_trace = -1;
    int any_reachable = 0;
    int converged = 1;

    for (int i = 1; i <= total; ++i) {
        if (heap[i].State < 0 || heap[i].State >= K_STATE) continue;
        if (heap[i].Value == ElementTypeNegMin) {
#if !BOUNDARY_CONVERGENCE_REACHABLE_ONLY
            converged = 0;
#endif
            continue;
        }
        any_reachable = 1;
        int trace = heap[i].T3_State;
        if (trace < 0 || trace >= K_STATE) {
            return 0;
        } else if (first_trace < 0) {
            first_trace = trace;
        } else if (trace != first_trace) {
            return 0;
        }
    }

    if (!any_reachable) return -1;
    if (!converged || first_trace < 0) return 0;
    *common_state = first_trace;
    return 1;
}

static HOT_FUNCTION void run_boundary_task(UnifiedTask *task, int my_id,
                                            element H[2][BeamSearchWidth+1]) {
    int boundary_idx = task->boundary_idx;
    int target = boundaries[boundary_idx].target_idx;
    int probe_distance = boundary_probe_distance(boundary_idx);
    int base_probe_end = target + probe_distance;
    if (base_probe_end >= obserRouteLEN) base_probe_end = obserRouteLEN - 1;
    int probe_end = base_probe_end;
#if CONVERGENT_BOUNDED_LOCAL_RECOVERY && BOUNDARY_PROBE_BOUNDED
    if (probe_end < obserRouteLEN - 1) {
        long long extended = (long long)probe_end + BOUNDARY_PROBE_CONFIRM_STEPS;
        probe_end = extended < obserRouteLEN ? (int)extended : obserRouteLEN - 1;
    }
#endif
    if (probe_end >= obserRouteLEN) probe_end = obserRouteLEN - 1;

    int L = target - SW_WARM_UP;
    if (L < 0) L = 0;
    int T_obs = vit->Obroute[L];
    int cur = 0;
    initial_heap_element(H[0]);

    ElementType tmp;
    if (L == 0) {
        for (int i = 0; i < K_STATE; ++i) {
            tmp = vit->Pi[i] + vit->B[T_obs][i];
            generate_state_heap(tmp, i, H[0], -1);
        }
    } else {
        for (int i = 0; i < K_STATE; ++i) {
            tmp = vit->B[T_obs][i];
            generate_state_heap(tmp, i, H[0], -1);
        }
    }

    int current_idx = L + 1;
    int cancel_check_budget = 0;

    while (current_idx < target) {
        if (cancel_check_budget-- == 0) {
            if (atomic_load_explicit(&stop_requested, memory_order_acquire)) return;
            cancel_check_budget = BOUNDARY_CANCEL_CHECK_INTERVAL - 1;
        }
        T_obs = vit->Obroute[current_idx];
        int any_reachable = boundary_heap_score_step(
            H[cur], H[cur ^ 1], vit->B[T_obs]);
        cur ^= 1;
        if (!any_reachable) {
            publish_boundary_failure(boundary_idx);
            return;
        }
        current_idx++;
    }

    if (current_idx == target) {
        if (cancel_check_budget-- == 0) {
            if (atomic_load_explicit(&stop_requested, memory_order_acquire)) return;
            cancel_check_budget = BOUNDARY_CANCEL_CHECK_INTERVAL - 1;
        }
        T_obs = vit->Obroute[current_idx];
        int any_reachable = boundary_heap_score_step(
            H[cur], H[cur ^ 1], vit->B[T_obs]);
        cur ^= 1;
        if (!any_reachable) {
            publish_boundary_failure(boundary_idx);
            return;
        }
        int total = (int)H[cur][0].Value;
        for (int i = 1; i <= total; ++i) H[cur][i].T3_State = H[cur][i].State;
        current_idx++;
    } else {
        if (target > 0) {
            publish_boundary_failure(boundary_idx);
            return;
        }
        int total = (int)H[cur][0].Value;
        for (int i = 1; i <= total; ++i) H[cur][i].T3_State = H[cur][i].State;
    }

    if (target == obserRouteLEN - 1) {
        ElementType score = H[cur][1].Value;
        int arg_max = 0;
        for (int i = 1; i < BeamSearchWidth; ++i) {
            if (H[cur][i + 1].Value > score) {
                arg_max = i;
                score = H[cur][i + 1].Value;
            }
        }
        int best_state = H[cur][arg_max + 1].State;
        if (score != ElementTypeNegMin && best_state >= 0 && best_state < K_STATE) {
            vit->Ans[target] = best_state;
            publish_boundary_result(boundary_idx, my_id);
            return;
        }
        publish_boundary_failure(boundary_idx);
        return;
    }

    while (current_idx <= probe_end) {
        if (cancel_check_budget-- == 0) {
            if (atomic_load_explicit(&stop_requested, memory_order_acquire)) return;
            cancel_check_budget = BOUNDARY_CANCEL_CHECK_INTERVAL - 1;
        }
        T_obs = vit->Obroute[current_idx];
        int any_reachable = boundary_heap_probe_step(
            H[cur], H[cur ^ 1], vit->B[T_obs]);
        cur ^= 1;
        if (!any_reachable) {
            publish_boundary_failure(boundary_idx);
            return;
        }
        int converged_state = -1;
        int step_status = boundary_heap_probe_status(H[cur], &converged_state);

        if (step_status > 0
        ) {
            vit->Ans[target] = converged_state;
            publish_boundary_result(boundary_idx, my_id);
            return;
        }
        current_idx++;
    }

    publish_boundary_failure(boundary_idx);
}

static HOT_FUNCTION void run_work_task(UnifiedTask *task, int my_id, element H[2][BeamSearchWidth+1]) {
    int L = task->L;
    int R = task->R;
    int segment_idx = task->segment_idx;
    int root_segment_idx = task->root_segment_idx;
    IntervalConnectivity connectivity = task->connectivity;
    unsigned task_flags = task->flags;

    if (root_segment_idx >= 0 &&
        atomic_load_explicit(&segments[root_segment_idx].status,
                             memory_order_acquire) == SEGMENT_FAILED) {
        return;
    }

    while (R >= L && !atomic_load_explicit(&stop_requested, memory_order_acquire)) {
        if (L > 0) {
            int left_state = vit->Ans[L - 1];
            if (left_state < 0 || left_state >= K_STATE) {
                mark_root_segment_failed(root_segment_idx,
                                         SEGMENT_FAILURE_INVALID_LEFT, L, R);
                return;
            }
        }
        if (!(L == 0 && R == obserRouteLEN - 1)) {
            int right_state = vit->Ans[R];
            if (right_state < 0 || right_state >= K_STATE) {
                mark_root_segment_failed(root_segment_idx,
                                         SEGMENT_FAILURE_INVALID_RIGHT, L, R);
                return;
            }
        }

        int mid = (L + R) >> 1;
        int task_len = R - L + 1;
        int is_full_range = (L == 0 && R == obserRouteLEN - 1);
        int allow_early_converge = !is_full_range &&
            task_len >= EARLY_WORK_MIN_LEN &&
            (connectivity == INTERVAL_CONNECTED || task_len >= RIGHT_FIRST_MIN_LEN);
        WorkConnectStatus status;
        if (allow_early_converge) {
            status = nvviter_converge_checked_status(L, R, mid, H
                                                      );
        } else {
            status = nvviter_checked(L, R, mid, H) ? WORK_CONNECT_FULL_OK : WORK_CONNECT_FAILED;
        }
        if (status == WORK_CONNECT_FAILED) {
            mark_root_segment_failed(
                root_segment_idx,
                segment_idx >= 0 ? SEGMENT_FAILURE_ROOT_CONNECT
                                 : SEGMENT_FAILURE_DEEP_CONNECT,
                L, R);
            return;
        }
        if (segment_idx >= 0) {
            if (root_segment_idx < 0) {
                atomic_store_explicit(&segments[segment_idx].status,
                                      SEGMENT_DONE, memory_order_release);
            } else if (status == WORK_CONNECT_EARLY_OK) {
                int expected = SEGMENT_RUNNING;
                atomic_compare_exchange_strong_explicit(
                    &segments[segment_idx].status, &expected,
                    SEGMENT_PROVISIONAL, memory_order_acq_rel,
                    memory_order_acquire);
            }
            segment_idx = -1;
        }

        if (R <= L + 1) return;

        if (status == WORK_CONNECT_EARLY_OK &&
            connectivity == INTERVAL_UNVERIFIED &&
            task_len >= RIGHT_FIRST_MIN_LEN) {
            if (L <= mid) {
                enqueue_root_work_task(my_id, L, mid, INTERVAL_CONNECTED,
                                       root_segment_idx, task_flags);
            }
            L = mid + 1;
            connectivity = INTERVAL_UNVERIFIED;
            continue;
        }

        if (R > mid + 1) {
            enqueue_root_work_task(my_id, mid + 1, R, INTERVAL_CONNECTED,
                                   root_segment_idx, task_flags);
        }
        R = mid;
        connectivity = INTERVAL_CONNECTED;
    }
}

static void run_startup_tasks_for_worker(int my_id, element H[2][BeamSearchWidth+1]) {
    if (startup_mode == STARTUP_BOUNDARIES) {
        for (int idx = my_id; idx < boundary_count; idx += MAX_THREADS) {
            UnifiedTask task = {0};
            task.boundary_idx = idx;
            if (!atomic_load_explicit(&stop_requested, memory_order_acquire)) {
                run_boundary_task(&task, my_id, H);
            }
            finish_task();
        }
        return;
    }

    if (startup_mode == STARTUP_WHOLE_RANGE) {
        if (my_id == 0) {
            UnifiedTask task = {0};
            task.boundary_idx = -1;
            task.segment_idx = -1;
            task.root_segment_idx = -1;
            task.L = 0;
            task.R = obserRouteLEN - 1;
            task.connectivity = INTERVAL_UNVERIFIED;
            task.flags = 0;
            if (!atomic_load_explicit(&stop_requested, memory_order_acquire)) {
                run_work_task(&task, my_id, H);
            }
            finish_task();
        }
        return;
    }

    if (startup_mode == STARTUP_SEGMENTS) {
        for (int idx = my_id; idx < segment_count; idx += MAX_THREADS) {
            UnifiedTask task = {0};
            task.boundary_idx = -1;
            task.segment_idx = idx;
            task.root_segment_idx = -1;
            task.L = segment_left(idx);
            task.R = segment_right(idx);
            task.connectivity = INTERVAL_UNVERIFIED;
            task.flags = TASK_FLAG_RECOVERY_TASK;
            if (!atomic_load_explicit(&stop_requested, memory_order_acquire)) {
                run_work_task(&task, my_id, H);
            }
            finish_task();
        }
    }
}

#define CONVERGENT_WORKSPACE_PARAMETERS element H[2][BeamSearchWidth + 1]
#define CONVERGENT_WORKSPACE_ARGUMENTS H
#define CONVERGENT_WORKSPACE_DECLARATION element H[2][BeamSearchWidth + 1]
#include "flash_plus_worker_runtime.h"

#if ENABLE_ADAPTIVE_RECOVERY
#include "flash_plus_adaptive_interval_recovery.h"
#endif

static int sequential_redivide_boundaries(void) {
    if (boundary_count <= 1) return CONNECT_FAILED;

    int midpoint[MAX_THREADS];
    for (int i = 0; i + 1 < boundary_count; ++i) midpoint[i] = boundaries[i].target_idx;

    int status = nvviter_ndivide_checked(0, obserRouteLEN - 1, boundary_count, midpoint);
    if (status != CONNECT_OK) return CONNECT_FAILED;

    for (int i = 0; i < boundary_count; ++i) {
        int state = vit->Ans[boundaries[i].target_idx];
        if (state < 0 || state >= K_STATE) return CONNECT_FAILED;
        atomic_store_explicit(&boundaries[i].status, BOUNDARY_READY, memory_order_release);
    }
    return CONNECT_OK;
}

static void mark_all_segments_enqueued_after_redivide(void) {
    for (int i = 0; i < segment_count; ++i)
        atomic_store_explicit(&segments[i].status, SEGMENT_ENQUEUED, memory_order_release);
}

static int rerun_segments_after_redivide(void) {
    task_queue_mode = TASK_QUEUE_RECOVERY;
    reset_task_runtime();
    mark_all_segments_enqueued_after_redivide();
    startup_mode = STARTUP_SEGMENTS;
    atomic_store_explicit(&outstanding_tasks, segment_count, memory_order_release);
    start_and_join_workers();
    startup_mode = STARTUP_NONE;
    finalize_completed_root_segments();
    return has_boundary_or_segment_failure() ? CONNECT_FAILED : CONNECT_OK;
}

static void calc(void) {
    int N = MAX_THREADS;
    for (int i = 0; i < obserRouteLEN; ++i) vit->Ans[i] = -1;
    for (int i = 0; i < MAX_THREADS; i++) {
        workers[i].thread_id = i;
    }
    task_queue_mode = TASK_QUEUE_NORMAL;
    reset_task_runtime();

    int has_unified_boundaries = 0;
    if ((N > 2 || (N == 2 && ENABLE_P2_WINDOW_INIT)) &&
        obserRouteLEN >= (N << 1)) {
        int midpoint[N];
        int gap_length = (obserRouteLEN - 1) / N;
        int gap_extra = (obserRouteLEN - 1) % N;
        midpoint[0] = gap_length;
        if (gap_extra) { --gap_extra; ++midpoint[0]; }
        for (int i = 1; i + 1 < N; ++i) {
            midpoint[i] = midpoint[i - 1] + gap_length;
            if (gap_extra) { --gap_extra; ++midpoint[i]; }
        }
        midpoint[N - 1] = obserRouteLEN - 1;

        has_unified_boundaries = 1;
        init_boundaries_and_segments(midpoint, N);
#if CONVERGENT_SELECTED_PLAN == CONVERGENT_PLAN_DIRECT

        if (sequential_redivide_boundaries() != CONNECT_OK) {
            fprintf(stderr,
                    "[Error] Direct Beam Search N-divide failed; BeamSearchWidth=%d is too small to produce a valid path.\n",
                    BeamSearchWidth);
            exit(1);
        }
        if (rerun_segments_after_redivide() != CONNECT_OK) {
            fprintf(stderr,
                    "[Error] Direct Beam Search segments failed; BeamSearchWidth=%d is too small to produce a valid path.\n",
                    BeamSearchWidth);
            exit(1);
        }
        shutdown_worker_pool();
        return;
#else

        startup_mode = STARTUP_BOUNDARIES;
        atomic_store_explicit(&outstanding_tasks, boundary_count, memory_order_release);
#endif
    } else {

        boundary_count = 0;
        segment_count = 0;
        startup_mode = STARTUP_WHOLE_RANGE;
        atomic_store_explicit(&outstanding_tasks, 1, memory_order_release);
    }

    start_and_join_workers();
    startup_mode = STARTUP_NONE;
    finalize_completed_root_segments();

    int first_run_failed = has_boundary_or_segment_failure();

#if ENABLE_ADAPTIVE_RECOVERY
    if (has_unified_boundaries && first_run_failed &&
        run_bounded_local_recovery() == CONNECT_OK) {
        first_run_failed = has_boundary_or_segment_failure();
    }
#endif

    if (has_unified_boundaries && first_run_failed) {
        run_recovery_decision = RECOVERY_DECISION_GLOBAL_UNATTRIBUTED;
        if (sequential_redivide_boundaries() != CONNECT_OK) {
            fprintf(stderr,
                    "[Error] Beam Search recovery failed; BeamSearchWidth=%d is too small to produce a valid path.\n",
                    BeamSearchWidth);
            exit(1);
        }
        if (rerun_segments_after_redivide() != CONNECT_OK) {
            fprintf(stderr,
                    "[Error] Beam Search recovery failed; BeamSearchWidth=%d is too small to produce a valid path.\n",
                    BeamSearchWidth);
            exit(1);
        }
    } else if (!has_unified_boundaries && first_run_failed) {
        fprintf(stderr,
                "[Error] Whole-range Beam Search failed; BeamSearchWidth=%d is too small to produce a valid path.\n",
                BeamSearchWidth);
        exit(1);
    }

    shutdown_worker_pool();

}

#define ELEMENT_LOGICAL_MEMORY \
    (LOGICAL_BYTES(1, ElementType) + 2LL * LOGICAL_BYTES(1, int))
#define CONVERGENT_ONE_WORKER_SCRATCH_MEMORY \
    (2LL * (BeamSearchWidth + 1) * ELEMENT_LOGICAL_MEMORY)

#define CONVERGENT_REDIVIDE_CORE_MEMORY \
    (2LL * (BeamSearchWidth + 1) * ELEMENT_LOGICAL_MEMORY \
     + 2LL * LOGICAL_BYTES((long long)MAX_THREADS \
                           * (BeamSearchWidth + 1), int) \
     + 6LL * LOGICAL_BYTES(MAX_THREADS, int))
#include "flash_plus_workspace_memory.h"
#undef CONVERGENT_REDIVIDE_CORE_MEMORY
#undef CONVERGENT_ONE_WORKER_SCRATCH_MEMORY
#undef ELEMENT_LOGICAL_MEMORY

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
    model_apply_prelog(model);
    struct timespec started, ended;
    clock_gettime(CLOCK_MONOTONIC, &started);
    calc();
    clock_gettime(CLOCK_MONOTONIC, &ended);
    double elapsed = (ended.tv_sec - started.tv_sec)
                   + (ended.tv_nsec - started.tv_nsec) * 1e-9;
    elapsed += model_log_preprocess_time;
    printf("time: %.9f\n", elapsed);
    printf("memory: %lld\n", (long long)calculate_memory());
    print_ans(model);
    delete_vit(model);
    return 0;
}
