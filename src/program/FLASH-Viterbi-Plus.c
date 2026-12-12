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

#ifndef ENABLE_MODEL_PRELOG
#define ENABLE_MODEL_PRELOG 1
#endif
#if ENABLE_MODEL_PRELOG != 0 && ENABLE_MODEL_PRELOG != 1
#error "ENABLE_MODEL_PRELOG must be 0 or 1"
#endif
#if ENABLE_MODEL_PRELOG
#define MODEL_SCORE(value) (value)
#else
#define MODEL_SCORE(value) \
    ((value) > 0.0 ? log(value) : ElementTypeNegMin)
#endif

#ifndef ENABLE_PRELOG_SPARSE
#define ENABLE_PRELOG_SPARSE ENABLE_MODEL_PRELOG
#endif
#ifndef ENABLE_ADAPTIVE_A_STORE
#define ENABLE_ADAPTIVE_A_STORE ENABLE_PRELOG_SPARSE
#endif

#include "flash_plus_transition_config.h"

const char data_path[] = DATA_PATH_LITERAL;
const char data_suffix[] = DATA_SUFFIX_LITERAL;

#include "flash_plus_data_layout.h"
#include "flash_plus_runtime_state.h"
#include "flash_plus_work_stealing_deque.h"
#include "flash_plus_sparse_transition_store.h"
#include "flash_plus_model_io.h"

static __attribute__((always_inline)) inline ElementType
best_transition_score(const ElementType *prev_score, int current,
                      ElementType emission_score) {
    if (emission_score <= ElementTypeNegMin) return ElementTypeNegMin;
    ElementType score = ElementTypeNegMin;
#if ENABLE_ADAPTIVE_A_STORE
    if (vit->use_sparse_transition_kernel) {
        uint32_t begin = vit->a_sparse_offsets[current];
        uint32_t end = vit->a_sparse_offsets[current + 1];
#if !ENABLE_SPARSE_BITMAP_COLUMNS
        for (uint32_t q = begin; q < end; ++q) {
            int previous = vit->a_sparse_previous[q];
            ElementType candidate = emission_score + prev_score[previous]
                                  + vit->a_sparse_values[q];
            if (candidate > score) score = candidate;
        }
        return score;
#else
        if (vit->a_bitmap_column_count == 0) {
            for (uint32_t q = begin; q < end; ++q) {
                int previous = vit->a_sparse_previous[q];
                ElementType candidate = emission_score + prev_score[previous]
                                      + vit->a_sparse_values[q];
                if (candidate > score) score = candidate;
            }
            return score;
        }
        uint32_t key = vit->a_sparse_key_offsets[current];
        if (vit->a_sparse_column_kind[current] == SPARSE_COLUMN_LIST) {
            for (uint32_t q = begin; q < end; ++q, ++key) {
                int previous = vit->a_sparse_previous[key];
                ElementType candidate = emission_score + prev_score[previous]
                                      + vit->a_sparse_values[q];
                if (candidate > score) score = candidate;
            }
        } else {
            uint32_t q = begin;
            for (uint32_t w = 0; w < SPARSE_BITMAP_WORDS; ++w) {
                uint64_t bits = vit->a_sparse_bitmap[key + w];
                while (bits) {
                    uint32_t bit = (uint32_t)__builtin_ctzll(bits);
                    int previous = (int)(w * SPARSE_BITMAP_WORD_BITS + bit);
                    ElementType candidate = emission_score + prev_score[previous]
                                          + vit->a_sparse_values[q++];
                    if (candidate > score) score = candidate;
                    bits &= bits - 1ULL;
                }
            }
        }
        return score;
#endif
    }
#endif
    CACHE_A_CURRENT_ROW(a_row, current);
    for (int previous = 0; previous < K_STATE; ++previous) {
        ElementType candidate = emission_score + prev_score[previous]
                              + A_CACHED_CURRENT(a_row, previous, current);
        if (candidate > score) score = candidate;
    }
    return score;
}

static __attribute__((always_inline)) inline ElementType
best_transition_with_arg(const ElementType *prev_score, int current,
                         ElementType emission_score, int *arg_max) {
    ElementType score = ElementTypeNegMin;
    int arg = -1;
    if (emission_score <= ElementTypeNegMin) {
        *arg_max = -1;
        return score;
    }
#if ENABLE_ADAPTIVE_A_STORE
    if (vit->use_sparse_transition_kernel) {
        uint32_t begin = vit->a_sparse_offsets[current];
        uint32_t end = vit->a_sparse_offsets[current + 1];
#if !ENABLE_SPARSE_BITMAP_COLUMNS
        for (uint32_t q = begin; q < end; ++q) {
            int previous = vit->a_sparse_previous[q];
            ElementType candidate = emission_score + prev_score[previous]
                                  + vit->a_sparse_values[q];
            if (candidate > score) arg = previous, score = candidate;
        }
        *arg_max = arg;
        return score;
#else
        if (vit->a_bitmap_column_count == 0) {
            for (uint32_t q = begin; q < end; ++q) {
                int previous = vit->a_sparse_previous[q];
                ElementType candidate = emission_score + prev_score[previous]
                                      + vit->a_sparse_values[q];
                if (candidate > score) arg = previous, score = candidate;
            }
            *arg_max = arg;
            return score;
        }
        uint32_t key = vit->a_sparse_key_offsets[current];
        if (vit->a_sparse_column_kind[current] == SPARSE_COLUMN_LIST) {
            for (uint32_t q = begin; q < end; ++q, ++key) {
                int previous = vit->a_sparse_previous[key];
                ElementType candidate = emission_score + prev_score[previous]
                                      + vit->a_sparse_values[q];
                if (candidate > score) arg = previous, score = candidate;
            }
        } else {
            uint32_t q = begin;
            for (uint32_t w = 0; w < SPARSE_BITMAP_WORDS; ++w) {
                uint64_t bits = vit->a_sparse_bitmap[key + w];
                while (bits) {
                    uint32_t bit = (uint32_t)__builtin_ctzll(bits);
                    int previous = (int)(w * SPARSE_BITMAP_WORD_BITS + bit);
                    ElementType candidate = emission_score + prev_score[previous]
                                          + vit->a_sparse_values[q++];
                    if (candidate > score) arg = previous, score = candidate;
                    bits &= bits - 1ULL;
                }
            }
        }
        *arg_max = arg;
        return score;
#endif
    }
#endif
    CACHE_A_CURRENT_ROW(a_row, current);
    for (int previous = 0; previous < K_STATE; ++previous) {
        ElementType candidate = emission_score + prev_score[previous]
                              + A_CACHED_CURRENT(a_row, previous, current);
        if (candidate > score) arg = previous, score = candidate;
    }
    *arg_max = arg;
    return score;
}

static HOT_FUNCTION int nvviter_checked(int L, int R, int midpoint, ElementType T1[2][K_STATE], int T2[2][K_STATE]) {
    int T = vit->Obroute[L];
    if (L == 0) {
        for (register int i = 0; i < K_STATE; ++i)
            T1[0][i] = MODEL_SCORE(vit->Pi[i]) + MODEL_SCORE(vit->B[T][i]);
    } else {
        register int state = vit->Ans[L - 1];
        for (register int i = 0; i < K_STATE; ++i) {
            T1[0][i] = transition_score_at(vit, state, i)
                      + MODEL_SCORE(vit->B[T][i]);
            T2[0][i] = state;
        }
    }
    if (L == R) {
        int fixed_state = vit->Ans[L];
        if (fixed_state >= 0) {
            if (fixed_state >= K_STATE ||
                T1[0][fixed_state] == ElementTypeNegMin ||
                !isfinite(T1[0][fixed_state]))
                return CONNECT_FAILED;
            return CONNECT_OK;
        }

        ElementType best_score = T1[0][0];
        int best_state = 0;
        for (register int i = 1; i < K_STATE; ++i) {
            if (T1[0][i] > best_score) best_state = i, best_score = T1[0][i];
        }
        if (best_score == ElementTypeNegMin || !isfinite(best_score) ||
            best_state < 0 || best_state >= K_STATE)
            return CONNECT_FAILED;
        vit->Ans[L] = best_state;
        return CONNECT_OK;
    }

    register ElementType score;
    int arg;
    register int cur = 0;
    for (register int j = L + 1; j <= R; ++j) {
        T = vit->Obroute[j];
        ElementType *prev_score = T1[cur];
        ElementType *next_score = T1[cur ^ 1];
        int *prev_trace = T2[cur];
        int *next_trace = T2[cur ^ 1];
        const ElementType *emission = vit->B[T];
        for (register int i = 0; i < K_STATE; ++i) {
            score = best_transition_with_arg(
                prev_score, i, MODEL_SCORE(emission[i]), &arg);
            next_score[i] = score;
            next_trace[i] = arg >= 0
                ? (j > midpoint + 1 ? prev_trace[arg] : arg)
                : -1;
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

static WorkConnectStatus finish_midpoint_from_known_right(int L, int R, int midpoint,
                                                          int cur,
                                                          ElementType T1[2][K_STATE],
                                                          int T2[2][K_STATE]) {
    int status = CONNECT_OK;
    int arg = vit->Ans[R];
    ElementType score;

    if (L == 0 && R == obserRouteLEN - 1) {
        score = T1[cur][0];
        arg = 0;
        for (int i = 1; i < K_STATE; ++i) {
            if (T1[cur][i] > score) {
                arg = i;
                score = T1[cur][i];
            }
        }
        vit->Ans[R] = arg;
    }

    if (arg < 0 || arg >= K_STATE || T1[cur][arg] == ElementTypeNegMin) {
        status = CONNECT_FAILED;
        score = T1[cur][0];
        arg = 0;
        for (int i = 1; i < K_STATE; ++i) {
            if (T1[cur][i] > score) {
                arg = i;
                score = T1[cur][i];
            }
        }
    }

    int mid_state = T2[cur][arg];
    if (mid_state < 0 || mid_state >= K_STATE) {
        status = CONNECT_FAILED;
        mid_state = arg;
    }
    vit->Ans[midpoint] = mid_state;
    return (status == CONNECT_OK) ? WORK_CONNECT_FULL_OK : WORK_CONNECT_FAILED;
}

static HOT_FUNCTION WorkConnectStatus nvviter_converge_checked_status(int L, int R, int midpoint,
                                                         ElementType T1[2][K_STATE],
                                                         int T2[2][K_STATE]
                                                         ) {
    int full_range = (L == 0 && R == obserRouteLEN - 1);
    if (midpoint < L || midpoint >= R) {
        return nvviter_checked(L, R, midpoint, T1, T2) ? WORK_CONNECT_FULL_OK : WORK_CONNECT_FAILED;
    }

    int T = vit->Obroute[L];
    if (L == 0) {
        for (int i = 0; i < K_STATE; ++i)
            T1[0][i] = MODEL_SCORE(vit->Pi[i]) + MODEL_SCORE(vit->B[T][i]);
    } else {
        int state = vit->Ans[L - 1];
        if (state < 0 || state >= K_STATE) return WORK_CONNECT_FAILED;
        for (int i = 0; i < K_STATE; ++i)
            T1[0][i] = transition_score_at(vit, state, i)
                      + MODEL_SCORE(vit->B[T][i]);
    }
    int cur = 0;

    for (int j = L + 1; j < midpoint; ++j) {
        T = vit->Obroute[j];
        int next = cur ^ 1;
        const ElementType *prev_score = T1[cur];
        ElementType *next_score = T1[next];
        const ElementType *emission = vit->B[T];
        for (int i = 0; i < K_STATE; ++i) {
            next_score[i] = best_transition_score(
                prev_score, i, MODEL_SCORE(emission[i]));
        }
        cur = next;
    }

    if (midpoint == L) {
        for (int i = 0; i < K_STATE; ++i) T2[cur][i] = i;
    } else {
        T = vit->Obroute[midpoint];
        int next = cur ^ 1;
        const ElementType *prev_score = T1[cur];
        ElementType *next_score = T1[next];
        int *next_trace = T2[next];
        const ElementType *emission = vit->B[T];
        for (int i = 0; i < K_STATE; ++i) {
            next_score[i] = best_transition_score(
                prev_score, i, MODEL_SCORE(emission[i]));
            next_trace[i] = i;
        }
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
        const ElementType *prev_score = T1[cur];
        ElementType *next_score = T1[next];
        const int *prev_trace = T2[cur];
        int *next_trace = T2[next];
        const ElementType *emission = vit->B[T];
        for (int i = 0; i < K_STATE; ++i) {
            int arg = -1;
            ElementType score = best_transition_with_arg(
                prev_score, i, MODEL_SCORE(emission[i]), &arg);
            next_score[i] = score;
            int trace_value = (arg >= 0) ? prev_trace[arg] : -1;
            next_trace[i] = trace_value;

            if (check_this && converged) {
                if (i == 0) {
                    converged_state = trace_value;
                    if (converged_state < 0 || converged_state >= K_STATE) converged = 0;
                } else if (converged && trace_value != converged_state) {
                    converged = 0;
                }
            }
        }
        cur = next;

        if (check_this && converged) {
            vit->Ans[midpoint] = converged_state;
            return WORK_CONNECT_EARLY_OK;
        }
        if (check_this) next_check_j += EARLY_CHECK_INTERVAL;
    }

    return finish_midpoint_from_known_right(L, R, midpoint, cur, T1, T2);
}

static HOT_FUNCTION int nvviter_ndivide_checked(int L, int R, int N, int *midpoint,
                                   ElementType T1[2][K_STATE],
                                   int trace[2][MAX_THREADS][K_STATE]) {
    if (N <= 0 || N > MAX_THREADS) return CONNECT_FAILED;
    for (int i = 0; i < N; ++i) {
        if (midpoint[i] < L || midpoint[i] > R) return CONNECT_FAILED;
    }

    unsigned char trace_resolved[MAX_THREADS] = {0};
    unsigned char trace_check[MAX_THREADS] = {0};
    unsigned char trace_converged[MAX_THREADS] = {0};
    int trace_next_check[MAX_THREADS];
    int trace_common[MAX_THREADS];
    int trace_reachable[MAX_THREADS];
    int active_trace[MAX_THREADS];
    int active_trace_count = 0;
    int trace_last_check = R - EARLY_MIN_SAVED_STEPS;
    for (int b = 0; b < N; ++b)
        trace_next_check[b] = midpoint[b] + EARLY_CHECK_START_GAP;

    int T = vit->Obroute[L];
    if (L == 0) {
        for (int i = 0; i < K_STATE; ++i)
            T1[0][i] = MODEL_SCORE(vit->Pi[i]) + MODEL_SCORE(vit->B[T][i]);
    } else {
        int state = vit->Ans[L - 1];
        if (state < 0 || state >= K_STATE) return CONNECT_FAILED;
        for (int i = 0; i < K_STATE; ++i)
            T1[0][i] = transition_score_at(vit, state, i)
                      + MODEL_SCORE(vit->B[T][i]);
    }

    for (int b = 0; b < N && midpoint[b] == L; ++b) {
        active_trace[active_trace_count++] = b;
        for (int i = 0; i < K_STATE; ++i) trace[0][b][i] = i;
    }

    int cur = 0;
    for (int j = L + 1; j <= R; ++j) {
        T = vit->Obroute[j];
        int next = cur ^ 1;
        const ElementType *prev_score = T1[cur];
        ElementType *next_score = T1[next];
        const ElementType *emission = vit->B[T];
        for (int b = 0; b < N; ++b) {
            if (midpoint[b] == j)
                active_trace[active_trace_count++] = b;
        }
        int any_trace_check = 0;
        for (int a = 0; a < active_trace_count; ++a) {
            int b = active_trace[a];
            trace_check[b] = j == trace_next_check[b]
                          && j <= trace_last_check;
            if (trace_check[b]) {
                any_trace_check = 1;
                trace_converged[b] = 1;
                trace_common[b] = -1;
                trace_reachable[b] = 0;
            }
        }
        for (int i = 0; i < K_STATE; ++i) {
            int arg = -1;
            ElementType score = best_transition_with_arg(
                prev_score, i, MODEL_SCORE(emission[i]), &arg);
            next_score[i] = score;
            for (int a = 0; a < active_trace_count; ++a) {
                int b = active_trace[a];
                int value = (j == midpoint[b]) ? i
                    : ((arg >= 0) ? trace[cur][b][arg] : -1);
                trace[next][b][i] = value;
                if (any_trace_check && trace_check[b] &&
                    trace_converged[b] && score != ElementTypeNegMin) {
                    if (!trace_reachable[b]) trace_common[b] = value;
                    else if (value != trace_common[b]) trace_converged[b] = 0;
                    if (value < 0 || value >= K_STATE)
                        trace_converged[b] = 0;
                    trace_reachable[b] = 1;
                }
            }
        }
        for (int a = 0; a < active_trace_count;) {
            int b = active_trace[a];
            if (!trace_check[b]) {
                ++a;
                continue;
            }
            if (trace_converged[b] && trace_reachable[b]) {
                trace_resolved[b] = 1;
                vit->Ans[midpoint[b]] = trace_common[b];
                --active_trace_count;
                for (int move = a; move < active_trace_count; ++move)
                    active_trace[move] = active_trace[move + 1];
                continue;
            }
            trace_next_check[b] += EARLY_CHECK_INTERVAL;
            ++a;
        }
        cur = next;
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
        if (trace_resolved[b]) continue;
        int state = (midpoint[b] == R) ? arg : trace[cur][b][arg];
        if (state < 0 || state >= K_STATE) return CONNECT_FAILED;
        vit->Ans[midpoint[b]] = state;
    }
    return CONNECT_OK;
}

#include "flash_plus_task_scheduling.h"

static HOT_FUNCTION void run_work_task(UnifiedTask *task, int my_id, ElementType T1[2][K_STATE], int T2[2][K_STATE]) {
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
        int allow_early_converge =
            !is_full_range &&
            task_len >= EARLY_WORK_MIN_LEN &&
            (connectivity == INTERVAL_CONNECTED || task_len >= RIGHT_FIRST_MIN_LEN);
        WorkConnectStatus status;
        if (allow_early_converge) {
            status = nvviter_converge_checked_status(L, R, mid, T1, T2
                                                      );
        } else {
            status = nvviter_checked(L, R, mid, T1, T2) ? WORK_CONNECT_FULL_OK : WORK_CONNECT_FAILED;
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

static HOT_FUNCTION int boundary_score_step(const ElementType *prev_score,
                                             ElementType *next_score,
                                             const ElementType *emission) {
    int any_reachable = 0;
    for (int i = 0; i < K_STATE; ++i) {
        int arg_max = -1;
        ElementType score = best_transition_with_arg(
            prev_score, i, MODEL_SCORE(emission[i]), &arg_max);
        next_score[i] = score;
        if (!any_reachable && arg_max >= 0)
            any_reachable = 1;
    }
    return any_reachable;
}

static __attribute__((cold, noinline)) int boundary_sparse_probe_status(
        const ElementType *score, const int *trace, int *common_state) {
    int first_trace = -1;
    int converged = 1;
    int any_reachable = 0;

    for (int i = 0; i < K_STATE; ++i) {
        if (score[i] == ElementTypeNegMin) {
#if !BOUNDARY_CONVERGENCE_REACHABLE_ONLY
            converged = 0;
#endif
            continue;
        }
        any_reachable = 1;
        int state = trace[i];
        if (state < 0 || state >= K_STATE) {
            converged = 0;
        } else if (first_trace < 0) {
            first_trace = state;
        } else if (state != first_trace) {
            converged = 0;
        }
    }

    if (!any_reachable) return -1;
    if (!converged || first_trace < 0) return 0;
    *common_state = first_trace;
    return 1;
}

static HOT_FUNCTION int boundary_probe_step(const ElementType *prev_score,
                                             ElementType *next_score,
                                             const int *prev_trace,
                                             int *next_trace,
                                             const ElementType *emission,
                                             int *common_state) {
    int all_reachable = 1;
    int converged = 1;
    int converged_state = -1;

    for (int i = 0; i < K_STATE; ++i) {
        int arg_max = -1;
        ElementType score = best_transition_with_arg(
            prev_score, i, MODEL_SCORE(emission[i]), &arg_max);
        next_score[i] = score;
        int trace = arg_max >= 0 ? prev_trace[arg_max] : -1;
        next_trace[i] = trace;
        if (arg_max < 0) all_reachable = 0;
        if (converged) {
            if (i == 0) {
                converged_state = trace;
                if (trace < 0 || trace >= K_STATE) converged = 0;
            } else if (trace != converged_state) {
                converged = 0;
            }
        }
    }

    if (__builtin_expect(all_reachable, 1)) {
        if (!converged) return 0;
        *common_state = converged_state;
        return 1;
    }
    return boundary_sparse_probe_status(next_score, next_trace, common_state);
}

static HOT_FUNCTION void run_boundary_task(UnifiedTask *task, int my_id,
                                            ElementType T1[2][K_STATE],
                                            int T2[2][K_STATE]) {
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
    if (L == 0) {
        for (int i = 0; i < K_STATE; ++i)
            T1[0][i] = MODEL_SCORE(vit->Pi[i])
                     + MODEL_SCORE(vit->B[T_obs][i]);
    } else {
        for (int i = 0; i < K_STATE; ++i)
            T1[0][i] = MODEL_SCORE(vit->B[T_obs][i]);
    }

    int cur = 0;
    int current_idx = L + 1;
    int cancel_check_budget = 0;

    while (current_idx < target) {
        if (cancel_check_budget-- == 0) {
            if (atomic_load_explicit(&stop_requested, memory_order_acquire)) return;
            cancel_check_budget = BOUNDARY_CANCEL_CHECK_INTERVAL - 1;
        }
        T_obs = vit->Obroute[current_idx];
        ElementType *prev_score = T1[cur];
        ElementType *next_score = T1[cur ^ 1];
        const ElementType *emission = vit->B[T_obs];
        int any_reachable = boundary_score_step(prev_score, next_score, emission);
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
        int any_reachable = boundary_score_step(T1[cur], T1[cur ^ 1],
                                                vit->B[T_obs]);
        for (int i = 0; i < K_STATE; ++i) T2[cur ^ 1][i] = i;
        cur ^= 1;
        if (!any_reachable) {
            publish_boundary_failure(boundary_idx);
            return;
        }
        current_idx++;
    } else {

        if (target > 0) {
            publish_boundary_failure(boundary_idx);
            return;
        }
        for (int i = 0; i < K_STATE; ++i) T2[cur][i] = i;
    }

    if (target == obserRouteLEN - 1) {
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
        int converged_state = -1;
        int step_status = boundary_probe_step(T1[cur], T1[cur ^ 1],
                                              T2[cur], T2[cur ^ 1],
                                              vit->B[T_obs], &converged_state);
        cur ^= 1;
        if (step_status < 0) {
            publish_boundary_failure(boundary_idx);
            return;
        }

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

static void run_startup_tasks_for_worker(int my_id, ElementType T1[2][K_STATE], int T2[2][K_STATE]) {
    if (startup_mode == STARTUP_BOUNDARIES) {
        for (int idx = my_id; idx < boundary_count; idx += MAX_THREADS) {
            UnifiedTask task = {0};
            task.boundary_idx = idx;
            if (!atomic_load_explicit(&stop_requested, memory_order_acquire)) {
                run_boundary_task(&task, my_id, T1, T2);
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
                run_work_task(&task, my_id, T1, T2);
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
                run_work_task(&task, my_id, T1, T2);
            }
            finish_task();
        }
    }
}

#define CONVERGENT_WORKSPACE_PARAMETERS \
    ElementType T1[2][K_STATE], int T2[2][K_STATE]
#define CONVERGENT_WORKSPACE_ARGUMENTS T1, T2
#define CONVERGENT_WORKSPACE_DECLARATION \
    ElementType T1[2][K_STATE]; int T2[2][K_STATE]
#include "flash_plus_worker_runtime.h"

#if ENABLE_ADAPTIVE_RECOVERY
#include "flash_plus_adaptive_interval_recovery.h"
#endif

static int sequential_redivide_boundaries(void) {
    if (boundary_count <= 0) return CONNECT_FAILED;

    ElementType T1[2][K_STATE];
    int trace[2][MAX_THREADS][K_STATE];
    int midpoint[MAX_THREADS];
    for (int i = 0; i < boundary_count; ++i) midpoint[i] = boundaries[i].target_idx;

    int status = nvviter_ndivide_checked(0, obserRouteLEN - 1, boundary_count, midpoint, T1, trace);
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
    run_recovery_decision = RECOVERY_DECISION_NONE;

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
            fprintf(stderr, "[Error] Direct N-divide failed; input data or model contains an unreachable state transition.\n");
            exit(1);
        }
        if (rerun_segments_after_redivide() != CONNECT_OK) {
            fprintf(stderr, "[Error] Direct N-divide segments failed; input data or model contains an unreachable state transition.\n");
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
            fprintf(stderr, "[Error] Re-divide recovery failed; input data or model contains an unreachable state transition.\n");

            exit(1);
        }
        if (rerun_segments_after_redivide() != CONNECT_OK) {
            fprintf(stderr, "[Error] Re-divide recovery failed; input data or model contains an unreachable state transition.\n");

            exit(1);
        }
    } else if (!has_unified_boundaries && first_run_failed) {
        fprintf(stderr, "[Error] Sequential whole-range task failed; input data or model contains an unreachable state transition.\n");
        exit(1);
    }

    shutdown_worker_pool();

}

#define CONVERGENT_ONE_WORKER_SCRATCH_MEMORY \
    LOGICAL_FULL_WORKER_SCRATCH(K_STATE)

#define CONVERGENT_REDIVIDE_CORE_MEMORY \
    (2LL * LOGICAL_BYTES(K_STATE, ElementType) \
     + 2LL * LOGICAL_BYTES((long long)MAX_THREADS * K_STATE, int) \
     + LOGICAL_BYTES(MAX_THREADS, int) \
     + LOGICAL_NDIVIDE_RETIREMENT_MEMORY(MAX_THREADS))
#include "flash_plus_workspace_memory.h"
#undef CONVERGENT_REDIVIDE_CORE_MEMORY
#undef CONVERGENT_ONE_WORKER_SCRATCH_MEMORY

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
