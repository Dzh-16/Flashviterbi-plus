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

typedef struct
{
    pthread_mutex_t lock;
    pthread_cond_t  cond;
    pthread_t threads[MAX_THREADS];
    int qH, qT;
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

static int nvviterNdivide(int L, int R, int *N, int *midpoint,
                            element H[2][(*N)-1][BeamSearchWidth+1])
{
    int trace_count = *N - 1;
    int T = vit->Obroute[L];
    int gap_length = (R - L) / (*N), gap_extra = (R - L) % (*N);
    midpoint[0] = L + gap_length;
    if(gap_extra) --gap_extra, ++midpoint[0];
    for(int i = 1; i + 1 < (*N); ++i) {
        midpoint[i] = midpoint[i - 1] + gap_length;
        if(gap_extra) --gap_extra, ++midpoint[i];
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
        if((pool->qT) == obserRouteLEN-2)
            pool->shutdown = 1;

        pthread_mutex_unlock(&pool->lock);

        int mid = (L + R) >> 1;
        int task_steps = R - L + 1;

        WorkConnectStatus status;
        if(task_steps >= EARLY_WORK_MIN_LEN)
            status = nvviter_converge(L, R, mid, H, &task_steps);
        else {
            nvviter(L, R, mid, H);
            status = WORK_CONNECT_FULL_OK;
        }

        if(status == WORK_CONNECT_EARLY_OK) {

        } else if(status == WORK_CONNECT_FAILED) {
            fprintf(stderr, "[Error] BS-A1 work interval failed: [%d,%d]\n",
                    L, R);
            exit(2);
        }

        if (R <= L + 1) {
            pthread_cond_broadcast(&(pool->cond));
            continue;
        }

        pthread_mutex_lock(&pool->lock);

        vit->Q[++(pool->qH)].L = L, vit->Q[pool->qH].R = mid;
        if(R > mid + 1)
            vit->Q[++(pool->qH)].L = mid+1, vit->Q[pool->qH].R = R;

        pthread_mutex_unlock(&pool->lock);

        pthread_cond_broadcast(&(pool->cond));
    }
}

static inline void addQ(int *qH, int L, int R)
{

    if(L >= R) return;
    vit->Q[++(*qH)].L = L;
    vit->Q[*qH].R = R;
}

static inline void ThreadPoolInit()
{
    pool.shutdown = 0;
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

    if(obserRouteLEN == 1) {
        ElementType best = ElementTypeNegMin;
        int state = -1;
        int observation = vit->Obroute[0];
        for(int i = 0; i < K_STATE; ++i) {
            ElementType score = init_score(vit->Pi[i], vit->B[i][observation]);
            if(score > best) best = score, state = i;
        }
        vit->Ans[0] = state;
        vit->memory_bytes = 0;
        return;
    }
    if (N > 2 && obserRouteLEN >= N << 1)
    {
        int midpoint[N-1];
        element H[2][N-1][BeamSearchWidth+1];

        if(!nvviterNdivide(0, obserRouteLEN-1, &N, midpoint, H)) {
            fprintf(stderr, "[Error] BS-A1 initial N-divide failed.\n");
            exit(2);
        }

        pool.qH = pool.qT = N-2;
        addQ(&(pool.qH), 0, midpoint[0]);
        for(register int i = 0; i+2 < N; ++i)
            addQ(&(pool.qH), midpoint[i]+1, midpoint[i+1]);
        addQ(&(pool.qH), midpoint[N-2]+1, obserRouteLEN-1);

    }
    else
        pool.qH = pool.qT = -1,
        addQ(&(pool.qH), 0, obserRouteLEN-1);

    ThreadPoolInit();
    ThreadPoolDestory();

    long long element_memory = LOGICAL_BYTES(1, ElementType)
                               + 2LL * LOGICAL_BYTES(1, int);
    long long persistent_memory = LOGICAL_BYTES(1, VIT *)
        + LOGICAL_LEGACY_THREAD_POOL_MEMORY(MAX_THREADS)
        + LOGICAL_INTERVAL_QUEUE_MEMORY(obserRouteLEN);
    long long worker_memory = 2LL * MAX_THREADS
        * (BeamSearchWidth + 1LL) * element_memory;
    long long initial_memory = 0;
    if(N > 2 && obserRouteLEN >= N << 1) {
        int trace_count = N - 1;
        initial_memory = LOGICAL_BYTES(trace_count, int)
            + 2LL * trace_count * (BeamSearchWidth + 1LL) * element_memory
            + LOGICAL_BYTES(trace_count, unsigned char)
            + LOGICAL_BYTES(trace_count, int);
    }
    vit->memory_bytes = persistent_memory
        + LOGICAL_MAX2(initial_memory, worker_memory)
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
