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
        if((pool->qT) == obserRouteLEN-2)
            pool->shutdown = 1;

        pthread_mutex_unlock(&pool->lock);

        int mid = (L + R) >> 1;
        int status;
        if(R - L + 1 >= EARLY_WORK_MIN_LEN) {
            status = nvviter_converge(L, R, mid, T1, T2,
                                      NULL
                                      );
        } else {
            nvviter(L, R, mid, T1, T2);
            status = WORK_CONNECT_FULL_OK;
        }
        if(status == WORK_CONNECT_FAILED) {
            fprintf(stderr, "[Error] A1 work interval failed: [%d,%d]\n", L, R);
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
        ElementType T1[2][K_STATE];
        int T2[2][N - 1][K_STATE];

        nvviterNdivide(0, obserRouteLEN-1, &N, midpoint, T1, T2);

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

    long long persistent_memory = LOGICAL_BYTES(1, VIT *)
        + LOGICAL_LEGACY_THREAD_POOL_MEMORY(MAX_THREADS)
        + LOGICAL_INTERVAL_QUEUE_MEMORY(obserRouteLEN);
    long long worker_memory = (long long)MAX_THREADS
        * LOGICAL_FULL_WORKER_SCRATCH(K_STATE);
    long long initial_memory = 0;
    if(N > 2 && obserRouteLEN >= N << 1) {
        int trace_count = N - 1;
        initial_memory = LOGICAL_BYTES(trace_count, int)
            + 2LL * LOGICAL_BYTES(K_STATE, ElementType)
            + 2LL * LOGICAL_BYTES((long long)trace_count * K_STATE, int)
            + LOGICAL_NDIVIDE_RETIREMENT_MEMORY(trace_count);
    }
    vit->memory_bytes = persistent_memory
        + LOGICAL_MAX2(initial_memory, worker_memory);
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
