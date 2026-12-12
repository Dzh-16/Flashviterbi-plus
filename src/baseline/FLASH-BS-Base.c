#define _POSIX_C_SOURCE 199309L
#include<stdio.h>
#include<string.h>
#include<stdlib.h>
#include<math.h>
#include<float.h>
#include<time.h>
#include<pthread.h>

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
    ElementType A[K_STATE][K_STATE];
    ElementType B[K_STATE][T_STATE];
    int Obroute[obserRouteLEN];

    int Ans[obserRouteLEN];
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
    int failed;
} ThreadPool;

VIT *vit;
ThreadPool pool;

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
    if(probability_i == ElementTypeNegMin || !isfinite(probability_i))
        return 2;

    element *num = *heap_total;
    int total = (int)(*num).Value;
    if (total < BeamSearchWidth)
    {
        element *position = *heap_total + total + 1;
        insert_binary_tree(position, probability_i, i, T3_State);
        (*num).Value++;
        if ((int)(*num).Value == BeamSearchWidth)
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

static inline int best_heap_index(element *heap)
{
    int total = (int)heap[0].Value;
    if(total <= 0)
        return -1;
    int best = 1;
    for(int i = 2; i <= total; ++i)
    {
        if(heap[i].Value > heap[best].Value ||
           (heap[i].Value == heap[best].Value && heap[i].State < heap[best].State))
            best = i;
    }
    return best;
}

char* getAddress(char *stype, const char *specific_file)
{
    static char path[512];
#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
    if (specific_file != NULL)
        snprintf(path, sizeof(path), "%s%s", data_path, specific_file);
    else
        snprintf(path, sizeof(path), "%s%s.txt", data_path, stype);
#else
    (void)specific_file;
    snprintf(path, sizeof(path), "%s%s_%s.txt", data_path, stype, data_suffix);
#endif
    return path;
}

void InitElement(VIT *vit,char *stype, const char *specific_file)
{
    int iLen, jLen;
    if(strcmp(stype,"A") == 0)
        iLen = K_STATE, jLen = K_STATE;
    else if(strcmp(stype,"B") == 0)
        iLen = K_STATE, jLen = T_STATE;
    else if(strcmp(stype,"Pi") == 0)
        iLen = K_STATE, jLen = -1;
    else if(strcmp(stype,"ob") == 0)
        iLen = obserRouteLEN, jLen = -1;
    else perror("type error in void InitElement()");

    char *path = getAddress(stype, specific_file);

    FILE *fpRead = fopen(path,"r");
    if(fpRead == NULL) {
        fprintf(stderr, "[Error] Cannot open file: %s\n", path);
        exit(1);
    }

    if(strcmp(stype,"ob") == 0)
    {
        for(int i = 0; i < iLen; ++i)
            fscanf(fpRead, "%d", &(vit->Obroute[i]));
        fclose(fpRead);
        return;
    }

    if(strcmp(stype,"B") == 0)
    {
#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
        for(int t = 0; t < T_STATE; ++t)
            for(int s = 0; s < K_STATE; ++s)
                fscanf(fpRead, "%lf", &(vit->B[s][t]));
#else
        for(int i = 0; i < iLen; ++i)
            for(int j = 0; j < jLen; ++j)
                fscanf(fpRead, "%lf", &(vit->B[i][j]));
#endif
        fclose(fpRead);
        return;
    }

    for(int i = 0; i < iLen; ++i)
    {
        if(strcmp(stype,"Pi") == 0)
            fscanf(fpRead, "%lf", &(vit->Pi[i]));
        else for(int j = 0; j < jLen; ++j)
        {
            if(strcmp(stype,"A") == 0)
                fscanf(fpRead, "%lf", &(vit->A[i][j]));
        }
    }
    fclose(fpRead);
}

VIT* create_vit(const char *b_file) {
    VIT* vit = (VIT*)malloc(sizeof(VIT));
    if(vit == NULL) perror("malloc failed in VIT* create_vit()");

#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
    InitElement(vit,"A", "A.txt");
    InitElement(vit,"B", b_file);
    InitElement(vit,"Pi", "Pi.txt");
    for(int i = 0; i < obserRouteLEN; ++i)
        vit->Obroute[i] = i;
#else
    (void)b_file;
    InitElement(vit,"A", NULL);
    InitElement(vit,"B", NULL);
    InitElement(vit,"Pi", NULL);
    InitElement(vit,"ob", NULL);
#endif

    return vit;
}

static inline void delete_vit(VIT *vit)
{
    if(vit != NULL)
    {
        free(vit);
    }
}

static inline void printAns(VIT *vit)
{
    printf("path: [");
    for(int i = 0; i < obserRouteLEN; ++i)
        printf("%d ",vit->Ans[i]);
    puts("]");
}

Status nvviterNdivide(int L, int R, int *N, int *midpoint, element H[2][(*N)-1][BeamSearchWidth+1])
{
    int T = vit->Obroute[L];
    int gap_length = (R - L) / (*N), gap_extra = (R - L) % (*N);
    midpoint[0] = L + gap_length;
    if(gap_extra) --gap_extra, ++midpoint[0];
    for(register int i = 1; i+1 < (*N); ++i)
    {
        midpoint[i] = midpoint[i-1] + gap_length;
        if(gap_extra) --gap_extra, ++midpoint[i];
    }

    for(register int i = 0; i+1 < (*N); ++i)
        initial_heap_element(H[0][i]);

    if(L == 0)
    {
        element *Hpre;
        ElementType tmp;
        for(register int i = 0; i < K_STATE; ++i)
        {
            tmp = init_score(vit->Pi[i], vit->B[i][T]);
            for(register int j = 0; j+1 < (*N); ++j)
                Hpre = H[0][j],
                generate_state_heap(tmp, i, &Hpre, -1);
        }
    }
    else
    {
        element *Hpre;
        ElementType tmp;
        register int state = vit->Ans[L-1];
        if(state < 0 || state >= K_STATE)
            return 0;
        for(register int i = 0; i < K_STATE; ++i)
        {
            tmp = init_score(vit->A[state][i], vit->B[i][T]);
            for(register int j = 0; j+1 < (*N); ++j)
                Hpre = H[0][j],
                generate_state_heap(tmp, i, &Hpre, -1);
        }
    }

    register ElementType score, tmp, ktmp;
    register int arg, cur = 0;
    for(register int j = L+1, p = -1; j <= R; ++j)
    {
        T = vit->Obroute[j];

        while(p+2 < (*N) && j > midpoint[p+1]+1) ++p;

        for(register int i = 0; i+1 < (*N); ++i)
            initial_heap_element(H[cur^1][i]);

        for(register int i = 0; i < K_STATE; ++i)
        {
            score = ElementTypeNegMin; arg = -1; tmp = log_prob(vit->B[i][T]);
            int best_pre_state = K_STATE;
            int total = (int)H[cur][1][0].Value;
            for(register int k = 0; k < total; ++k)
            {
                int preState = H[cur][1][k+1].State;
                ElementType trans = (preState >= 0 && preState < K_STATE) ? log_prob(vit->A[preState][i]) : ElementTypeNegMin;
                if(tmp == ElementTypeNegMin || H[cur][1][k+1].Value == ElementTypeNegMin || trans == ElementTypeNegMin)
                    continue;
                ktmp = tmp + H[cur][1][k+1].Value + trans;
                if(ktmp > score || (ktmp == score && preState < best_pre_state))
                    arg = k, score = ktmp, best_pre_state = preState;
            }
            if(arg < 0)
                continue;

            element *Hpre;
            for(register int k = 0; k <=p; ++k)
            {
                Hpre = H[cur^1][k];
                generate_state_heap(score, i, &Hpre, H[cur][k][arg+1].T3_State);
            }
            for(register int k = p+1; k+1 < (*N); ++k)
            {
                Hpre = H[cur^1][k];
                generate_state_heap(score, i, &Hpre, H[cur][k][arg+1].State);
            }
        }

        cur ^= 1;
    }

    if(L == 0 && R == obserRouteLEN-1)
    {
        arg = best_heap_index(H[cur][1]);
        if(arg < 0)
            return 0;

        vit->Ans[R] = H[cur][1][arg].State;
        for(register int i = 0; i+1 < (*N); ++i)
        {
            int state = H[cur][i][arg].T3_State;
            if(state < 0 || state >= K_STATE) return 0;
            vit->Ans[midpoint[i]] = state;
        }
    }
    else
    {
        element *Hcur; arg = vit->Ans[R];
        for(register int i = 0; i+1 < (*N); ++i)
        {
            Hcur = H[cur][i];
            int state = Find_T3_State(&Hcur,arg);
            if(state < 0 || state >= K_STATE) return 0;
            vit->Ans[midpoint[i]] = state;
        }
    }

    return 1;
}

Status nvviter(int L, int R, int midpoint, element H[2][BeamSearchWidth+1])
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
            return 0;
        for(register int i = 0; i < K_STATE; ++i)
        {
            tmp = init_score(vit->A[state][i], vit->B[i][T]);
            generate_state_heap(tmp, i, &Hpre, -1);
        }
    }

    register ElementType score, tmp, ktmp;
    register int arg, cur = 0;
    for(register int j = L+1; j <= R; ++j)
    {
        T = vit->Obroute[j];

        initial_heap_element(H[cur^1]);

        for(register int i = 0; i < K_STATE; ++i)
        {
            score = ElementTypeNegMin; arg = -1; tmp = log_prob(vit->B[i][T]);
            int best_pre_state = K_STATE;
            int total = (int)H[cur][0].Value;
            for(register int k = 0; k < total; ++k)
            {
                int preState = H[cur][k+1].State;
                ElementType trans = (preState >= 0 && preState < K_STATE) ? log_prob(vit->A[preState][i]) : ElementTypeNegMin;
                if(tmp == ElementTypeNegMin || H[cur][k+1].Value == ElementTypeNegMin || trans == ElementTypeNegMin)
                    continue;
                ktmp = tmp + H[cur][k+1].Value + trans;
                if(ktmp > score || (ktmp == score && preState < best_pre_state))
                    arg = k, score = ktmp, best_pre_state = preState;
            }
            if(arg < 0)
                continue;
            element *Hcur = H[cur^1];
            generate_state_heap(score, i, &Hcur,  (j > midpoint+1 ? H[cur][arg+1].T3_State : H[cur][arg+1].State));
        }

        cur ^= 1;
    }

    if(L == 0 && R == obserRouteLEN-1)
    {
        arg = best_heap_index(H[cur]);
        if(arg < 0)
            return 0;

        vit->Ans[R] = H[cur][arg].State;
        int state = H[cur][arg].T3_State;
        if(state < 0 || state >= K_STATE) return 0;
        vit->Ans[midpoint] = state;
    }
    else
    {
        arg = vit->Ans[R];
        element *Hcur = H[cur];
        int state = Find_T3_State(&Hcur,arg);
        if(state < 0 || state >= K_STATE) return 0;
        vit->Ans[midpoint] = state;
    }

    return 1;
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
        if(!nvviter(L, R, mid, H)) {
            pthread_mutex_lock(&pool->lock);
            pool->failed = 1;
            pool->shutdown = 1;
            pthread_cond_broadcast(&pool->cond);
            pthread_mutex_unlock(&pool->lock);
            fprintf(stderr, "[Error] Beam traceback failed in interval [%d,%d]; BeamSearchWidth=%d.\n", L, R, BeamSearchWidth);
            return NULL;
        }

        if (R <= L + 1) {
            pthread_cond_broadcast(&(pool->cond));
            continue;
        }

        pthread_mutex_lock(&pool->lock);

        if(pool->failed) {
            pthread_mutex_unlock(&pool->lock);
            return NULL;
        }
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
    pool.failed = 0;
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

Status calc()
{
    int N = MAX_THREADS;
    vit->memory_bytes = 0;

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
        return state >= 0;
    }
    if (N > 2 && obserRouteLEN >= N << 1)
    {
        int midpoint[N-1];
        element H[2][N-1][BeamSearchWidth+1];
        if(!nvviterNdivide(0, obserRouteLEN-1, &N, midpoint, H)) {
            fprintf(stderr, "[Error] Initial beam boundaries could not be recovered.\n");
            return 0;
        }

        pool.qH = pool.qT = N-2;
        addQ(&(pool.qH), 0, midpoint[0]);
        for(register int i = 0; i+2 < N; ++i)
            addQ(&(pool.qH), midpoint[i]+1, midpoint[i+1]);
        addQ(&(pool.qH), midpoint[N-2]+1, obserRouteLEN-1);

        vit->memory_bytes = (long long)sizeof(midpoint) + sizeof(H);
    }
    else
        pool.qH = pool.qT = -1,
        addQ(&(pool.qH), 0, obserRouteLEN-1);

    ThreadPoolInit();
    ThreadPoolDestory();
    if(pool.failed) return 0;

    long long worker_memory = (long long)MAX_THREADS
                              * (2LL * (BeamSearchWidth + 1) * sizeof(element));
    if(worker_memory > vit->memory_bytes)
        vit->memory_bytes = worker_memory;
    vit->memory_bytes += (long long)sizeof(ThreadPool) + sizeof(vit->Q);
    return 1;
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
    if (!calc()) {
        fprintf(stderr, "Beam Search could not produce a valid path.\n");
        delete_vit(model);
        return 1;
    }
    clock_gettime(CLOCK_MONOTONIC, &ended);
    double elapsed = (ended.tv_sec - started.tv_sec)
                   + (ended.tv_nsec - started.tv_nsec) * 1e-9;
    printf("time: %.9f\n", elapsed);
    printf("memory: %lld\n", (long long)model->memory_bytes);
    printAns(model);
    delete_vit(model);
    return 0;
}
