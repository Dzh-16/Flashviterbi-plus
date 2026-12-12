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
#define MAX_THREADS 30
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
} ThreadPool;

VIT *vit;
ThreadPool pool;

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

void nvviterNdivide(int L, int R, int *N, int *midpoint, ElementType T1[2][K_STATE], int T2[2][(*N) - 1][K_STATE])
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
            T1[0][i] = init_score(vit->A[state][i], vit->B[i][T]);
        }
        for(register int j = 0; j+1 < (*N); ++j)
            for(register int i = 0; i < K_STATE; ++i)
            T2[0][j][i] = state;
        }
    }

    register ElementType score, tmp, ktmp;
    register int arg, cur = 0;
    for(register int j = L+1, p = -1; j <= R; ++j)
    {
        T = vit->Obroute[j];

        while(p+2 < (*N) && j > midpoint[p+1]+1) ++p;

        for(register int i = 0; i < K_STATE; ++i)
        {
            score = ElementTypeNegMin; arg = -1; tmp = log_prob(vit->B[i][T]);
            for(register int k = 0; k < K_STATE; ++k)
            {
                ElementType trans = log_prob(vit->A[k][i]);
                if(tmp == ElementTypeNegMin || T1[cur][k] == ElementTypeNegMin || trans == ElementTypeNegMin)
                    continue;
                ktmp = tmp + T1[cur][k] + trans;
                if(ktmp > score)
                    arg = k, score = ktmp;
            }
            T1[cur^1][i] = score;

            for(register int k = 0; k <= p; ++k)
                T2[cur^1][k][i] = arg >= 0 ? T2[cur][k][arg] : -1;
            for(register int k = p+1; k+1 < (*N); ++k)
                T2[cur^1][k][i] = arg;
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
        vit->Ans[midpoint[i]] = arg >= 0 ? T2[cur][i][arg] : -1;
    }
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
            T1[0][i] = init_score(vit->A[state][i], vit->B[i][T]);
            T2[0][i] = state;
        }
        }
    }

    register ElementType score, tmp, ktmp;
    register int arg, cur = 0;
    for(register int j = L+1; j <= R; ++j)
    {
        T = vit->Obroute[j];

        for(register int i = 0; i < K_STATE; ++i)
        {
            score = ElementTypeNegMin; arg = -1; tmp = log_prob(vit->B[i][T]);
            for(register int k = 0; k < K_STATE; ++k)
            {
                ElementType trans = log_prob(vit->A[k][i]);
                if(tmp == ElementTypeNegMin || T1[cur][k] == ElementTypeNegMin || trans == ElementTypeNegMin)
                    continue;
                ktmp = tmp + T1[cur][k] + trans;
                if(ktmp > score)
                    arg = k, score = ktmp;
            }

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
        nvviter(L, R, mid, T1, T2);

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

        vit->memory_bytes = (long long)sizeof(midpoint) + sizeof(T1) + sizeof(T2);
    }
    else
        pool.qH = pool.qT = -1,
        addQ(&(pool.qH), 0, obserRouteLEN-1);

    ThreadPoolInit();
    ThreadPoolDestory();

    long long worker_memory = (long long)MAX_THREADS
                              * (2LL * K_STATE * sizeof(ElementType)
                                 + 2LL * K_STATE * sizeof(int));
    if(worker_memory > vit->memory_bytes)
        vit->memory_bytes = worker_memory;
    vit->memory_bytes += (long long)sizeof(ThreadPool) + sizeof(vit->Q);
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
