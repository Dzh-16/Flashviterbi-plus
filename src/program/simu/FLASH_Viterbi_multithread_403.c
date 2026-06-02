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

// 引入硬件指令头文件用于 _mm_pause()
#if defined(__x86_64__) || defined(__i386__)
    #include <immintrin.h>
#endif

//parameter set 
#define K_STATE 64
#define T_STATE 50
#define obserRouteLEN 512
#define MAX_THREADS 10
const char data_path[] = "../../input/simu/";

#define CACHE_LINE_SIZE 64

typedef double ElementType;
const ElementType ElementTypeNegMin = -DBL_MAX;

// 优化1：定义带 Padding 的结构体，彻底消除数组元素的伪共享 (False Sharing)
typedef struct {
    atomic_int val;
    //char padding[CACHE_LINE_SIZE - sizeof(atomic_int)];
} __attribute__((aligned(64))) QNode;

typedef struct {
    ElementType Pi[K_STATE];
    ElementType A[K_STATE][K_STATE];
    ElementType B[T_STATE][K_STATE];
    int Obroute[obserRouteLEN];

    // 使用优化后的 QNode 数组
    alignas(CACHE_LINE_SIZE) QNode Q[obserRouteLEN];
    int Ans[obserRouteLEN];
    int memory_bytes;
} VIT;

static volatile alignas(CACHE_LINE_SIZE) atomic_int startPosH = ATOMIC_VAR_INIT(0);
static volatile alignas(CACHE_LINE_SIZE) atomic_int startPosT = ATOMIC_VAR_INIT(0);

typedef struct
{
    pthread_t threads[MAX_THREADS];
} ThreadPool;

VIT *vit;
ThreadPool pool;

char* getAddress(char *stype)
{
    static char path[200];
    snprintf(path, sizeof(path), "%s%s_K1024_T256_pA0.256_pB1.000_s42_rand.txt", 
             data_path ,stype);
    return path;
}

void InitElement(VIT *vit,char *stype)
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
    char *path = getAddress(stype);

    FILE *fpRead = fopen(path,"rb+");
    if(fpRead == NULL) perror("Error opening file in void InitElement()");
    
    if(strcmp(stype,"ob") == 0)
    {
        for(int i = 0; i < iLen; ++i)
            fscanf(fpRead, "%d", &(vit->Obroute[i]));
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
                fscanf(fpRead, "%lf", &(vit->A[j][i]));
            else
                fscanf(fpRead, "%lf", &(vit->B[j][i]));
        }
    }
    fclose(fpRead);
}

VIT* create_vit() {
    VIT* vit = (VIT*)malloc(sizeof(VIT));
    if(vit == NULL) perror("malloc failed in VIT* create_vit()");
    
    InitElement(vit,"A");
    InitElement(vit,"B");
    InitElement(vit,"Pi");
    InitElement(vit,"ob");

    for(int i = 0; i < obserRouteLEN; ++i)
        atomic_init(&vit->Q[i].val, 0); // 注意这里的修改

    vit->memory_bytes = 0;
    for(register int i = 0; i < K_STATE; ++i)
        vit->Pi[i] = log(vit->Pi[i]);
    for(register int i = 0; i < K_STATE; ++i)
        for(register int j = 0; j < K_STATE; ++j)
        vit->A[i][j] = log(vit->A[i][j]);
    for(register int i = 0; i < T_STATE; ++i)
        for(register int j = 0; j < K_STATE; ++j)
        vit->B[i][j] = log(vit->B[i][j]);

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
    printf("memory: %d\n",vit->memory_bytes);
}

void nvviterNdivide(int L, int R, int *N, int *midpoint, ElementType T1[2][K_STATE], int T2[2][(*N) - 1][K_STATE])
{
    // ... 原有逻辑保持不变 ...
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
            T1[0][i] = (vit->Pi[i]) + (vit->B[T][i]);
        }
    }
    else
    {
        register int state = vit->Ans[L-1];
        for(register int i = 0; i < K_STATE; ++i)
        {
            T1[0][i] = (vit->A[i][state]) + (vit->B[T][i]);
        }
        for(register int j = 0; j+1 < (*N); ++j)
            for(register int i = 0; i < K_STATE; ++i)
            T2[0][j][i] = state;
    }

    register ElementType score, tmp, ktmp;
    register int arg, cur = 0;
    for(register int j = L+1, p = -1; j <= R; ++j)
    {
        T = vit->Obroute[j];
        
        while(p+2 < (*N) && j > midpoint[p+1]+1) ++p;

        for(register int i = 0; i < K_STATE; ++i)
        {
            score = ElementTypeNegMin; arg = -1; tmp = (vit->B[T][i]);
            for(register int k = 0; k < K_STATE; ++k)
            {
                ktmp = tmp + T1[cur][k] + (vit->A[i][k]);
                if(ktmp > score)
                    arg = k, score = ktmp;
            }
            T1[cur^1][i] = score;

            for(register int k = 0; k <= p; ++k)
                T2[cur^1][k][i] = T2[cur][k][arg];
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
        vit->Ans[midpoint[i]] = T2[cur][i][arg];
    }
}

void nvviter(int L, int R, int midpoint, ElementType T1[2][K_STATE], int T2[2][K_STATE])
{
    // ... 原有逻辑保持不变 ...
    int T = vit->Obroute[L];

    if(L == 0)
    {
        for(register int i = 0; i < K_STATE; ++i)
        {
            T1[0][i] = (vit->Pi[i]) + (vit->B[T][i]);
        }
    }
    else
    {
        register int state = vit->Ans[L-1];
        for(register int i = 0; i < K_STATE; ++i)
        {
            T1[0][i] = (vit->A[i][state]) + (vit->B[T][i]);
            T2[0][i] = state;
        }
    }

    register ElementType score, tmp, ktmp;
    register int arg, cur = 0;
    for(register int j = L+1; j <= R; ++j)
    {
        T = vit->Obroute[j];

        for(register int i = 0; i < K_STATE; ++i)
        {
            score = ElementTypeNegMin; arg = -1; tmp = (vit->B[T][i]);
            for(register int k = 0; k < K_STATE; ++k)
            {
                ktmp = tmp + T1[cur][k] + (vit->A[i][k]);
                if(ktmp > score)
                    arg = k, score = ktmp;
            }

            T1[cur^1][i] = score;
            T2[cur^1][i] = (j > midpoint+1 ? T2[cur][arg] : arg);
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

    vit->Ans[midpoint] = T2[cur][arg];
}

const int disdis = (1<<14)-1;
static inline int transQ(int L,int R) {return (L<<14)|R;}
static inline int transL(int q) {return q>>14;}
static inline int transR(int q) {return q&disdis;}

void *worker(void *arg)
{
    ThreadPool* pool = (ThreadPool*)arg;
    ElementType T1[2][K_STATE];
    int T2[2][K_STATE];
    
    register int L, R, qH = 0, qT = 0;
    while(1)
    {
        // 优化3：使用内存松弛模型，加速核心计数器获取
        qT = atomic_fetch_add_explicit(&startPosT, 1, memory_order_acq_rel);
        
        if(qT > obserRouteLEN-2)
            pthread_exit(NULL);

        int iQ;
        int spin_count = 0;
        
        // 优化2与优化3：带退避机制的自旋锁，以及使用 Acquire 语义
        while ((iQ = atomic_load_explicit(&vit->Q[qT].val, memory_order_acquire)) == 0) {
            if (spin_count < 128) {
                // 优先执行 CPU 级暂歇，防止总线轰炸
                #if defined(__x86_64__) || defined(__i386__)
                    _mm_pause();
                #elif defined(__aarch64__)
                    __asm__ volatile("yield" ::: "memory");
                #endif
                spin_count++;
            } else {
                // 自旋失败多次后，再进行让权
                sched_yield();
            }
        }

        L = transL(iQ); 
        R = transR(iQ);

        int mid = (L + R) >> 1;
        nvviter(L, R, mid, T1, T2);

        if (R <= L + 1)
            continue;

        // 优化3：Release 语义推送任务
        qH = atomic_fetch_add_explicit(&startPosH, 1, memory_order_acq_rel);
        atomic_store_explicit(&vit->Q[qH].val, transQ(L,mid), memory_order_release);
        
        if(R > mid + 1) {
            qH = atomic_fetch_add_explicit(&startPosH, 1, memory_order_acq_rel);
            atomic_store_explicit(&vit->Q[qH].val, transQ(mid+1, R), memory_order_release);
        }
    }
}

static inline void addQ(int *qH, int L, int R)
{
    // 初始化时非竞争状态可直接普通赋值，或使用 Release 语义
    atomic_store_explicit(&vit->Q[++(*qH)].val, transQ(L, R), memory_order_release);
}

static inline void ThreadPoolInit()
{
    for (int i = 0; i < MAX_THREADS; i++) {
        pthread_create(&pool.threads[i], NULL, worker, &pool);
    }
}

static inline void ThreadPoolDestory()
{
    for (int i = 0; i < MAX_THREADS; i++) {
        pthread_join(pool.threads[i], NULL);
    }
}

void calc()
{
    int N = MAX_THREADS;
    vit->memory_bytes = 0;
    
    int qH = -1;

    if (N > 2 && obserRouteLEN >= N << 1)
    {
        int midpoint[N-1];
        ElementType T1[2][K_STATE];
        int T2[2][N - 1][K_STATE];
        
        struct timespec time3 = {0, 0};
        struct timespec time4 = {0, 0};
        clock_gettime(CLOCK_REALTIME, &time3);
        nvviterNdivide(0, obserRouteLEN-1, &N, midpoint, T1, T2);
        clock_gettime(CLOCK_REALTIME, &time4);
        printf("Fime: %lf \n", (time4.tv_sec - time3.tv_sec) + (time4.tv_nsec - time3.tv_nsec)*1e-9);

        qH = N-2;
        
        addQ(&qH, 0, midpoint[0]);
        for(register int i = 0; i+2 < N; ++i)
            addQ(&qH, midpoint[i]+1, midpoint[i+1]);
        addQ(&qH, midpoint[N-2]+1, obserRouteLEN-1);

        startPosT = ATOMIC_VAR_INIT(N-1);

        vit->memory_bytes = sizeof(midpoint) + sizeof(T1) + sizeof(T2);
    }
    else
    {
        addQ(&qH, 0, obserRouteLEN-1);
    }

    startPosH = ATOMIC_VAR_INIT(qH+1);
    
    ThreadPoolInit();
    ThreadPoolDestory();

    int tmp = MAX_THREADS*(2*K_STATE*sizeof(ElementType)+2*K_STATE*sizeof(int));
    if(tmp > vit->memory_bytes)
        vit->memory_bytes = tmp;
    vit->memory_bytes += sizeof(ThreadPool)+sizeof(obserRouteLEN*sizeof(int)*2);
}

int main()
{
    vit = create_vit();
    struct timespec time1 = {0, 0};
    struct timespec time2 = {0, 0};
    clock_gettime(CLOCK_REALTIME, &time1);
    calc();
    clock_gettime(CLOCK_REALTIME, &time2); 
    printf("time: %lf \n", (time2.tv_sec - time1.tv_sec) + (time2.tv_nsec - time1.tv_nsec)*1e-9);
    printAns(vit);

    struct rusage usage;

    if (getrusage(RUSAGE_SELF, &usage) == 0) {
        printf("User CPU time: %ld.%06ld seconds\n", 
               usage.ru_utime.tv_sec, usage.ru_utime.tv_usec);
        printf("System CPU time: %ld.%06ld seconds\n", 
               usage.ru_stime.tv_sec, usage.ru_stime.tv_usec);
        printf("Max RSS memory: %ld KB\n", usage.ru_maxrss);
        printf("Page faults (hard): %ld\n", usage.ru_majflt);
    }
    
    delete_vit(vit);
    return 0;
}