#define _POSIX_C_SOURCE 199309L
#include<stdio.h>
#include<string.h>
#include<stdlib.h>
#include<math.h>
#include<float.h>
#include<time.h>
#include<pthread.h>
#include<stdatomic.h>
#include<sched.h>
#include<stdalign.h>
#include<sys/resource.h>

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

const char data_path[] = DATA_PATH_LITERAL;
const char data_suffix[] = DATA_SUFFIX_LITERAL;

#define CACHE_LINE_SIZE 64

typedef double ElementType;
const ElementType ElementTypeNegMin = -DBL_MAX;

typedef struct {
    ElementType Pi[K_STATE];
    ElementType A[K_STATE][K_STATE];
    ElementType B[T_STATE][K_STATE];
    int Obroute[obserRouteLEN];

    alignas(CACHE_LINE_SIZE) atomic_int Q[obserRouteLEN];
    int Ans[obserRouteLEN];
    int memory_bytes;
} VIT;

static volatile alignas(CACHE_LINE_SIZE) atomic_int startPosH = ATOMIC_VAR_INIT(0);
static volatile alignas(CACHE_LINE_SIZE) atomic_int startPosT = ATOMIC_VAR_INIT(0);
static volatile alignas(CACHE_LINE_SIZE) atomic_int active_tasks = ATOMIC_VAR_INIT(0);

typedef struct
{
    pthread_t threads[MAX_THREADS];
} ThreadPool;

VIT *vit;
ThreadPool pool;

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
    if (fpRead == NULL) {
        fprintf(stderr, "[Error] Cannot open file: %s\n", path);
        exit(1);
    }

    if (strcmp(stype, "Pi") == 0) {
        for (int i = 0; i < K_STATE; ++i) fscanf(fpRead, "%lf", &(vit->Pi[i]));
    } else if (strcmp(stype, "A") == 0) {
        for (int i = 0; i < K_STATE; ++i)
            for (int j = 0; j < K_STATE; ++j) {
#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
                fscanf(fpRead, "%lf", &(vit->A[j][i]));
#else
                fscanf(fpRead, "%lf", &(vit->A[j][i]));
#endif
            }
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
        fprintf(stderr, "[Error] Unknown matrix type: %s\n", stype);
        fclose(fpRead);
        exit(1);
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

    for (register int i = 0; i < K_STATE; ++i) vit->Pi[i] = log(vit->Pi[i]);
    for (register int i = 0; i < K_STATE; ++i)
        for (register int j = 0; j < K_STATE; ++j) vit->A[i][j] = log(vit->A[i][j]);
    for (register int i = 0; i < T_STATE; ++i)
        for (register int j = 0; j < K_STATE; ++j) vit->B[i][j] = log(vit->B[i][j]);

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
    if (L == R)
    {
        if (L == 0 || vit->Ans[L] < 0 || vit->Ans[L] >= K_STATE)
        {
            ElementType best_score = T1[0][0];
            int best_state = 0;
            for (register int i = 1; i < K_STATE; ++i)
            {
                if (T1[0][i] > best_score)
                    best_state = i, best_score = T1[0][i];
            }
            vit->Ans[L] = best_state;
        }
        return;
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
        qT = atomic_fetch_add(&startPosT,1);

        while (qT >= atomic_load(&startPosH)) {
            if (atomic_load(&active_tasks) == 0)
                pthread_exit(NULL);
            sched_yield();
        }
        if(qT >= obserRouteLEN)
            pthread_exit(NULL);

        while (atomic_load(&vit->Q[qT]) == 0)
            sched_yield();

        atomic_fetch_add(&active_tasks, 1);
        int iQ = atomic_load(&vit->Q[qT]);
        L = transL(iQ), R = transR(iQ);

        int mid = (L + R) >> 1;
        nvviter(L, R, mid, T1, T2);

        if (R > L + 1) {
            qH = atomic_fetch_add(&startPosH,1);
            atomic_store(&vit->Q[qH], transQ(L,mid));

            if(R > mid + 1) {
                qH = atomic_fetch_add(&startPosH,1);
                atomic_store(&vit->Q[qH], transQ(mid+1, R));
            }
        }
        atomic_fetch_sub(&active_tasks, 1);
    }
}

static inline void addQ(int *qH, int L, int R)
{
    vit->Q[++(*qH)] = transQ(L, R);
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
    for (int i = 0; i < obserRouteLEN; ++i) vit->Ans[i] = -1;
    for (int i = 0; i < obserRouteLEN; ++i) atomic_store(&vit->Q[i], 0);
    active_tasks = ATOMIC_VAR_INIT(0);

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

        qH = -1;

        addQ(&qH, 0, midpoint[0]);
        for(register int i = 0; i+2 < N; ++i)
            addQ(&qH, midpoint[i]+1, midpoint[i+1]);
        addQ(&qH, midpoint[N-2]+1, obserRouteLEN-1);

        startPosT = ATOMIC_VAR_INIT(0);

    }
    else
    {
        addQ(&qH, 0, obserRouteLEN-1);
    }

    startPosH = ATOMIC_VAR_INIT(qH+1);

    ThreadPoolInit();
    ThreadPoolDestory();

}

long long predict_memory() {
    long long predicted = 0;

    // 1. 堆内存：VIT 结构体
    long long vit_size = 0;
    vit_size += (long long)K_STATE * sizeof(ElementType);               // Pi 数组
    vit_size += (long long)K_STATE * K_STATE * sizeof(ElementType);     // A 二维数组
    vit_size += (long long)T_STATE * K_STATE * sizeof(ElementType);     // B 二维数组
    vit_size += (long long)obserRouteLEN * sizeof(int);                 // Obroute 数组

    // Q 数组使用了 alignas(CACHE_LINE_SIZE)，前面可能会有最多 63 字节的填充以保证 64 字节对齐
    vit_size = (vit_size + CACHE_LINE_SIZE - 1) & ~(CACHE_LINE_SIZE - 1);
    vit_size += (long long)obserRouteLEN * sizeof(atomic_int);          // Q 数组

    vit_size += (long long)obserRouteLEN * sizeof(int);                 // Ans 数组
    vit_size += sizeof(int);                                            // memory_bytes 变量
    vit_size = (vit_size + 7) & ~7;                                     // 结构体末尾通常按最大标量类型(8字节)对齐
    predicted += vit_size;

    // 2. 全局/BSS段：全局变量 vit 指针, pool 以及对齐的原子变量
    long long global_size = 0;
    global_size += sizeof(VIT*);                                        // 全局 vit 指针
    global_size += (long long)MAX_THREADS * sizeof(pthread_t);          // pool 结构体中的 threads 数组

    // startPosH 和 startPosT 均独立使用了 alignas(CACHE_LINE_SIZE)
    // 它们不仅占用 4 字节的 atomic_int，在内存布局中通常会被填充隔开，避免伪共享 (False Sharing)
    global_size = (global_size + CACHE_LINE_SIZE - 1) & ~(CACHE_LINE_SIZE - 1);
    global_size += sizeof(atomic_int);                                  // startPosH
    global_size = (global_size + CACHE_LINE_SIZE - 1) & ~(CACHE_LINE_SIZE - 1);
    global_size += sizeof(atomic_int);                                  // startPosT
    predicted += global_size;

    // 3. 主线程栈内存：calc() 函数中的 VLA (变长数组) 开销
    long long main_stack = 0;
    if (MAX_THREADS > 2 && obserRouteLEN >= (MAX_THREADS << 1)) {
        int N = MAX_THREADS;
        main_stack += (N - 1) * sizeof(int);                            // midpoint 数组
        main_stack += 2 * K_STATE * sizeof(ElementType);                // T1 数组
        main_stack += 2 * (N - 1) * K_STATE * sizeof(int);              // T2 数组
    }
    predicted += main_stack;

    // 4. 子线程栈内存：worker 线程的局部变量 T1 和 T2 总和
    long long worker_stacks = MAX_THREADS * (2 * K_STATE * sizeof(ElementType) + 2 * K_STATE * sizeof(int));
    predicted += worker_stacks;

    // 5. OS 及库函数基础环境开销估算 (libc, 进程加载等)
    // 注意：在实际的 Linux 环境中，pthread_create 默认会为每个线程分配较大的虚拟栈空间（通常是 2MB 或 8MB）。
    // 此处保留您示例中的常数项，代表纯业务之外的运行时基础开销预估。
    long long os_overhead = 2500 * 1024; // 约 2.5 MB
    predicted += os_overhead;

    return predicted;
}

int main(int argc, char *argv[]) {
    const char *target_file = (argc > 1) ? argv[1] : NULL;
#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
    if (target_file == NULL) target_file = "DR1_MJSW0_SA1_B.txt";
#endif
    vit = create_vit(target_file);
    struct timespec time1 = {0, 0};
    struct timespec time2 = {0, 0};
    clock_gettime(CLOCK_REALTIME, &time1);
    calc();
    clock_gettime(CLOCK_REALTIME, &time2);
    printf("time: %lf \n", (time2.tv_sec - time1.tv_sec) + (time2.tv_nsec - time1.tv_nsec)*1e-9);
    vit->memory_bytes = predict_memory();
    printAns(vit);

    struct rusage usage;

    if (getrusage(RUSAGE_SELF, &usage) == 0) {
        // 用户态 CPU 时间
        printf("User CPU time: %ld.%06ld seconds\n",
               usage.ru_utime.tv_sec, usage.ru_utime.tv_usec);

        // 内核态 CPU 时间
        printf("System CPU time: %ld.%06ld seconds\n",
               usage.ru_stime.tv_sec, usage.ru_stime.tv_usec);

        // 最大常驻内存集大小 (Max Resident Set Size)
        printf("Max RSS memory: %ld KB\n", usage.ru_maxrss);

        // 缺页中断次数
        printf("Page faults (hard): %ld\n", usage.ru_majflt);
    }

    delete_vit(vit);
    return 0;
}
