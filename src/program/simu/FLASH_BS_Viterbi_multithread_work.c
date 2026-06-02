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

#if defined(__x86_64__) || defined(__i386__)
    #include <immintrin.h>
#endif

// Parameter set 
#define K_STATE 512
#define T_STATE 50
#define obserRouteLEN 512
#define MAX_THREADS 25
const int BeamSearchWidth = 512;
const char data_path[] = "../../input/simu/";

char* getAddress(char *stype)
{
    static char path[200];
    snprintf(path, sizeof(path), "%s%s_K512_T512_pA0.253_pB1.000_s26_rand.txt", 
             data_path ,stype);
    return path;
}

#define CACHE_LINE_SIZE 64

// Work-Stealing Deque 配置 (容量必须是 2 的幂)
#define WS_Q_SIZE 1024
#define WS_Q_MASK (WS_Q_SIZE - 1)

typedef double ElementType;
typedef int Status;
const ElementType ElementTypeNegMin = -DBL_MAX;

// 1. 实现标准的 Chase-Lev Lock-Free Deque
typedef struct {
    alignas(CACHE_LINE_SIZE) atomic_int top;
    alignas(CACHE_LINE_SIZE) atomic_int bottom;
    atomic_int tasks[WS_Q_SIZE];
    char padding[CACHE_LINE_SIZE]; // 防止不同线程队列产生伪共享
} WSDeque;

typedef struct {
    ElementType Pi[K_STATE];
    ElementType A[K_STATE][K_STATE];
    ElementType B[T_STATE][K_STATE];
    int Obroute[obserRouteLEN];

    int Ans[obserRouteLEN];
    int memory_bytes;
} VIT;

typedef struct {
    pthread_t thread;
    int thread_id;
} WorkerContext;

VIT *vit;
WSDeque deques[MAX_THREADS];
WorkerContext workers[MAX_THREADS];
alignas(CACHE_LINE_SIZE) atomic_int active_threads;

const int disdis = (1<<14)-1;
static inline int transQ(int L, int R) { return (L<<14) | R; }
static inline int transL(int q) { return q >> 14; }
static inline int transR(int q) { return q & disdis; }

/// Max heap related ///////////////////////////////////////////////////////////////////////////////////////////////////////////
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
        printf("heap element is %lf,state is %d,T3 state is %d\n", (*((*heap) + i)).Value, (*((*heap) + i)).State, (*((*heap) + i)).T3_State);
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
    element *num = *heap_total;      
    element *position = *heap_total; 
    position = position + i + 1;     
    if (i < BeamSearchWidth - 1)
    { 
        insert_binary_tree(position, probability_i, i, T3_State);
        (*num).Value++;
        return 0;
    }
    else if (i == BeamSearchWidth - 1)
    { 
        insert_binary_tree(position, probability_i, i, T3_State);
        (*num).Value++;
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
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

// --- Work-Stealing Deque 操作 ---

static inline void push_bottom(WSDeque *q, int task) {
    int b = atomic_load_explicit(&q->bottom, memory_order_relaxed);
    atomic_store_explicit(&q->tasks[b & WS_Q_MASK], task, memory_order_relaxed);
    atomic_store_explicit(&q->bottom, b + 1, memory_order_release);
}

static inline int pop_bottom(WSDeque *q) {
    int b = atomic_load_explicit(&q->bottom, memory_order_relaxed) - 1;
    atomic_store_explicit(&q->bottom, b, memory_order_relaxed);
    
    atomic_thread_fence(memory_order_seq_cst);
    int t = atomic_load_explicit(&q->top, memory_order_relaxed);
    
    if (t <= b) {
        int task = atomic_load_explicit(&q->tasks[b & WS_Q_MASK], memory_order_relaxed);
        if (t == b) {
            if (!atomic_compare_exchange_strong_explicit(&q->top, &t, t + 1, memory_order_seq_cst, memory_order_relaxed)) {
                task = -1; 
            }
            atomic_store_explicit(&q->bottom, b + 1, memory_order_relaxed);
        }
        return task;
    } else {
        atomic_store_explicit(&q->bottom, b + 1, memory_order_relaxed);
        return -1;
    }
}

static inline int steal(WSDeque *q) {
    int t = atomic_load_explicit(&q->top, memory_order_acquire);
    atomic_thread_fence(memory_order_seq_cst);
    int b = atomic_load_explicit(&q->bottom, memory_order_acquire);
    
    if (t < b) {
        int task = atomic_load_explicit(&q->tasks[t & WS_Q_MASK], memory_order_relaxed);
        if (atomic_compare_exchange_strong_explicit(&q->top, &t, t + 1, memory_order_seq_cst, memory_order_relaxed)) {
            return task; 
        }
    }
    return -1; 
}

void InitElement(VIT *vit,char *stype)
{
    int iLen, jLen;
    if(strcmp(stype,"A") == 0) iLen = K_STATE, jLen = K_STATE;
    else if(strcmp(stype,"B") == 0) iLen = K_STATE, jLen = T_STATE;
    else if(strcmp(stype,"Pi") == 0) iLen = K_STATE, jLen = -1;
    else if(strcmp(stype,"ob") == 0) iLen = obserRouteLEN, jLen = -1;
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

    for(register int i = 0; i < K_STATE; ++i) vit->Pi[i] = log(vit->Pi[i]);
    for(register int i = 0; i < K_STATE; ++i)
        for(register int j = 0; j < K_STATE; ++j) vit->A[i][j] = log(vit->A[i][j]);
    for(register int i = 0; i < T_STATE; ++i)
        for(register int j = 0; j < K_STATE; ++j) vit->B[i][j] = log(vit->B[i][j]);

    return vit;
}

static inline void delete_vit(VIT *vit)
{
    if(vit != NULL) free(vit);
}

static inline void printAns(VIT *vit)
{
    printf("path: [");
    for(int i = 0; i < obserRouteLEN; ++i)
        printf("%d ",vit->Ans[i]);
    puts("]");
    printf("memory: %d\n",vit->memory_bytes);
}

void nvviterNdivide(int L, int R, int *N, int *midpoint, element H[2][(*N)-1][BeamSearchWidth+1])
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
            tmp = (vit->Pi[i]) + (vit->B[T][i]);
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
        for(register int i = 0; i < K_STATE; ++i)
        {
            tmp = (vit->A[i][state]) + (vit->B[T][i]);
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
            score = ElementTypeNegMin; arg = -1; tmp = (vit->B[T][i]);
            for(register int k = 0; k < BeamSearchWidth; ++k)
            {
                int preState = H[cur][1][k+1].State;
                ktmp = tmp + H[cur][1][k+1].Value + (vit->A[i][preState]);
                if(ktmp > score)
                    arg = k, score = ktmp;
            }
            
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
        score = H[cur][1][1].Value; arg = 0;
        for(register int i = BeamSearchWidth / 2+1; i < BeamSearchWidth; ++i)
        {
            if(H[cur][1][i+1].Value > score)
                arg = i, score = H[cur][1][i+1].Value;
        }

        vit->Ans[R] = H[cur][1][arg+1].State;
        for(register int i = 0; i+1 < (*N); ++i)
        {
            vit->Ans[midpoint[i]] = H[cur][i][arg+1].T3_State;
        }
    }
    else
    {
        element *Hcur; arg = vit->Ans[R];
        for(register int i = 0; i+1 < (*N); ++i)
        {
            Hcur = H[cur][i];
            vit->Ans[midpoint[i]] = Find_T3_State(&Hcur,arg);
        }
    }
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
            tmp = (vit->Pi[i]) + (vit->B[T][i]);
            generate_state_heap(tmp, i, &Hpre, -1);
        }
    }
    else
    {
        element *Hpre = H[0];
        ElementType tmp;
        register int state = vit->Ans[L-1];
        for(register int i = 0; i < K_STATE; ++i)
        {
            tmp = (vit->A[i][state]) + (vit->B[T][i]);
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
            score = ElementTypeNegMin; arg = -1; tmp = (vit->B[T][i]);
            for(register int k = 0; k < BeamSearchWidth; ++k)
            {
                int preState = H[cur][k+1].State;
                ktmp = tmp + H[cur][k+1].Value + (vit->A[i][preState]);
                if(ktmp > score)
                    arg = k, score = ktmp;
            }
            element *Hcur = H[cur^1];
            generate_state_heap(score, i, &Hcur,  (j > midpoint+1 ? H[cur][arg+1].T3_State : H[cur][arg+1].State));
        }

        cur ^= 1;
    }

    if(L == 0 && R == obserRouteLEN-1)
    {
        score = H[cur][1].Value; arg = 0;
        for(register int i = BeamSearchWidth / 2+1; i < BeamSearchWidth; ++i)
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
        vit->Ans[midpoint] = Find_T3_State(&Hcur,arg);
    }
}

void *worker(void *arg) {
    WorkerContext *ctx = (WorkerContext*)arg;
    int my_id = ctx->thread_id;
    
    element H[2][BeamSearchWidth+1];
    int is_active = 1;

    while (1) {
        // 先尝试从自己的本地队列底部弹出任务 (无锁，速度极快)
        int task = pop_bottom(&deques[my_id]);
        
        // 自己没活了，去偷别人的
        if (task == -1) {
            for (int i = 1; i < MAX_THREADS; ++i) {
                int victim = (my_id + i) % MAX_THREADS;
                task = steal(&deques[victim]);
                if (task != -1) break; // 偷到了，马上开工
            }
        }

        if (task != -1) {
            // 拿到任务了，唤醒自己状态
            if (!is_active) {
                atomic_fetch_add_explicit(&active_threads, 1, memory_order_seq_cst);
                is_active = 1;
            }

            int L = transL(task), R = transR(task);
            int mid = (L + R) >> 1;
            nvviter(L, R, mid, H);

            if (R <= L + 1) continue;

            // 拆分出的新任务放到自己的本地队列
            push_bottom(&deques[my_id], transQ(L, mid));
            if (R > mid + 1) {
                push_bottom(&deques[my_id], transQ(mid + 1, R));
            }
        } else {
            // 本地没活，且偷不到，宣布自己陷入沉睡
            if (is_active) {
                atomic_fetch_sub_explicit(&active_threads, 1, memory_order_seq_cst);
                is_active = 0;
            }
            
            // 分布式终止检测：如果所有人都在沉睡，说明任务已被彻底消化完毕
            if (atomic_load_explicit(&active_threads, memory_order_seq_cst) == 0) {
                break;
            }

            // 轻量级流水线暂停
            #if defined(__x86_64__) || defined(__i386__)
                _mm_pause();
            #elif defined(__aarch64__)
                __asm__ volatile("yield" ::: "memory");
            #else
                sched_yield();
            #endif
        }
    }
    return NULL;
}

void calc() {
    int N = MAX_THREADS;
    
    atomic_init(&active_threads, MAX_THREADS);
    for (int i = 0; i < MAX_THREADS; i++) {
        atomic_init(&deques[i].top, 0);
        atomic_init(&deques[i].bottom, 0);
        workers[i].thread_id = i;
    }

    if (N > 2 && obserRouteLEN >= N << 1) {
        int midpoint[N-1];
        element H[2][N-1][BeamSearchWidth+1];
        
        struct timespec time3 = {0, 0}, time4 = {0, 0};
        clock_gettime(CLOCK_REALTIME, &time3);
        nvviterNdivide(0, obserRouteLEN-1, &N, midpoint, H);
        clock_gettime(CLOCK_REALTIME, &time4);
        printf("Fime: %lf \n", (time4.tv_sec - time3.tv_sec) + (time4.tv_nsec - time3.tv_nsec)*1e-9);

        // 初始化分布：精准地将切分后的初始任务塞进对应线程的私有队列里
        push_bottom(&deques[0], transQ(0, midpoint[0]));
        for(register int i = 0; i + 2 < N; ++i) {
            push_bottom(&deques[i + 1], transQ(midpoint[i] + 1, midpoint[i + 1]));
        }
        push_bottom(&deques[N - 1], transQ(midpoint[N - 2] + 1, obserRouteLEN - 1));
    } else {
        push_bottom(&deques[0], transQ(0, obserRouteLEN - 1));
    }

    // 启动多线程
    for (int i = 0; i < MAX_THREADS; i++) {
        pthread_create(&workers[i].thread, NULL, worker, &workers[i]);
    }
    for (int i = 0; i < MAX_THREADS; i++) {
        pthread_join(workers[i].thread, NULL);
    }
}


long long predict_memory() {
    long long predicted = 0;

    // 1. 堆内存：VIT 结构体内部各字段详细拆解
    long long vit_size = 0;
    vit_size += (long long)K_STATE * sizeof(ElementType);               // Pi 数组
    vit_size += (long long)K_STATE * K_STATE * sizeof(ElementType);     // A 二维数组
    vit_size += (long long)T_STATE * K_STATE * sizeof(ElementType);     // B 二维数组
    vit_size += (long long)obserRouteLEN * sizeof(int);                 // Obroute 数组
    vit_size += (long long)obserRouteLEN * sizeof(int);                 // Ans 数组
    vit_size += sizeof(int);                                            // memory_bytes 变量
    vit_size = (vit_size + 7) & ~7;                                     // 结构体 8 字节对齐
    predicted += vit_size;

    // 2. 全局/BSS段：Lock-free 数据结构与线程池控制块
    long long global_size = 0;
    
    // 2.1 deques 数组 (每个 WSDeque 受到 alignas(64) 严格对齐)
    long long single_deque_size = 0;
    single_deque_size += CACHE_LINE_SIZE;                               // top (alignas 64)
    single_deque_size += CACHE_LINE_SIZE;                               // bottom (alignas 64)
    single_deque_size += (long long)WS_Q_SIZE * sizeof(atomic_int);     // tasks 数组 (1024 * 4 = 4096 字节)
    single_deque_size += CACHE_LINE_SIZE;                               // 尾部防伪共享的 padding
    // 整体按缓存行大小对齐 (64字节)
    single_deque_size = (single_deque_size + CACHE_LINE_SIZE - 1) & ~(CACHE_LINE_SIZE - 1); 
    global_size += single_deque_size * MAX_THREADS;

    // 2.2 workers 数组 (WorkerContext 结构体)
    long long worker_ctx_size = 0;
    worker_ctx_size += sizeof(pthread_t);                               // thread (通常 8 字节)
    worker_ctx_size += sizeof(int);                                     // thread_id (4 字节)
    worker_ctx_size = (worker_ctx_size + 7) & ~7;                       // 8字节对齐 (补齐到 16 字节)
    global_size += worker_ctx_size * MAX_THREADS;

    // 2.3 active_threads 全局原子变量 (alignas 64)
    global_size += CACHE_LINE_SIZE; 
    global_size += sizeof(VIT*);                                        // 全局指针
    predicted += global_size;

    // 3. element 结构体大小预计算 (用于 Beam Search 堆)
    // Value: double(8字节), State: int(4字节), T3_State: int(4字节)
    long long element_size = sizeof(ElementType) + sizeof(int) + sizeof(int);
    element_size = (element_size + 7) & ~7;                             // 刚好是 16 字节对齐

    // 4. 主线程栈内存：calc() 函数中的 VLA (变长数组) 开销
    long long main_stack = 0;
    if (MAX_THREADS > 2 && obserRouteLEN >= (MAX_THREADS << 1)) {
        main_stack += (MAX_THREADS - 1) * sizeof(int);                  // midpoint 数组
        
        // nvviterNdivide 函数中的波束搜索堆：element H[2][N-1][BeamSearchWidth+1]
        long long h_array_size = 2 * (MAX_THREADS - 1) * (BeamSearchWidth + 1) * element_size;
        main_stack += h_array_size;
    }
    predicted += main_stack;

    // 5. 子线程栈内存：各个 worker 线程中的局部数组开销
    // 每个线程都在 worker() 中开辟了 element H[2][BeamSearchWidth+1]
    long long single_worker_stack = 2 * (BeamSearchWidth + 1) * element_size;
    long long total_worker_stacks = MAX_THREADS * single_worker_stack;
    predicted += total_worker_stacks;

    // 6. OS 及 C 运行时库 (libc, libpthread) 基础上下文开销估算
    long long os_overhead = 2500 * 1024; // 约 2.5 MB (涵盖 pthreads 内部结构、标准输入输出缓冲等)
    predicted += os_overhead;

    return predicted;
}

int main() {
    vit = create_vit();
    struct timespec time1 = {0, 0}, time2 = {0, 0};
    
    clock_gettime(CLOCK_REALTIME, &time1);
    calc();
    clock_gettime(CLOCK_REALTIME, &time2); 
    
    printf("time: %lf \n", (time2.tv_sec - time1.tv_sec) + (time2.tv_nsec - time1.tv_nsec)*1e-9);
    vit->memory_bytes = predict_memory();
    printAns(vit);

    struct rusage usage;
    if (getrusage(RUSAGE_SELF, &usage) == 0) {
        printf("User CPU time: %ld.%06ld seconds\n", usage.ru_utime.tv_sec, usage.ru_utime.tv_usec);
        printf("System CPU time: %ld.%06ld seconds\n", usage.ru_stime.tv_sec, usage.ru_stime.tv_usec);
        printf("Max RSS memory: %ld KB\n", usage.ru_maxrss);
        printf("Page faults (hard): %ld\n", usage.ru_majflt);
    }
    
    delete_vit(vit);
    return 0;
}