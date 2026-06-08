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

#ifndef ENABLE_STATS
#define ENABLE_STATS 1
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

// Work-Stealing Deque 配置 (容量必须是 2 的幂)
#define WS_Q_SIZE 1024
#define WS_Q_MASK (WS_Q_SIZE - 1)

typedef double ElementType;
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

#if ENABLE_STATS
typedef struct {
    long long tasks_done;
    long long steal_attempts;
    long long steal_successes;
    long long idle_loops;
    double active_time;
} SchedulerStats;

SchedulerStats scheduler_stats[MAX_THREADS];

static inline double elapsed_seconds(struct timespec start, struct timespec end) {
    return (end.tv_sec - start.tv_sec) + (end.tv_nsec - start.tv_nsec) * 1e-9;
}

static void reset_scheduler_stats(void) {
    for (int i = 0; i < MAX_THREADS; ++i) {
        scheduler_stats[i].tasks_done = 0;
        scheduler_stats[i].steal_attempts = 0;
        scheduler_stats[i].steal_successes = 0;
        scheduler_stats[i].idle_loops = 0;
        scheduler_stats[i].active_time = 0.0;
    }
}

static void print_scheduler_stats(double task_stage_time) {
    long long steal_attempts = 0, steal_successes = 0, idle_loops = 0;
    for (int i = 0; i < MAX_THREADS; ++i) {
        steal_attempts += scheduler_stats[i].steal_attempts;
        steal_successes += scheduler_stats[i].steal_successes;
        idle_loops += scheduler_stats[i].idle_loops;
    }

    printf("task_stage_time: %lf\n", task_stage_time);
    printf("tasks_per_thread: [");
    for (int i = 0; i < MAX_THREADS; ++i) printf("%lld ", scheduler_stats[i].tasks_done);
    puts("]");
    printf("steal_attempts: %lld\n", steal_attempts);
    printf("steal_successes: %lld\n", steal_successes);
    printf("idle_loops: %lld\n", idle_loops);
    printf("active_time_per_thread: [");
    for (int i = 0; i < MAX_THREADS; ++i) printf("%lf ", scheduler_stats[i].active_time);
    puts("]");
}
#endif

const int disdis = (1<<14)-1;
static inline int transQ(int L, int R) { return (L<<14) | R; }
static inline int transL(int q) { return q >> 14; }
static inline int transR(int q) { return q & disdis; }

// --- Work-Stealing Deque 操作 ---

// 仅由拥有该队列的线程调用：从尾部压入任务
static inline void push_bottom(WSDeque *q, int task) {
    int b = atomic_load_explicit(&q->bottom, memory_order_relaxed);
    atomic_store_explicit(&q->tasks[b & WS_Q_MASK], task, memory_order_relaxed);
    // 保证任务写入在更新 bottom 前对其他线程可见
    atomic_store_explicit(&q->bottom, b + 1, memory_order_release);
}

// 仅由拥有该队列的线程调用：从尾部弹出任务
static inline int pop_bottom(WSDeque *q) {
    int b = atomic_load_explicit(&q->bottom, memory_order_relaxed) - 1;
    atomic_store_explicit(&q->bottom, b, memory_order_relaxed);
    
    // 强制顺序一致性屏障，防止与 steal 产生竞争
    atomic_thread_fence(memory_order_seq_cst);
    int t = atomic_load_explicit(&q->top, memory_order_relaxed);
    
    if (t <= b) {
        int task = atomic_load_explicit(&q->tasks[b & WS_Q_MASK], memory_order_relaxed);
        if (t == b) {
            // 队列仅剩最后一个元素，可能与窃取者发生冲突
            if (!atomic_compare_exchange_strong_explicit(&q->top, &t, t + 1, memory_order_seq_cst, memory_order_relaxed)) {
                task = -1; // 竞争失败，被偷走了
            }
            atomic_store_explicit(&q->bottom, b + 1, memory_order_relaxed);
        }
        return task;
    } else {
        // 队列为空
        atomic_store_explicit(&q->bottom, b + 1, memory_order_relaxed);
        return -1;
    }
}

// 供其他空闲线程调用：从头部窃取任务
static inline int steal(WSDeque *q) {
    int t = atomic_load_explicit(&q->top, memory_order_acquire);
    atomic_thread_fence(memory_order_seq_cst);
    int b = atomic_load_explicit(&q->bottom, memory_order_acquire);
    
    if (t < b) {
        int task = atomic_load_explicit(&q->tasks[t & WS_Q_MASK], memory_order_relaxed);
        // 尝试 CAS 修改头部指针
        if (atomic_compare_exchange_strong_explicit(&q->top, &t, t + 1, memory_order_seq_cst, memory_order_relaxed)) {
            return task; // 窃取成功
        }
    }
    return -1; // 窃取失败
}

// --- 初始化与核心计算层 ---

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

static inline void delete_vit(VIT *vit) { if(vit) free(vit); }

static inline void printAns(VIT *vit) {
    printf("path: [");
    for(int i = 0; i < obserRouteLEN; ++i) printf("%d ", vit->Ans[i]);
    puts("]");
    printf("memory: %d\n", vit->memory_bytes);
}

// 保持你原有的拆分计算逻辑不变
void nvviterNdivide(int L, int R, int *N, int *midpoint, ElementType T1[2][K_STATE], int T2[2][(*N) - 1][K_STATE]) {
    int T = vit->Obroute[L];
    int gap_length = (R - L) / (*N), gap_extra = (R - L) % (*N);
    midpoint[0] = L + gap_length;
    if(gap_extra) --gap_extra, ++midpoint[0];
    for(register int i = 1; i+1 < (*N); ++i) {
        midpoint[i] = midpoint[i-1] + gap_length;
        if(gap_extra) --gap_extra, ++midpoint[i];
    }

    if(L == 0) {
        for(register int i = 0; i < K_STATE; ++i) T1[0][i] = (vit->Pi[i]) + (vit->B[T][i]);
    } else {
        register int state = vit->Ans[L-1];
        for(register int i = 0; i < K_STATE; ++i) T1[0][i] = (vit->A[i][state]) + (vit->B[T][i]);
        for(register int j = 0; j+1 < (*N); ++j)
            for(register int i = 0; i < K_STATE; ++i) T2[0][j][i] = state;
    }

    register ElementType score, tmp, ktmp;
    register int arg, cur = 0;
    for(register int j = L+1, p = -1; j <= R; ++j) {
        T = vit->Obroute[j];
        while(p+2 < (*N) && j > midpoint[p+1]+1) ++p;

        for(register int i = 0; i < K_STATE; ++i) {
            score = ElementTypeNegMin; arg = -1; tmp = (vit->B[T][i]);
            for(register int k = 0; k < K_STATE; ++k) {
                ktmp = tmp + T1[cur][k] + (vit->A[i][k]);
                if(ktmp > score) arg = k, score = ktmp;
            }
            T1[cur^1][i] = score;

            for(register int k = 0; k <= p; ++k) T2[cur^1][k][i] = T2[cur][k][arg];
            for(register int k = p+1; k+1 < (*N); ++k) T2[cur^1][k][i] = arg;
        }
        cur ^= 1;
    }

    arg = vit->Ans[R];
    if(L == 0 && R == obserRouteLEN-1) {
        score = T1[cur][0]; arg = 0;
        for(register int i = 1; i < K_STATE; ++i) {
            if(T1[cur][i] > score) arg = i, score = T1[cur][i];
        }
        vit->Ans[R] = arg;
    }

    for(register int i = 0; i+1 < (*N); ++i) vit->Ans[midpoint[i]] = T2[cur][i][arg];
}

void nvviter(int L, int R, int midpoint, ElementType T1[2][K_STATE], int T2[2][K_STATE]) {
    int T = vit->Obroute[L];
    if(L == 0) {
        for(register int i = 0; i < K_STATE; ++i) T1[0][i] = (vit->Pi[i]) + (vit->B[T][i]);
    } else {
        register int state = vit->Ans[L-1];
        for(register int i = 0; i < K_STATE; ++i) {
            T1[0][i] = (vit->A[i][state]) + (vit->B[T][i]);
            T2[0][i] = state;
        }
    }
    if (L == R) {
        if (L == 0 || vit->Ans[L] < 0 || vit->Ans[L] >= K_STATE) {
            ElementType best_score = T1[0][0];
            int best_state = 0;
            for (register int i = 1; i < K_STATE; ++i) {
                if (T1[0][i] > best_score) best_state = i, best_score = T1[0][i];
            }
            vit->Ans[L] = best_state;
        }
        return;
    }


    register ElementType score, tmp, ktmp;
    register int arg, cur = 0;
    for(register int j = L+1; j <= R; ++j) {
        T = vit->Obroute[j];
        for(register int i = 0; i < K_STATE; ++i) {
            score = ElementTypeNegMin; arg = -1; tmp = (vit->B[T][i]);
            for(register int k = 0; k < K_STATE; ++k) {
                ktmp = tmp + T1[cur][k] + (vit->A[i][k]);
                if(ktmp > score) arg = k, score = ktmp;
            }
            T1[cur^1][i] = score;
            T2[cur^1][i] = (j > midpoint+1 ? T2[cur][arg] : arg);
        }
        cur ^= 1;
    }

    arg = vit->Ans[R];
    if(L == 0 && R == obserRouteLEN-1) {
        score = T1[cur][0]; arg = 0;
        for(register int i = 1; i < K_STATE; ++i) {
            if(T1[cur][i] > score) arg = i, score = T1[cur][i];
        }
        vit->Ans[R] = arg;
    }
    vit->Ans[midpoint] = T2[cur][arg];
}

// 2. 使用工作窃取模式的线程引擎
void *worker(void *arg) {
    WorkerContext *ctx = (WorkerContext*)arg;
    int my_id = ctx->thread_id;
    
    ElementType T1[2][K_STATE];
    int T2[2][K_STATE];
    int is_active = 1;
#if ENABLE_STATS
    struct timespec active_start, active_end;
#endif

    while (1) {
        // 先尝试从自己的本地队列底部弹出任务 (无锁，速度极快)
        int task = pop_bottom(&deques[my_id]);
        
        // 自己没活了，去偷别人的
        if (task == -1) {
            for (int i = 1; i < MAX_THREADS; ++i) {
                int victim = (my_id + i) % MAX_THREADS;
#if ENABLE_STATS
                scheduler_stats[my_id].steal_attempts++;
#endif
                task = steal(&deques[victim]);
                if (task != -1) {
#if ENABLE_STATS
                    scheduler_stats[my_id].steal_successes++;
#endif
                    break;
                } // 偷到了，马上开工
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
#if ENABLE_STATS
            clock_gettime(CLOCK_REALTIME, &active_start);
#endif
            nvviter(L, R, mid, T1, T2);
#if ENABLE_STATS
            clock_gettime(CLOCK_REALTIME, &active_end);
            scheduler_stats[my_id].tasks_done++;
            scheduler_stats[my_id].active_time += elapsed_seconds(active_start, active_end);
#endif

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

#if ENABLE_STATS
            scheduler_stats[my_id].idle_loops++;
#endif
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
    for (int i = 0; i < obserRouteLEN; ++i) vit->Ans[i] = -1;
    
    atomic_init(&active_threads, MAX_THREADS);
#if ENABLE_STATS
    reset_scheduler_stats();
#endif
    for (int i = 0; i < MAX_THREADS; i++) {
        atomic_init(&deques[i].top, 0);
        atomic_init(&deques[i].bottom, 0);
        workers[i].thread_id = i;
    }

    if (N > 2 && obserRouteLEN >= N << 1) {
        int midpoint[N-1];
        ElementType T1[2][K_STATE];
        int T2[2][N - 1][K_STATE];
        
        struct timespec time3 = {0, 0}, time4 = {0, 0};
        clock_gettime(CLOCK_REALTIME, &time3);
        nvviterNdivide(0, obserRouteLEN-1, &N, midpoint, T1, T2);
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
#if ENABLE_STATS
    struct timespec task_time_start, task_time_end;
    clock_gettime(CLOCK_REALTIME, &task_time_start);
#endif
    for (int i = 0; i < MAX_THREADS; i++) {
        pthread_create(&workers[i].thread, NULL, worker, &workers[i]);
    }
    for (int i = 0; i < MAX_THREADS; i++) {
        pthread_join(workers[i].thread, NULL);
    }
#if ENABLE_STATS
    clock_gettime(CLOCK_REALTIME, &task_time_end);
    print_scheduler_stats(elapsed_seconds(task_time_start, task_time_end));
#endif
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
    vit_size = (vit_size + 7) & ~7;                                     // 8字节对齐
    predicted += vit_size;

    // 2. 全局/BSS段：Lock-free 数据结构与线程池控制块
    long long global_size = 0;
    
    // 2.1 deques 数组 (每个 WSDeque 受到 alignas(64) 严格对齐)
    long long single_deque_size = 0;
    single_deque_size += CACHE_LINE_SIZE;                               // top (alignas 64)
    single_deque_size += CACHE_LINE_SIZE;                               // bottom (alignas 64)
    single_deque_size += (long long)WS_Q_SIZE * sizeof(atomic_int);     // tasks 数组 (1024 * 4 = 4096 字节)
    single_deque_size += CACHE_LINE_SIZE;                               // 尾部防伪共享的 padding
    // 整体按缓存行大小对齐
    single_deque_size = (single_deque_size + CACHE_LINE_SIZE - 1) & ~(CACHE_LINE_SIZE - 1); 
    global_size += single_deque_size * MAX_THREADS;

    // 2.2 workers 数组 (WorkerContext 结构体)
    long long worker_ctx_size = 0;
    worker_ctx_size += sizeof(pthread_t);                               // thread
    worker_ctx_size += sizeof(int);                                     // thread_id
    worker_ctx_size = (worker_ctx_size + 7) & ~7;                       // 8字节对齐
    global_size += worker_ctx_size * MAX_THREADS;

    // 2.3 active_threads 全局原子变量 (alignas 64)
    global_size += CACHE_LINE_SIZE; 
    predicted += global_size;

    // 3. 主线程栈内存：calc() 函数中的 VLA (变长数组) 开销
    long long main_stack = 0;
    if (MAX_THREADS > 2 && obserRouteLEN >= (MAX_THREADS << 1)) {
        main_stack += (MAX_THREADS - 1) * sizeof(int);                  // midpoint 数组
        main_stack += 2 * K_STATE * sizeof(ElementType);                // T1 数组
        main_stack += 2 * (MAX_THREADS - 1) * K_STATE * sizeof(int);    // T2 数组
    }
    predicted += main_stack;

    // 4. 子线程栈内存：各个 worker 线程循环体外的局部变量
    long long worker_stacks = MAX_THREADS * (2 * K_STATE * sizeof(ElementType) + 2 * K_STATE * sizeof(int));
    predicted += worker_stacks;

    // 5. OS 及库函数基础环境开销估算 (libc, libpthread 等)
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