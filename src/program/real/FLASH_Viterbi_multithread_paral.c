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
#define K_STATE 1024
#define T_FRAME 308
#define LABEL_LEN 16
#define MAX_THREADS 5
const int obserRouteLEN = T_FRAME;

const char data_path[] = "../../input/real/";

void getAddress(char *buffer, size_t size, const char *stype, const char* fileName) {
    if (fileName) {
        snprintf(buffer, size, "%s%s", data_path, fileName);
    } else {
        snprintf(buffer, size, "%s%s.txt", data_path, stype);
    }
}

#define SW_WARM_UP 50
#define SW_LOOK_AHEAD 50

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
    ElementType B[T_FRAME][K_STATE];
    int Obroute[T_FRAME];
    int Ans[T_FRAME];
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

void InitElement(VIT *vit, char *stype, const char* specificFile) {
    char path[256];
    getAddress(path, sizeof(path), stype, specificFile);
    
    FILE *fpRead = fopen(path, "r");
    if (fpRead == NULL) {
        fprintf(stderr, "[Error] Cannot open file: %s\n", path);
        exit(1);
    }

    if (strcmp(stype, "Pi") == 0) {
        for (int i = 0; i < K_STATE; ++i) fscanf(fpRead, "%lf", &(vit->Pi[i]));
    } 
    else if (strcmp(stype, "A") == 0) {
        for (int i = 0; i < K_STATE; ++i)
            for (int j = 0; j < K_STATE; ++j) fscanf(fpRead, "%lf", &(vit->A[j][i]));
    } 
    else if (strcmp(stype, "B") == 0) {
        for (int i = 0; i < T_FRAME; ++i)
            for (int j = 0; j < K_STATE; ++j) fscanf(fpRead, "%lf", &(vit->B[i][j]));
    }
    fclose(fpRead);
}

VIT* create_vit(const char* b_file) {
    VIT* vit = (VIT*)malloc(sizeof(VIT));
    if (vit == NULL) { perror("malloc failed"); exit(1); }

    InitElement(vit, "Pi", "Pi.txt");
    InitElement(vit, "A", "A.txt");
    InitElement(vit, "B", b_file);
    for(int i = 0; i < T_FRAME; ++i)
        vit->Obroute[i] = i;

    vit->memory_bytes = 0;
    for(register int i = 0; i < K_STATE; ++i) vit->Pi[i] = log(vit->Pi[i]);
    for(register int i = 0; i < K_STATE; ++i)
        for(register int j = 0; j < K_STATE; ++j) vit->A[i][j] = log(vit->A[i][j]);
    for(register int i = 0; i < T_FRAME; ++i)
        for(register int j = 0; j < K_STATE; ++j) vit->B[i][j] = log(vit->B[i][j]);

    return vit;
}

static inline void delete_vit(VIT *vit) { if(vit) free(vit); }

static inline void printAns(VIT *vit) {
    printf("path: [");
    for(int i = 0; i < obserRouteLEN; ++i) printf("%d ", vit->Ans[i]);
    puts("]");
    printf("memory: %d\n", vit->memory_bytes);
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
            nvviter(L, R, mid, T1, T2);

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

typedef struct {
    int target_idx;
} SW_Task;

void* sw_worker(void* arg) {
    SW_Task* task = (SW_Task*)arg;
    int target = task->target_idx;
    
    // 确定滑动窗口边界的左端点
    int L = target - SW_WARM_UP;
    if (L < 0) L = 0;
    
    // 初始右端点先设定为一个基本的 look_ahead
    int R = target + SW_LOOK_AHEAD;
    if (R >= obserRouteLEN) R = obserRouteLEN - 1;

    ElementType T1[2][K_STATE];
    int T2[2][K_STATE]; // 记录回溯到 target 位置的状态

    int T_obs = vit->Obroute[L];
    if (L == 0) {
        for (int i = 0; i < K_STATE; ++i) T1[0][i] = vit->Pi[i] + vit->B[T_obs][i];
    } else {
        // L > 0 时，没有先验概率，只能假定均匀分布
        for (int i = 0; i < K_STATE; ++i) 
            T1[0][i] = vit->B[T_obs][i];
    }

    int cur = 0;
    int current_idx = L + 1;

    // 将 for 循环改为 while，以便在未收敛时动态向后推进
    while (current_idx < obserRouteLEN) {
        T_obs = vit->Obroute[current_idx];
        
        for (int i = 0; i < K_STATE; ++i) {
            ElementType score = ElementTypeNegMin;
            int arg_max = -1;
            ElementType tmp = vit->B[T_obs][i];
            
            for (int k = 0; k < K_STATE; ++k) {
                ElementType ktmp = tmp + T1[cur][k] + vit->A[i][k];
                if (ktmp > score) {
                    score = ktmp;
                    arg_max = k;
                }
            }
            T1[cur^1][i] = score;
            
            // 核心逻辑：记录当前状态回溯到 target 时到底是哪个状态
            if (current_idx == target) {
                T2[cur^1][i] = i; // 刚好在 target 时，自己就是结果
            } else if (current_idx > target) {
                T2[cur^1][i] = T2[cur][arg_max]; // 继承上一层的 target 回溯结果
            }
        }
        
        cur ^= 1;

        // 当越过最小的 look_ahead 后，开始检查路径是否在 target 处收敛
        if (current_idx >= target + SW_LOOK_AHEAD) {
            int converged = 1;
            int first_traceback = T2[cur][0];
            
            for (int i = 1; i < K_STATE; ++i) {
                if (T2[cur][i] != first_traceback) {
                    converged = 0;
                    break;
                }
            }
            
            // 如果所有 K_STATE 个状态回溯到 target 都是同一个状态，说明已收敛，可以提前退出！
            if (converged) {
                vit->Ans[target] = first_traceback;
                return NULL;
            }
        }
        
        current_idx++;
    }

    // 如果一直推到了序列末尾依然没有完全收敛（极其罕见，通常发生在强干扰数据中）
    // 则回退到最初始的逻辑：取末尾最大概率的状态，回溯它的结果
    ElementType max_score = T1[cur][0];
    int best_state = 0;
    for (int i = 1; i < K_STATE; ++i) {
        if (T1[cur][i] > max_score) {
            max_score = T1[cur][i];
            best_state = i;
        }
    }

    if (current_idx - 1 == obserRouteLEN - 1) {
        vit->Ans[obserRouteLEN - 1] = best_state;
    }

    if (target < obserRouteLEN - 1) {
        vit->Ans[target] = T2[cur][best_state];
    }
    
    return NULL;
}
void calc() {
    int N = MAX_THREADS;
    vit->memory_bytes = 0;
    
    atomic_init(&active_threads, MAX_THREADS);
    for (int i = 0; i < MAX_THREADS; i++) {
        atomic_init(&deques[i].top, 0);
        atomic_init(&deques[i].bottom, 0);
        workers[i].thread_id = i;
    }

    if (N > 2 && obserRouteLEN >= N << 1) {
        int midpoint[N];
        struct timespec time3 = {0, 0}, time4 = {0, 0};
        clock_gettime(CLOCK_REALTIME, &time3);
        
        // 1. 均匀划分断点，保证负载均衡
        int gap_length = (obserRouteLEN - 1) / N;
        int gap_extra = (obserRouteLEN - 1) % N;
        midpoint[0] = gap_length;
        if(gap_extra) { --gap_extra; ++midpoint[0]; }
        for(int i = 1; i + 1 < N; ++i) {
            midpoint[i] = midpoint[i-1] + gap_length;
            if(gap_extra) { --gap_extra; ++midpoint[i]; }
        }
        if(midpoint[N-2] + SW_LOOK_AHEAD < obserRouteLEN - 1)
            midpoint[N-1] = obserRouteLEN - 1;
        else
            N--;

        // 2. 第一次处理（滑动窗口）：并行派发 N 个线程计算边界锚点
        pthread_t sw_threads[N];
        SW_Task sw_tasks[N];
        for(int i = 0; i < N; ++i) {
            sw_tasks[i].target_idx = midpoint[i];
            pthread_create(&sw_threads[i], NULL, sw_worker, &sw_tasks[i]);
        }
        
        // 主线程等待所有滑动窗口线程完成边界破译
        for(int i = 0; i < N; ++i) {
            pthread_join(sw_threads[i], NULL);
        }

        clock_gettime(CLOCK_REALTIME, &time4);
        printf("Fime: %lf \n", (time4.tv_sec - time3.tv_sec) + (time4.tv_nsec - time3.tv_nsec)*1e-9);

        // 3. 将计算好边界的确切分段塞进对应线程的私有队列里，触发 Work-Stealing 引擎
        push_bottom(&deques[0], transQ(0, midpoint[0]));
        for(register int i = 0; i + 2 < MAX_THREADS; ++i) {
            push_bottom(&deques[i + 1], transQ(midpoint[i] + 1, midpoint[i + 1]));
        }
        push_bottom(&deques[N - 1], transQ(midpoint[N - 2] + 1, obserRouteLEN - 1));

        vit->memory_bytes = sizeof(midpoint) + sizeof(SW_Task)*(N);
    } else {
        push_bottom(&deques[0], transQ(0, obserRouteLEN - 1));
    }

    // 启动多线程进行核心段计算 (Work-Stealing 引擎)
    for (int i = 0; i < MAX_THREADS; i++) {
        pthread_create(&workers[i].thread, NULL, worker, &workers[i]);
    }
    for (int i = 0; i < MAX_THREADS; i++) {
        pthread_join(workers[i].thread, NULL);
    }

    int tmp = MAX_THREADS * (2 * K_STATE * sizeof(ElementType) + 2 * K_STATE * sizeof(int));
    if(tmp > vit->memory_bytes) vit->memory_bytes = tmp;
    vit->memory_bytes += sizeof(WorkerContext) * MAX_THREADS + sizeof(WSDeque) * MAX_THREADS;
}

int main(int argc, char *argv[]) {
    const char *target_file = (argc > 1) ? argv[1] : "DR1_MJSW0_SA1_B.txt";
    vit = create_vit(target_file);
    struct timespec time1 = {0, 0}, time2 = {0, 0};
    
    clock_gettime(CLOCK_REALTIME, &time1);
    calc();
    clock_gettime(CLOCK_REALTIME, &time2); 
    
    printf("time: %lf \n", (time2.tv_sec - time1.tv_sec) + (time2.tv_nsec - time1.tv_nsec)*1e-9);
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