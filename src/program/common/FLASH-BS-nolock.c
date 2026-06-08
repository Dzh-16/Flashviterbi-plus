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
#define FLASH_HAS_ATOMIC_Q 1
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

#ifndef BEAM_SEARCH_WIDTH
#define BEAM_SEARCH_WIDTH K_STATE
#endif

const int BeamSearchWidth = BEAM_SEARCH_WIDTH;
const char data_path[] = DATA_PATH_LITERAL;
const char data_suffix[] = DATA_SUFFIX_LITERAL;
#define CACHE_LINE_SIZE 64

typedef double ElementType;
typedef int Status;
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

/// Max heap related///////////////////////////////////////////////////////////////////////////////////////////////////////////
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
    int total = (*heap)[0].Value; // Get total number of elements in heap

    for (int i = 1; i <= total; i++)
    {
        if ((*heap)[i].State == state)
        {
            return (*heap)[i].T3_State; // If matching state found, return corresponding T3_State value
        }
    }

    return -1; // If no matching state found, return -1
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
    /// Find last non-leaf node
    int child = 2, parent = 1;
    for (int node = total / 2; node > 0; node--)
    {
        parent = node;
        child = 2 * node;
        // int max_node = 2 * node + 1;
        element temp = *((*heap) + parent);     // Save current parent node
        // for (; child <= total; child *= 2, max_node = 2 * parent + 1)
        for (; child <= total; child *= 2)
        {
            if (child + 1 <= total && (*((*heap) + child)).Value > (*((*heap) + child + 1)).Value)       //Find smaller child node
            {
                child++;
            }
            if (temp.Value <= (*((*heap) + child)).Value)       //If parent node <= smallest child node, heap property satisfied, break loop
            { // Changed from < to <=, no swap for child nodes equal to parent
                break;
            }
            *((*heap) + parent) = *((*heap) + child);
            parent = child;
        }
        *((*heap) + parent) = temp;     //Assign value to parent node position, *heap is heap head address, plus parent position is parent address, then * gets value
    }
}

// **
//  * Replace smallest element in heap and maintain min heap property
//  * @param heap Min heap
//  * @param newValue New replacement value
//  * @param newState New state
//  */
void replace_min_heap_element(element **heap, ElementType newValue, int newState, int newT3_State)
{
    // Replace heap top element with new value
    (*heap)[1].Value = newValue;
    (*heap)[1].State = newState;
    (*heap)[1].T3_State = newT3_State;

    int total = (*heap)[0].Value; // Total element count
    int parent = 1;
    int child = 2;

    // Top-down heap adjustment
    while (child <= total)
    {
        // Find smaller of left/right child nodes
        if (child + 1 <= total && (*heap)[child].Value > (*heap)[child + 1].Value)
        {
            child++;
        }

        // If parent <= smallest child, heap property satisfied
        if ((*heap)[parent].Value <= (*heap)[child].Value)
        {
            break;
        }

        // Swap parent and child
        element temp = (*heap)[parent];
        (*heap)[parent] = (*heap)[child];
        (*heap)[child] = temp;

        parent = child;
        child *= 2;
    }
}

Status generate_state_heap(ElementType probability_i, int i, element **heap_total, int T3_State)
{
    element *num = *heap_total;      // Position storing tree count
    element *position = *heap_total; // Current node position in tree
    position = position + i + 1;     // positi moves back i+1 positions each time, already calculated i points
    if (i < BeamSearchWidth - 1)
    { // When tree not full
        insert_binary_tree(position, probability_i, i, T3_State);
        (*num).Value++;
        // Output result after insertion, for testing
        //  printf("total number is %d ,new element is %lf  ,state is %d  ,T3 State is%d\n",(int)((*num).Value),(*position).Value,(*position).State,(*position).T3_State);
        return 0;
    }
    else if (i == BeamSearchWidth - 1)
    { // Tree just filled
        insert_binary_tree(position, probability_i, i, T3_State);
        (*num).Value++;
        // Output result after insertion, for testing
        //  printf("\ntotal number is %d  ,new element is %lf  ,state is %d  \n",(int)((*num).Value),(*position).Value,(*position).State);
        create_min_heap(heap_total);
        // Output sorted result, for testing
        //  print_heap_element(heap_total);
        return 0;
    }
    else
    { // Tree full, and next element > min value, replace and output 1
        if (probability_i > (*heap_total)[1].Value)
        {
            // printf("\nChange:new element value is %lf state is %d T3 State is%d,Total min element is %lf  state is %d T3 State is%d \n",probability_i,i,T3_State,(*heap_total)[1].Value,(*heap_total)[1].State,(*heap_total)[1].T3_State);
            // (*heap_total)[1].Value=probability_i;
            // (*heap_total)[1].State=i;
            // create_max_heap(heap_total);
            replace_min_heap_element(heap_total, probability_i, i, T3_State);
            // Output sorted result, for testing
            //  print_heap_element(heap_total);
            return 1;
        }
        // Tree full, and next element <= min value, no replace, output 2
        else
        {
            // printf("Keep:new element value is %lf  state is %d  ,Total min element is %lf  state is %d  \n",probability_i,i,(*heap_total)[1].Value,(*heap_total)[1].State);
            return 2;
        }
    }
}


////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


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
    if (fpRead == NULL) { fprintf(stderr, "[Error] Cannot open file: %s\n", path); exit(1); }
    if (strcmp(stype, "Pi") == 0) {
        for (int i = 0; i < K_STATE; ++i) fscanf(fpRead, "%lf", &(vit->Pi[i]));
    } else if (strcmp(stype, "A") == 0) {
        for (int i = 0; i < K_STATE; ++i)
            for (int j = 0; j < K_STATE; ++j) fscanf(fpRead, "%lf", &(vit->A[j][i]));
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
        fprintf(stderr, "[Error] Unknown matrix type: %s\n", stype); fclose(fpRead); exit(1);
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

#ifdef FLASH_HAS_ATOMIC_Q
    for (int i = 0; i < obserRouteLEN; ++i) atomic_init(&vit->Q[i], 0);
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

static int answer_states_valid(void)
{
    for (int i = 0; i < obserRouteLEN; ++i) {
        if (vit->Ans[i] < 0 || vit->Ans[i] >= K_STATE) return 0;
    }
    return 1;
}

static int ndivide_boundaries_valid(int N, int *midpoint)
{
    int end_state = vit->Ans[obserRouteLEN - 1];
    if (end_state < 0 || end_state >= K_STATE) return 0;
    for (int i = 0; i + 1 < N; ++i) {
        int state = vit->Ans[midpoint[i]];
        if (state < 0 || state >= K_STATE) return 0;
    }
    return 1;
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
        for(register int i = 1; i < BeamSearchWidth; ++i)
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
    if (L == R)
    {
        if (L == 0 || vit->Ans[L] < 0 || vit->Ans[L] >= K_STATE)
        {
            int total = (int)H[0][0].Value;
            if (total > 0)
            {
                int best = 1;
                for (register int i = 2; i <= total; ++i)
                {
                    if (H[0][i].Value > H[0][best].Value) best = i;
                }
                if (H[0][best].State >= 0 && H[0][best].State < K_STATE)
                    vit->Ans[L] = H[0][best].State;
            }
        }
        return;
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
        for(register int i = 1; i < BeamSearchWidth; ++i)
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

const int disdis = (1<<14)-1;

static inline int transQ(int L,int R) {return (L<<14)|R;}

static inline int transL(int q) {return q>>14;}

static inline int transR(int q) {return q&disdis;}

void *worker(void *arg)
{
    ThreadPool* pool = (ThreadPool*)arg;
    element H[2][BeamSearchWidth+1];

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
        nvviter(L, R, mid, H);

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
        element H[2][N-1][BeamSearchWidth+1];

        struct timespec time3 = {0, 0};
        struct timespec time4 = {0, 0};
        clock_gettime(CLOCK_REALTIME, &time3);
        nvviterNdivide(0, obserRouteLEN-1, &N, midpoint, H);
        if (!ndivide_boundaries_valid(N, midpoint)) {
            fprintf(stderr, "[Error] BS whole-range ndivide failed; input data or model contains an unreachable state transition under the beam.\n");
            exit(1);
        }
        clock_gettime(CLOCK_REALTIME, &time4);
        printf("Fime: %lf \n", (time4.tv_sec - time3.tv_sec) + (time4.tv_nsec - time3.tv_nsec)*1e-9);

        qH = -1;

        addQ(&qH, 0, midpoint[0]);
        for(register int i = 0; i+2 < N; ++i)
            addQ(&qH, midpoint[i]+1, midpoint[i+1]);
        addQ(&qH, midpoint[N-2]+1, obserRouteLEN-1);

        startPosT = ATOMIC_VAR_INIT(0); startPosH = ATOMIC_VAR_INIT(qH+1);
    }
    else
    {
        addQ(&qH, 0, obserRouteLEN-1);
    }

    startPosH = ATOMIC_VAR_INIT(qH+1);

    ThreadPoolInit();
    ThreadPoolDestory();
    if (!answer_states_valid()) {
        fprintf(stderr, "[Error] BS segment connection failed after whole-range ndivide; input data or model contains an unreachable state transition under the beam.\n");
        exit(1);
    }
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
        main_stack += (N - 1) * sizeof(int);                                               // midpoint 数组
        main_stack += 2 * (N - 1) * (BeamSearchWidth + 1) * sizeof(element);               // H 三维数组: H[2][N-1][BeamSearchWidth+1]
    }
    predicted += main_stack;

    // 4. 子线程栈内存：worker 线程的局部变量 H 数组总和
    // 每个 worker 分配 H[2][BeamSearchWidth+1]
    long long worker_stacks = MAX_THREADS * (2 * (BeamSearchWidth + 1) * sizeof(element));
    predicted += worker_stacks;

    // 5. OS 及库函数基础环境开销估算 (libc, 进程加载等)
    // 注意：在实际的 Linux 环境中，pthread_create 默认会为每个线程分配较大的虚拟栈空间（通常是 2MB 或 8MB）。
    // 此处保留常数项，代表纯业务之外的运行时基础开销预估。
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
