#define _POSIX_C_SOURCE 199309L
#include<stdio.h>
#include<string.h>
#include<stdlib.h>
#include<math.h>
#include<float.h>
#include<time.h>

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

typedef enum {true=1, false=0}bool;
typedef double ElementType;
const ElementType ElementTypeNegMin = -DBL_MAX;
typedef struct {
    ElementType Pi[K_STATE];
    ElementType A[K_STATE][K_STATE];
    ElementType B[K_STATE][T_STATE];
    int Obroute[obserRouteLEN];

    int Ans[obserRouteLEN];
    long long memory;
} VIT;

static inline ElementType init_score(ElementType pi, ElementType emit_prob)
{
    return log(pi) + log(emit_prob);
}

typedef struct Node {
    int data;
    struct Node *next;
} Node;

typedef struct {
    Node *front;
    Node *rear;
} LinkedQueue;

static void build_path(char *buffer, size_t size, const char *stype, const char *specific_file)
{
#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
    if(specific_file != NULL)
        snprintf(buffer, size, "%s%s", data_path, specific_file);
    else
        snprintf(buffer, size, "%s%s.txt", data_path, stype);
#else
    (void)specific_file;
    snprintf(buffer, size, "%s%s_%s.txt", data_path, stype, data_suffix);
#endif
}

void initQueue(LinkedQueue *q) {
    q->front = NULL;
    q->rear = NULL;
}

bool isEmpty(LinkedQueue *q) {
    return (q->front == NULL);
}

void enqueue(LinkedQueue *q, int value) {
    Node *newNode = (Node *)malloc(sizeof(Node));
    if (newNode == NULL) {

        exit(EXIT_FAILURE);
    }
    newNode->data = value;
    newNode->next = NULL;

    if (isEmpty(q)) {

        q->front = newNode;
        q->rear = newNode;
    } else {

        q->rear->next = newNode;
        q->rear = newNode;
    }
}

bool dequeue(LinkedQueue *q, int *value) {
    if (isEmpty(q)) {

        return false;
    }
    Node *temp = q->front;
    *value = temp->data;

    q->front = q->front->next;
    free(temp);

    if (q->front == NULL) {
        q->rear = NULL;
    }
    return true;
}

bool getFront(LinkedQueue *q, int *value) {
    if (isEmpty(q)) {

        return false;
    }
    *value = q->front->data;
    return true;
}

ElementType emax(ElementType a, ElementType b)
{
    return a < b ? b : a;
}

void InitElement(VIT *vit, char *stype, const char *specific_file)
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

    char path[512];
    build_path(path, sizeof(path), stype, specific_file);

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

#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
    if(strcmp(stype,"B") == 0)
    {
        for(int t = 0; t < T_STATE; ++t)
            for(int s = 0; s < K_STATE; ++s)
                fscanf(fpRead, "%lf", &(vit->B[s][t]));
        fclose(fpRead);
        return;
    }
#endif

    for(int i = 0; i < iLen; ++i)
    {
        if(strcmp(stype,"Pi") == 0)
            fscanf(fpRead, "%lf", &(vit->Pi[i]));
        else for(int j = 0; j < jLen; ++j)
        {
            if(strcmp(stype,"A") == 0)
                fscanf(fpRead, "%lf", &(vit->A[i][j]));
            else
                fscanf(fpRead, "%lf", &(vit->B[i][j]));
        }
    }
    fclose(fpRead);
}

void InitVitAns(VIT* vit)
{
    memset(vit->Ans, 0, sizeof(vit->Ans));
}

VIT* create_vit(const char *b_file) {
    VIT* vit = (VIT*)malloc(sizeof(VIT));
    if(vit == NULL) perror("malloc failed in VIT* create_vit()");

#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
    InitElement(vit,"A", "A.txt");
    InitElement(vit,"B", b_file);
    InitElement(vit,"Pi", "Pi.txt");
    for(int i = 0; i < obserRouteLEN; ++i) vit->Obroute[i] = i;
#else
    (void)b_file;
    InitElement(vit,"A", NULL);
    InitElement(vit,"B", NULL);
    InitElement(vit,"Pi", NULL);
    InitElement(vit,"ob", NULL);
#endif

    InitVitAns(vit);
    return vit;
}

void delete_vit(VIT *vit)
{
    if(vit != NULL)
    {
        free(vit);
    }
}

void printAns(VIT *vit)
{
    printf("path: [");
    for(int i = 0; i < obserRouteLEN; ++i)
        printf("%d ",vit->Ans[i]);
    puts("]");
}

#define initT1(x) log(vit->Pi[x]) + log(vit->B[x][vit->Obroute[0]])

typedef struct
{
    int x,y;
}MEDIANS;

int BFS_ancestors_middlepath(VIT *vit,int K,int source,int *indices,int *visited,int b)
{
    LinkedQueue queue;
    initQueue(&queue);
    enqueue(&queue, source);
    enqueue(&queue, -1);

    int level = 0;
    int num = 2, score = 2;

    while(!isEmpty(&queue) && level < b)
    {
        int s; dequeue(&queue, &s); num--;
        if(s == -1)
        {
            level += 1;
            enqueue(&queue, -1); num++;
        }
        else
        {
            for(int i = 0; i < K; ++i)
            {
                ElementType x = vit->A[indices[i]][s];
                if(x > 0)
                {
                    if(!visited[i])
                    {
                        enqueue(&queue, indices[i]);
                        visited[i] = 1; num++;
                    }
                }
            }
        }

        if(num > score)
            score = num;
    }

    return score*sizeof(Node) + sizeof(LinkedQueue);
}

int BFS_descendants_middlepath(VIT *vit,int K,int source,int *indices,int *visited,int b)
{
    LinkedQueue queue;
    initQueue(&queue);
    enqueue(&queue, source);
    enqueue(&queue, -1);

    int level = 0;
    int num = 2, score = 2;

    while(!isEmpty(&queue) && level < b)
    {
        int s; dequeue(&queue, &s); num--;
        if(s == -1)
        {
            level += 1;
            enqueue(&queue, -1); num++;
        }
        else
        {
            for(int i = 0; i < K; ++i)
            {
                ElementType x = vit->A[s][indices[i]];
                if(x > 0)
                {
                    if(!visited[i])
                    {
                        enqueue(&queue, indices[i]);
                        visited[i] = 1; num++;
                    }
                }
            }
        }

        if(num > score)
            score = num;
    }

    return score*sizeof(Node) + sizeof(LinkedQueue);
}

MEDIANS mp_path[obserRouteLEN];
int mp_path_len = 0;
int initial_state = -1;

int sieve_middlepath(VIT *vit,int *indices, int K,
                      int *Obroute, int T,
                      ElementType *Pi, int isPiNone, int last)
{
    if(initial_state > -1)
    {
        for(int i = 0; i < K; ++i)
        {
            int x = indices[i];
            Pi[i] = (x == initial_state ? 1 : 0);
        }
        isPiNone = 0;
    }

    if(isPiNone)
    {
        ElementType tmp = 1.0/K;
        for(int i = 0; i < K; ++i)
        {
            Pi[i] = tmp;
        }
    }

    int x_a, x_b, memory_t, final_state;
{
    ElementType T1[K];
    for(int i = 0; i < K; ++i)
    {
        T1[i] = init_score(Pi[i], vit->B[indices[i]][Obroute[0]]);
    }

    MEDIANS previous_medians[K], new_medians[K];
    ElementType new_t1[K];
    memset(previous_medians, -1, sizeof(previous_medians));

    for(int j = 1; j < T; ++j)
    {
        memset(new_medians, -1, sizeof(new_medians));

        for(int i = 0; i < K; ++i)
        {
            ElementType score = T1[0]
                                + log(vit->A[indices[0]][indices[i]])
                                + log(vit->B[indices[i]][Obroute[j]]);
            int arg = 0;

            for(int k = 1; k < K; ++k)
            {
                ElementType tmp = T1[k]
                                  + log(vit->A[indices[k]][indices[i]])
                                  + log(vit->B[indices[i]][Obroute[j]]);
                if(tmp > score)
                    arg = k, score = tmp;
            }
            new_t1[i] = score;

            if(j == (int)floor(T/2))
            {
                if(arg >= 0 && arg < K) {
                    new_medians[i].x = indices[arg];
                    new_medians[i].y = indices[i];
                }
            }
            else if (j > (int)floor(T/2))
            {
                if(arg >= 0 && arg < K)
                    new_medians[i] = previous_medians[arg];
            }
        }

        for(int i = 0; i < K; ++i)
        {
            previous_medians[i] = new_medians[i];
            T1[i] = new_t1[i];
        }
    }

    if(last < 0)
    {
        ElementType score = T1[0];
        int arg = 0;
        for(int i = 1; i < K; ++i)
        {
            if(T1[i] > score)
                arg = i, score = T1[i];
        }
        last = arg;
    }
    if(last < 0 || last >= K) {
        fprintf(stderr, "[Error] SIEVE-Mp received an invalid final state.\n");
        exit(1);
    }

    if(!isfinite(T1[last])) {
        fprintf(stderr, "[Error] SIEVE-Mp has no reachable constrained final state.\n");
        exit(1);
    }

    final_state = indices[last];
    x_a = new_medians[last].x;
    x_b = new_medians[last].y;
    memory_t = sizeof(T1) + sizeof(previous_medians) + sizeof(new_medians) + sizeof(new_t1);
}
    int N_left = floor(T/2);

    int visited[K];

    int memory_left_part = 0;
    if(N_left > 1)
    {
        int y_left[N_left];
        for(int i = 0; i < N_left; ++i)
            y_left[i] = Obroute[i];

        memset(visited, 0, sizeof(visited));
        int memory_bfs = BFS_ancestors_middlepath(vit,K,x_a, indices, visited, N_left-1);

        int states_left_indices[K], indlen = 0;
        int index_x_a = -1;
        for(int i = 0; i < K; ++i)
        {
            if(indices[i] == x_a)
            {
                index_x_a = indlen;
                states_left_indices[indlen++] = x_a;
            }
            else if(visited[i])
            {
                states_left_indices[indlen++] = indices[i];
            }
        }

        int K_left = indlen;
        ElementType Pi_left[K_left];
        memory_left_part =
        sieve_middlepath(vit, states_left_indices, K_left,
                         y_left, N_left, Pi_left, 1, index_x_a);

        memory_left_part += memory_bfs + sizeof(states_left_indices)
                            + sizeof(Pi_left) + sizeof(y_left);
    }

    int N_right = T - N_left;
    if(N_right <= 1 && N_left <= 1 && mp_path_len < obserRouteLEN-2 && mp_path_len != 0)
    {
        mp_path[mp_path_len].x = -1;
        ++mp_path_len;
    }
    else
    {
        mp_path[mp_path_len++] = (MEDIANS){x_a, x_b};
    }

    int memory_right_part = 0;
    if(N_right > 1)
    {
        int y_right[N_right];
        for(int i = T-N_right; i < T; ++i)
        {
            y_right[i - (T-N_right)] = Obroute[i];
        }
        memset(visited, 0, sizeof(visited));
        int memory_bfs = BFS_descendants_middlepath(vit,K,x_b, indices, visited, N_right-1);

        int states_right_indices[K], indlen = 0;
        int index_x_b = -1;
        int index_final_state = -1;

        for(int i = 0; i < K; ++i)
        {
            if(indices[i] == x_b)
            {
                index_x_b = indlen;
                if(indices[i] == final_state)
                    index_final_state = indlen;
                states_right_indices[indlen++] = x_b;
            }
            else if(visited[i])
            {
                if(indices[i] == final_state)
                    index_final_state = indlen;
                states_right_indices[indlen++] = indices[i];
            }
        }

        int K_right = indlen;
        if(index_final_state < 0) {
            fprintf(stderr, "[Error] SIEVE-Mp right subproblem lost its final state.\n");
            exit(1);
        }
        ElementType Pi_right[K_right];

        initial_state = x_b;
        memory_right_part =
        sieve_middlepath(vit, states_right_indices, K_right,
                         y_right, N_right, Pi_right, 1, index_final_state);
        memory_right_part += memory_bfs + sizeof(states_right_indices)
                            + sizeof(Pi_right) + sizeof(y_right);
    }

    int memory_rec = (memory_left_part < memory_right_part ? memory_right_part : memory_left_part) + sizeof(visited);
    if( memory_t > memory_rec)
        memory_rec = memory_t;
    return memory_rec;
}

void change_mp_path(VIT * vit)
{
    if(mp_path_len <= 0)
        return;

    int len = 0;

    vit->Ans[len++] = mp_path[0].x;
    if(len < obserRouteLEN)
        vit->Ans[len++] = mp_path[0].y;
    int i = 1;
    while(len < obserRouteLEN && i < mp_path_len)
    {
        if(mp_path[i].x == -1)
        {
            if(i+1 >= mp_path_len)
                break;
            vit->Ans[len++] = mp_path[i+1].x;
            if(len < obserRouteLEN)
                vit->Ans[len++] = mp_path[i+1].y;
            i++;
        }
        else
        {
            vit->Ans[len++] = mp_path[i].y;
        }
        i++;
    }
}

void calc(VIT *vit)
{
    mp_path_len = 0;
    initial_state = -1;

    int indices[K_STATE];
    for(int i = 0; i < K_STATE; ++i)
    {
        indices[i] = i;
    }
    int recursive_memory = sieve_middlepath(vit, indices, K_STATE,
                                            vit->Obroute, obserRouteLEN,
                                            vit->Pi, 0, -1);
    vit->memory = (long long)recursive_memory + sizeof(indices) + sizeof(mp_path);
    change_mp_path(vit);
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
    struct timespec started, ended;
    clock_gettime(CLOCK_MONOTONIC, &started);
    calc(model);
    clock_gettime(CLOCK_MONOTONIC, &ended);
    double elapsed = (ended.tv_sec - started.tv_sec)
                   + (ended.tv_nsec - started.tv_nsec) * 1e-9;
    printf("time: %.9f\n", elapsed);
    printf("memory: %lld\n", (long long)model->memory);
    printAns(model);
    delete_vit(model);
    return 0;
}
