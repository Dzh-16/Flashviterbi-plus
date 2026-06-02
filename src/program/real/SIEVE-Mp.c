#define _POSIX_C_SOURCE 199309L
#include<stdio.h>
#include<string.h>
#include<stdlib.h>
#include<math.h>
#include<float.h>
#include<time.h>

//parameter set 
#define K_STATE 1024
#define T_FRAME 308
#define LABEL_LEN 16

const char data_path[] = "../../input/real/";

typedef enum {true=1, false=0}bool;
typedef double ElementType;
const ElementType ElementTypeNegMin = -DBL_MAX;
typedef struct {
    ElementType Pi[K_STATE];
    ElementType A[K_STATE][K_STATE];
    ElementType B[K_STATE][T_FRAME];

    int Ans[T_FRAME];
    int memory_bytes;
} VIT;
const int obserRouteLEN = T_FRAME;

//queue
typedef struct Node {
    int data;
    struct Node *next;
} Node;

typedef struct {
    Node *front;
    Node *rear;
} LinkedQueue;

void getAddress(char *buffer, size_t size, const char *stype, const char* fileName) {
    if (fileName) {
        snprintf(buffer, size, "%s%s", data_path, fileName);
    } else {
        snprintf(buffer, size, "%s%s.txt", data_path, stype);
    }
}

// 初始化队列
void initQueue(LinkedQueue *q) {
    q->front = NULL;
    q->rear = NULL;
}

// 检查队列是否为空
bool isEmpty(LinkedQueue *q) {
    return (q->front == NULL);
}

// 入队操作
void enqueue(LinkedQueue *q, int value) {
    Node *newNode = (Node *)malloc(sizeof(Node));
    if (newNode == NULL) {
        printf("内存分配失败！\n");
        exit(EXIT_FAILURE);
    }
    newNode->data = value;
    newNode->next = NULL;

    if (isEmpty(q)) {
        // 如果是空队列，新节点既是头也是尾
        q->front = newNode;
        q->rear = newNode;
    } else {
        // 非空队列，将新节点链接到队尾，并更新rear
        q->rear->next = newNode;
        q->rear = newNode;
    }
}

// 出队操作
bool dequeue(LinkedQueue *q, int *value) {
    if (isEmpty(q)) {
        printf("队列为空，无法出队\n");
        return false;
    }
    Node *temp = q->front;
    *value = temp->data;

    q->front = q->front->next; // 移动front指针
    free(temp); // 释放原队头节点的内存

    // 如果出队后队列为空，需要将rear也置为NULL
    if (q->front == NULL) {
        q->rear = NULL;
    }
    return true;
}

// 查看队头元素
bool getFront(LinkedQueue *q, int *value) {
    if (isEmpty(q)) {
        printf("队列为空\n");
        return false;
    }
    *value = q->front->data;
    return true;
}


ElementType emax(ElementType a, ElementType b)
{
    return a < b ? b : a;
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
            for (int j = 0; j < K_STATE; ++j) fscanf(fpRead, "%lf", &(vit->A[i][j]));
    } 
    else if (strcmp(stype, "B") == 0) {
        for (int i = 0; i < T_FRAME; ++i)
            for (int j = 0; j < K_STATE; ++j) fscanf(fpRead, "%lf", &(vit->B[j][i]));
    }
    fclose(fpRead);
}

VIT* create_vit(const char* b_file) {
    VIT* vit = (VIT*)malloc(sizeof(VIT));
    if(vit == NULL) perror("malloc failed in VIT* create_vit()");

    InitElement(vit, "Pi", "Pi.txt");
    InitElement(vit, "A", "A.txt");
    InitElement(vit, "B", b_file);
    
    memset(vit->Ans, 0, sizeof(vit->Ans));
    vit->memory_bytes = 0;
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
    printf("memory: %d\n",vit->memory_bytes);
}

#define initT1(x) log(vit->Pi[x]) + log(vit->B[x][0]])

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

MEDIANS mp_path[T_FRAME];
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

    int x_a, x_b, memory_t;
{
    ElementType T1[K];
    for(int i = 0; i < K; ++i)
    {
        T1[i] = log(Pi[i]) + log(vit->B[indices[i]][Obroute[0]]);
    }

    MEDIANS previous_medians[K], new_medians[K];
    ElementType new_t1[K];
    memset(previous_medians, -1, sizeof(previous_medians));

    for(int j = 1; j < T; ++j)
    {
        memset(new_medians, -1, sizeof(new_medians));

        for(int i = 0; i < K; ++i)
        {
            ElementType score = ElementTypeNegMin;
            int arg = -1;

            for(int k = 0; k < K; ++k)
            {
                ElementType tmp = T1[k] + log(vit->A[indices[k]][indices[i]]) + log(vit->B[indices[i]][Obroute[j]]);
                if(tmp > score)
                    arg = k, score = tmp;
            }
            new_t1[i] = score;

            if(j == (int)floor(T/2))
            {
                new_medians[i].x = indices[arg];
                new_medians[i].y = indices[i];
            }
            else if (j > (int)floor(T/2))
            {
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
        ElementType score = ElementTypeNegMin;
        int arg = -1;
        for(int i = 0; i < K; ++i)
        {
            if(T1[i] > score)
                arg = i, score = T1[i];
        }
        last = arg;
    }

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

        for(int i = 0; i < K; ++i)
        {
            if(indices[i] == x_b)
            {
                index_x_b = indlen;
                states_right_indices[indlen++] = x_b;
            }
            else if(visited[i])
            {
                states_right_indices[indlen++] = indices[i];
            }
        }

        int K_right = indlen;
        ElementType Pi_right[K_right];

        initial_state = x_b;
        memory_right_part =
        sieve_middlepath(vit, states_right_indices, K_right,
                         y_right, N_right, Pi_right, 1, -1);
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
    int len = 0;

    vit->Ans[len++] = mp_path[0].x;
    vit->Ans[len++] = mp_path[0].y;
    int i = 1;
    while(len <= mp_path_len)
    {
        if(mp_path[i].x == -1)
        {
            if(i+1 >= mp_path_len)
                break;
            vit->Ans[len++] = mp_path[i+1].x;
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
    int indices[K_STATE];
    for(int i = 0; i < K_STATE; ++i)
    {
        indices[i] = i;
    }
    int Obroute[T_FRAME];
    for(int i = 0; i < T_FRAME; ++i)
    {
        Obroute[i] = i;
    }
    vit->memory_bytes =
    sieve_middlepath(vit, indices, K_STATE,
                     Obroute, obserRouteLEN,
                     vit->Pi, 0, -1);
    vit->memory_bytes += sizeof(indices) + sizeof(mp_path);
    change_mp_path(vit);
}

int main(int argc, char *argv[])
{
    const char *target_file = (argc > 1) ? argv[1] : "DR1_MJSW0_SA1_B.txt";
    VIT *vit = create_vit(target_file);
    struct timespec time1 = {0, 0};
    struct timespec time2 = {0, 0};
    clock_gettime(CLOCK_REALTIME, &time1); 
    calc(vit);
    clock_gettime(CLOCK_REALTIME, &time2);
    printf("time: %lf \n", (time2.tv_sec - time1.tv_sec) + (time2.tv_nsec - time1.tv_nsec)*1e-9);
    printAns(vit);
    delete_vit(vit);
    return 0;
}