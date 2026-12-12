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

ElementType emax(ElementType a, ElementType b)
{
    return a < b ? b : a;
}

static inline ElementType log_prob(ElementType x)
{
    return x > 0 ? log(x) : ElementTypeNegMin;
}

static inline ElementType init_score(ElementType pi, ElementType emit_prob)
{
    ElementType log_pi = log_prob(pi);
    ElementType log_emit = log_prob(emit_prob);
    if(log_pi == ElementTypeNegMin || log_emit == ElementTypeNegMin)
        return ElementTypeNegMin;
    return log_pi + log_emit;
}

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

#define initT1(x) init_score(vit->Pi[x], vit->B[x][vit->Obroute[0]])

int viterbi_checkpoint_subroutine(VIT *vit, int *Obroute, ElementType *initial_probabilities, int this_step, int *count)
{
    int T_sub = this_step+((*count) != obserRouteLEN-1);
    ElementType T1_sub[K_STATE][T_sub];
    int T2_sub[K_STATE][T_sub];

    for(int i = 0; i < K_STATE; ++i)
    {
        T1_sub[i][0] = initial_probabilities[i];
        T2_sub[i][0] = 0;
    }

    for(int j = 1; j < T_sub; ++j)
        for(int i = 0; i < K_STATE; ++i)
        {
            ElementType tmp = ElementTypeNegMin;
            int arg = -1;
            for(int k = 0; k < K_STATE; ++k)
            {
                ElementType tmp2 = T1_sub[k][j-1]
                                   + log_prob(vit->A[k][i])
                                   + log_prob(vit->B[i][Obroute[j]]);
                if(tmp2 > tmp)
                {
                    tmp = tmp2;
                    arg = k;
                }
            }
            T1_sub[i][j] = tmp;
            T2_sub[i][j] = arg;
        }

    if((*count) == obserRouteLEN-1)
    {
        ElementType tmp = ElementTypeNegMin;
        int arg = -1;
        for(int k = 0; k < K_STATE; ++k)
        {
            if(T1_sub[k][T_sub-1] > tmp)
            {
                tmp = T1_sub[k][T_sub-1];
                arg = k;
            }
        }
        if(arg < 0 || arg >= K_STATE) {
            fprintf(stderr, "[Error] checkpoint Viterbi cannot find a reachable final state.\n");
            exit(1);
        }
        vit->Ans[(*count)--] = arg;
    }

    for(int i = T_sub-1; i > 0; --i)
    {
        int next_state = vit->Ans[(*count)+1];
        if(next_state < 0 || next_state >= K_STATE) {
            fprintf(stderr, "[Error] checkpoint Viterbi traceback reached an invalid state.\n");
            exit(1);
        }
        vit->Ans[*count] = T2_sub[next_state][i];
        if(vit->Ans[*count] < 0 || vit->Ans[*count] >= K_STATE) {
            fprintf(stderr, "[Error] checkpoint Viterbi traceback reached an unreachable predecessor.\n");
            exit(1);
        }
        (*count)--;
    }

    return sizeof(T1_sub)+sizeof(T2_sub);
}

void viterbi_checkpoint(VIT *vit, int step)
{
    int T = obserRouteLEN;
    if(step <= 0)
        step = floor(sqrt(1.0*T));

    ElementType T1_previous[K_STATE];
    for(int i = 0; i < K_STATE; ++i)
    {
        T1_previous[i] = initT1(i);
    }

    int checkpoints[T/step+1], checkpointslen = 0;
    for(int i = 0; i < T; i += step)
        checkpoints[checkpointslen++] = i;
    ElementType T1[K_STATE][checkpointslen];
    memset(T1,0,sizeof(T1));

    for(int i = 0; i < K_STATE; ++i)
    {
        T1[i][0] = T1_previous[i];
    }

    int cnt_checks = 0;
    ElementType T1_current[K_STATE];
    for(int j = 1; j < T; ++j)
    {
        for(int i = 0; i < K_STATE; ++i)
        {
            ElementType tmp = ElementTypeNegMin;
            for(int k = 0; k < K_STATE; ++k)
            {
                tmp = emax(tmp, T1_previous[k]
                                + log_prob(vit->A[k][i])
                                + log_prob(vit->B[i][vit->Obroute[j]]));
            }
            T1_current[i] = tmp;
        }

        for(int i = 0; i < K_STATE; ++i)
            T1_previous[i] = T1_current[i];

        for(int i = 0; i < checkpointslen && j >= checkpoints[i]; ++i)
            if(j==checkpoints[i])
            {
                cnt_checks++;
                for(int k = 0; k < K_STATE; ++k)
                {
                    T1[k][cnt_checks] = T1_current[k];
                }
                break;
            }
    }

    int count = obserRouteLEN-1;
    int viterbi_checkpoint_subroutine_memory = 0;
    for(int i = checkpointslen-1; i >= 0; --i)
    {
        ElementType initial_probabilities[K_STATE];
        for(int j = 0; j < K_STATE; ++j)
        {
            initial_probabilities[j] = T1[j][i];
        }
        int this_step = step;
        if(i == checkpointslen-1)
        {
            this_step = T - checkpoints[checkpointslen-1];
        }

        int T_sub = this_step + (i != checkpointslen-1);
        if(checkpoints[i] + T_sub > T)
            T_sub = T - checkpoints[i];

        int Obroute[T_sub];
        for(int k = 0; k < T_sub; ++k)
            Obroute[k] = vit->Obroute[checkpoints[i]+k];
        int call_step = T_sub - (i != checkpointslen-1);
        int tmp = viterbi_checkpoint_subroutine(vit,Obroute,initial_probabilities,call_step,&count)
                  + sizeof(initial_probabilities) + sizeof(Obroute);
        if(tmp > viterbi_checkpoint_subroutine_memory) viterbi_checkpoint_subroutine_memory = tmp;
    }
    vit->memory = (long long)sizeof(T1_previous) + sizeof(T1) + sizeof(T1_current)
                  + sizeof(checkpoints) + viterbi_checkpoint_subroutine_memory;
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
    viterbi_checkpoint(model, 0);
    clock_gettime(CLOCK_MONOTONIC, &ended);
    double elapsed = (ended.tv_sec - started.tv_sec)
                   + (ended.tv_nsec - started.tv_nsec) * 1e-9;
    printf("time: %.9f\n", elapsed);
    printf("memory: %lld\n", (long long)model->memory);
    printAns(model);
    delete_vit(model);
    return 0;
}
