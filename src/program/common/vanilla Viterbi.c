#define _POSIX_C_SOURCE 199309L
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>
#include <time.h>
#include <sys/resource.h>

#define FLASH_DATA_MODE_SIMU 0
#define FLASH_DATA_MODE_REAL 1

#ifndef FLASH_DATA_MODE
#define FLASH_DATA_MODE FLASH_DATA_MODE_SIMU
#endif

#ifndef K_STATE
#define K_STATE 1024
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
#define DATA_SUFFIX_LITERAL "K1024_T512_pA0.253_pB1.000_s26_rand"
#endif

const char data_path[] = DATA_PATH_LITERAL;
const char data_suffix[] = DATA_SUFFIX_LITERAL;

typedef double ElementType;
const ElementType ElementTypeNegMin = -DBL_MAX;

typedef struct {
    ElementType Pi[K_STATE];
    ElementType A[K_STATE][K_STATE];
    ElementType B[K_STATE][T_STATE];
    int Obroute[obserRouteLEN];
    int Ans[obserRouteLEN];
    int memory_bytes;
} VIT;

static void build_path(char *buffer, size_t size, const char *stype, const char *specific_file) {
#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
    if (specific_file != NULL) snprintf(buffer, size, "%s%s", data_path, specific_file);
    else snprintf(buffer, size, "%s%s.txt", data_path, stype);
#else
    (void)specific_file;
    snprintf(buffer, size, "%s%s_%s.txt", data_path, stype, data_suffix);
#endif
}

static void InitElement(VIT *vit, const char *stype, const char *specific_file) {
    char path[512];
    build_path(path, sizeof(path), stype, specific_file);
    FILE *fpRead = fopen(path, "r");
    if (fpRead == NULL) { fprintf(stderr, "[Error] Cannot open file: %s\n", path); exit(1); }

    if (strcmp(stype, "Pi") == 0) {
        for (int i = 0; i < K_STATE; ++i) fscanf(fpRead, "%lf", &(vit->Pi[i]));
    } else if (strcmp(stype, "A") == 0) {
        for (int i = 0; i < K_STATE; ++i)
            for (int j = 0; j < K_STATE; ++j) fscanf(fpRead, "%lf", &(vit->A[i][j]));
    } else if (strcmp(stype, "B") == 0) {
#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
        for (int t = 0; t < T_STATE; ++t)
            for (int s = 0; s < K_STATE; ++s) fscanf(fpRead, "%lf", &(vit->B[s][t]));
#else
        for (int s = 0; s < K_STATE; ++s)
            for (int t = 0; t < T_STATE; ++t) fscanf(fpRead, "%lf", &(vit->B[s][t]));
#endif
    } else if (strcmp(stype, "ob") == 0) {
        for (int i = 0; i < obserRouteLEN; ++i) fscanf(fpRead, "%d", &(vit->Obroute[i]));
    } else {
        fprintf(stderr, "[Error] Unknown matrix type: %s\n", stype); exit(1);
    }
    fclose(fpRead);
}

static VIT* create_vit(const char *b_file) {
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
    vit->memory_bytes = 0;
    return vit;
}

static inline void delete_vit(VIT *vit) { if (vit) free(vit); }

static inline void printAns(VIT *vit) {
    printf("path: [");
    for (int i = 0; i < obserRouteLEN; ++i) printf("%d ", vit->Ans[i]);
    puts("]");
    printf("memory: %d\n", vit->memory_bytes);
}

void viterbi(VIT *vit) {
    static ElementType T1[K_STATE][obserRouteLEN];
    static int T2[K_STATE][obserRouteLEN];

    int T = vit->Obroute[0];
    for (int i = 0; i < K_STATE; ++i) {
        T1[i][0] = log(vit->Pi[i]) + log(vit->B[i][T]);
        T2[i][0] = 0;
    }

    for (int j = 1; j < obserRouteLEN; ++j) {
        T = vit->Obroute[j];
        for (int i = 0; i < K_STATE; ++i) {
            ElementType best = ElementTypeNegMin;
            int arg = -1;
            for (int k = 0; k < K_STATE; ++k) {
                if (T1[k][j - 1] == ElementTypeNegMin) continue;
                ElementType trans = log(vit->A[k][i]);
                ElementType emit = log(vit->B[i][T]);
                if (!isfinite(trans) || !isfinite(emit)) continue;
                ElementType score = T1[k][j - 1] + trans + emit;
                if (score > best) best = score, arg = k;
            }
            T1[i][j] = best;
            T2[i][j] = arg;
        }
    }

    ElementType best = T1[0][obserRouteLEN - 1];
    int arg = 0;
    for (int i = 1; i < K_STATE; ++i) {
        if (T1[i][obserRouteLEN - 1] > best) best = T1[i][obserRouteLEN - 1], arg = i;
    }
    if (best == ElementTypeNegMin || arg < 0 || arg >= K_STATE) {
        fprintf(stderr, "[Error] vanilla Viterbi found no reachable final state.\n");
        exit(1);
    }
    vit->Ans[obserRouteLEN - 1] = arg;
    for (int i = obserRouteLEN - 1; i; --i) {
        int cur = vit->Ans[i];
        if (cur < 0 || cur >= K_STATE || T2[cur][i] < 0 || T2[cur][i] >= K_STATE) {
            fprintf(stderr, "[Error] vanilla Viterbi traceback reached an invalid predecessor at t=%d.\n", i);
            exit(1);
        }
        vit->Ans[i - 1] = T2[cur][i];
    }
    vit->memory_bytes = sizeof(T1) + sizeof(T2);
}

int main(int argc, char *argv[]) {
    const char *target_file = (argc > 1) ? argv[1] : NULL;
#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
    if (target_file == NULL) target_file = "DR1_MJSW0_SA1_B.txt";
#endif
    VIT *vit = create_vit(target_file);
    struct timespec time1 = {0, 0}, time2 = {0, 0};
    clock_gettime(CLOCK_REALTIME, &time1);
    viterbi(vit);
    clock_gettime(CLOCK_REALTIME, &time2);
    printf("time: %lf \n", (time2.tv_sec - time1.tv_sec) + (time2.tv_nsec - time1.tv_nsec) * 1e-9);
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
