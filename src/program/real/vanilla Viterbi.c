#define _POSIX_C_SOURCE 199309L
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>
#include <time.h>
#include <ctype.h>

#define K_STATE 1024
#define T_FRAME 308
#define LABEL_LEN 16

const char data_path[] = "../../input/real/";

typedef double ElementType;

typedef struct {
    ElementType Pi[K_STATE];
    ElementType A[K_STATE][K_STATE];
    ElementType B[K_STATE][T_FRAME]; 

    int Ans[T_FRAME];
    int memory_bytes;
} VIT;
const int obserRouteLEN = T_FRAME;

void printAns(VIT *vit)
{
    printf("path: [");
    for(int i = 0; i < obserRouteLEN; ++i)
        printf("%d ",vit->Ans[i]);
    puts("]");
    printf("memory: %d\n",vit->memory_bytes);
}

void getAddress(char *buffer, size_t size, const char *stype, const char* fileName) {
    if (fileName) {
        snprintf(buffer, size, "%s%s", data_path, fileName);
    } else {
        snprintf(buffer, size, "%s%s.txt", data_path, stype);
    }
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
    if (vit == NULL) { perror("malloc failed"); exit(1); }

    InitElement(vit, "Pi", "Pi.txt");
    InitElement(vit, "A", "A.txt");
    InitElement(vit, "B", b_file);
    
    memset(vit->Ans, 0, sizeof(vit->Ans));
    return vit;
}

ElementType T1[T_FRAME][K_STATE];
int T2[T_FRAME][K_STATE];

void viterbi(VIT *vit) {
    for (int i = 0; i < K_STATE; ++i) {
        T1[0][i] = log(vit->B[i][0]); //+ log(vit->Pi[i]); 
        T2[0][i] = 0;
    }

    for (int t = 1; t < T_FRAME; ++t) {
        for (int i = 0; i < K_STATE; ++i) {
            ElementType max_val = -DBL_MAX;
            int best_prev = 0;
            
            for (int k = 0; k < K_STATE; ++k) {
                ElementType score = T1[t-1][k] + log(vit->A[k][i]);
                if (score > max_val) {
                    max_val = score;
                    best_prev = k;
                }
            }
            T1[t][i] = max_val + log(vit->B[i][t]);
            T2[t][i] = best_prev;
        }
    }

    ElementType final_max = -DBL_MAX;
    int last_state = 0;
    for (int i = 0; i < K_STATE; ++i) {
        if (T1[T_FRAME-1][i] > final_max) {
            final_max = T1[T_FRAME-1][i];
            last_state = i;
        }
    }

    vit->Ans[T_FRAME-1] = last_state;
    for (int t = T_FRAME - 1; t > 0; --t) {
        vit->Ans[t-1] = T2[t][vit->Ans[t]];
    }
}

#include <sys/resource.h>

int main(int argc, char *argv[]) {

    const char *target_file = (argc > 1) ? argv[1] : "DR1_MJSW0_SA1_B.txt";
    
    VIT *vit = create_vit(target_file); 

    struct timespec time1, time2;
    clock_gettime(CLOCK_REALTIME, &time1); 
    
    viterbi(vit);
    
    clock_gettime(CLOCK_REALTIME, &time2);
    double diff = (time2.tv_sec - time1.tv_sec) + (time2.tv_nsec - time1.tv_nsec) * 1e-9;
    printf("time: %lf\n", diff);

    vit->memory_bytes = sizeof(T1)+sizeof(T2);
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

    free(vit);
    return 0;
}