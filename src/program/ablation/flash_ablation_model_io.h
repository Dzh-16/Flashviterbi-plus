#ifndef FLASHFINAL_FLASH_ABLATION_MODEL_IO_H
#define FLASHFINAL_FLASH_ABLATION_MODEL_IO_H

#ifndef STRINGIFY_VALUE_INNER
#define STRINGIFY_VALUE_INNER(x) #x
#define STRINGIFY_VALUE(x) STRINGIFY_VALUE_INNER(x)
#endif
#ifndef REAL_A_FILENAME
#define REAL_A_FILENAME "A_" STRINGIFY_VALUE(K_STATE) ".txt"
#endif
#ifndef REAL_PI_FILENAME
#define REAL_PI_FILENAME "Pi_" STRINGIFY_VALUE(K_STATE) ".txt"
#endif

static char *getAddress(const char *stype, const char *specific_file)
{
    static char path[512];
#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
    if (specific_file != NULL)
        snprintf(path, sizeof(path), "%s%s", data_path, specific_file);
    else
        snprintf(path, sizeof(path), "%s%s.txt", data_path, stype);
#else
    (void)specific_file;
    snprintf(path, sizeof(path), "%s%s_%s.txt", data_path, stype, data_suffix);
#endif
    return path;
}

static void InitElement(VIT *vit, const char *stype,
                        const char *specific_file)
{
    int iLen, jLen;
    if(strcmp(stype,"B") == 0)
        iLen = K_STATE, jLen = T_STATE;
    else if(strcmp(stype,"Pi") == 0)
        iLen = K_STATE, jLen = -1;
    else if(strcmp(stype,"ob") == 0)
        iLen = obserRouteLEN, jLen = -1;
    else {
        fprintf(stderr, "[Error] unknown model element type: %s\n", stype);
        exit(1);
    }

    char *path = getAddress(stype, specific_file);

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

    if(strcmp(stype,"B") == 0)
    {
#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
        for(int t = 0; t < T_STATE; ++t)
            for(int s = 0; s < K_STATE; ++s)
                fscanf(fpRead, "%lf", &(vit->B[s][t]));
#else
        for(int i = 0; i < iLen; ++i)
            for(int j = 0; j < jLen; ++j)
                fscanf(fpRead, "%lf", &(vit->B[i][j]));
#endif
        fclose(fpRead);
        return;
    }

    for(int i = 0; i < iLen; ++i)
        fscanf(fpRead, "%lf", &(vit->Pi[i]));
    fclose(fpRead);
}



static void a1_scan_transition_file(uint32_t degree[K_STATE],
                                    uint32_t *nonzero_count)
{
    FILE *input = fopen(getAddress("A",
#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
                                   REAL_A_FILENAME
#else
                                   NULL
#endif
                                   ), "r");
    if(!input) {
        perror("open transition matrix");
        exit(1);
    }
    memset(degree, 0, (size_t)K_STATE * sizeof(uint32_t));
    uint64_t count = 0;
    for(int previous = 0; previous < K_STATE; ++previous) {
        for(int current = 0; current < K_STATE; ++current) {
            ElementType probability;
            if(fscanf(input, "%lf", &probability) != 1) {
                fprintf(stderr,
                        "[Error] invalid A entry at previous=%d current=%d\n",
                        previous, current);
                fclose(input);
                exit(1);
            }
            if(!isfinite(probability) || probability < 0.0 ||
               probability > 1.0) {
                fprintf(stderr,
                        "[Error] invalid A probability at [%d,%d]: %g\n",
                        previous, current, probability);
                fclose(input);
                exit(1);
            }
            if(probability > 0.0) {
                ++degree[current];
                ++count;
            }
        }
    }
    fclose(input);
    if(count > UINT32_MAX) {
        fprintf(stderr, "[Error] transition store exceeds uint32_t\n");
        exit(1);
    }
    *nonzero_count = (uint32_t)count;
}

static void a1_materialize_transition(VIT *model,
                                      const uint32_t degree[K_STATE],
                                      uint32_t nonzero_count)
{
    transition_store_allocate(model, nonzero_count, degree);
    FILE *input = fopen(getAddress("A",
#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
                                   REAL_A_FILENAME
#else
                                   NULL
#endif
                                   ), "r");
    if(!input) {
        perror("open transition matrix second pass");
        exit(1);
    }
    uint32_t cursor[K_STATE];
    memset(cursor, 0, sizeof(cursor));
    for(int previous = 0; previous < K_STATE; ++previous) {
        for(int current = 0; current < K_STATE; ++current) {
            ElementType probability;
            if(fscanf(input, "%lf", &probability) != 1) {
                fprintf(stderr,
                        "[Error] invalid A entry on second pass at "
                        "previous=%d current=%d\n", previous, current);
                fclose(input);
                exit(1);
            }
            transition_store_write(model, previous, current,
                                   probability, cursor);
        }
    }
    fclose(input);
    transition_store_finish(model, degree, cursor);
}

VIT* create_vit(const char *b_file)
{
    VIT *model = malloc(sizeof(*model));
    if(!model) {
        perror("malloc failed in VIT* create_vit()");
        exit(1);
    }
    model->A = NULL;
    transition_sparse_init(model);

    uint32_t transition_degree[K_STATE];
    uint32_t transition_nonzero_count = 0;
    a1_scan_transition_file(transition_degree, &transition_nonzero_count);

#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
    InitElement(model, "B", b_file);
    InitElement(model, "Pi", REAL_PI_FILENAME);
    for(int i = 0; i < obserRouteLEN; ++i) model->Obroute[i] = i;
#else
    (void)b_file;
    InitElement(model, "B", NULL);
    InitElement(model, "Pi", NULL);
    InitElement(model, "ob", NULL);
#endif

    a1_materialize_transition(model, transition_degree,
                              transition_nonzero_count);
    for(int state = 0; state < K_STATE; ++state) {
        if(!isfinite(model->Pi[state]) || model->Pi[state] < 0.0 ||
           model->Pi[state] > 1.0) {
            fprintf(stderr, "[Error] invalid Pi probability at %d\n", state);
            exit(1);
        }
        for(int observation = 0; observation < T_STATE; ++observation) {
            ElementType probability = model->B[state][observation];
            if(!isfinite(probability) || probability < 0.0 ||
               probability > 1.0) {
                fprintf(stderr, "[Error] invalid B probability at [%d,%d]\n",
                        state, observation);
                exit(1);
            }
        }
    }
    return model;
}

static inline void delete_vit(VIT *model)
{
    if(model) {
        transition_sparse_delete(model);
        free(model->A);
        free(model);
    }
}

static inline void printAns(VIT *vit)
{
    printf("path: [");
    for(int i = 0; i < obserRouteLEN; ++i)
        printf("%d ",vit->Ans[i]);
    puts("]");
}

#endif
