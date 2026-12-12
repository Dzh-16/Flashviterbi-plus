#ifndef FLASHFINAL_FLASH_PLUS_MODEL_IO_H
#define FLASHFINAL_FLASH_PLUS_MODEL_IO_H

static double model_log_preprocess_time;

#ifndef ENABLE_MODEL_PRELOG
#define ENABLE_MODEL_PRELOG 1
#endif

static inline double model_elapsed_seconds(const struct timespec *start,
                                           const struct timespec *end) {
    return (end->tv_sec - start->tv_sec)
         + (end->tv_nsec - start->tv_nsec) * 1e-9;
}

static void build_path(char *buffer, size_t size, const char *kind,
                       const char *specific_file) {
#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
    if (specific_file) {
        snprintf(buffer, size, "%s%s", data_path, specific_file);
    } else {
        snprintf(buffer, size, "%s%s.txt", data_path, kind);
    }
#else
    (void)specific_file;
    snprintf(buffer, size, "%s%s_%s.txt", data_path, kind, data_suffix);
#endif
}

static void scan_transition_file(uint32_t degree[K_STATE],
                                 uint32_t *nonzero_count,
                                 const char *specific_file)
{
    char path[512];
    build_path(path, sizeof(path), "A", specific_file);
    FILE *input = fopen(path, "r");
    if (!input) {
        fprintf(stderr, "[Error] Cannot open file: %s\n", path);
        exit(1);
    }
    memset(degree, 0, (size_t)K_STATE * sizeof(uint32_t));
    uint64_t count = 0;
    for (int previous = 0; previous < K_STATE; ++previous) {
        for (int current = 0; current < K_STATE; ++current) {
            ElementType probability;
            if (fscanf(input, "%lf", &probability) != 1) {
                fprintf(stderr,
                        "[Error] Invalid A entry at previous=%d current=%d\n",
                        previous, current);
                fclose(input);
                exit(1);
            }
            if (!isfinite(probability) || probability < 0.0) {
                fprintf(stderr,
                        "[Error] A must contain finite non-negative values: "
                        "previous=%d current=%d value=%g\n",
                        previous, current, probability);
                fclose(input);
                exit(1);
            }
            if (probability > 0.0) {
                ++degree[current];
                ++count;
            }
        }
    }
    fclose(input);
    if (count > UINT32_MAX) {
        fprintf(stderr, "[Error] transition store exceeds uint32_t\n");
        exit(1);
    }
    *nonzero_count = (uint32_t)count;
}

static void materialize_transition_file(VIT *model,
                                        const uint32_t degree[K_STATE],
                                        uint32_t nonzero_count,
                                        const char *specific_file)
{
#if ENABLE_ADAPTIVE_A_STORE || ENABLE_BS_SPARSE_KERNEL
    transition_store_allocate(model, nonzero_count, degree);
#else
    (void)degree;
    (void)nonzero_count;
    model->A = malloc((size_t)K_STATE * sizeof(*model->A));
    if (!model->A) {
        perror("malloc transition matrix");
        exit(1);
    }
#endif

    char path[512];
    build_path(path, sizeof(path), "A", specific_file);
    FILE *input = fopen(path, "r");
    if (!input) {
        fprintf(stderr, "[Error] Cannot open file: %s\n", path);
        exit(1);
    }
    uint32_t cursor[K_STATE];
    memset(cursor, 0, sizeof(cursor));
    for (int previous = 0; previous < K_STATE; ++previous) {
        for (int current = 0; current < K_STATE; ++current) {
            ElementType probability;
            if (fscanf(input, "%lf", &probability) != 1) {
                fprintf(stderr,
                        "[Error] Invalid A entry on second pass at "
                        "previous=%d current=%d\n",
                        previous, current);
                fclose(input);
                exit(1);
            }
#if ENABLE_ADAPTIVE_A_STORE || ENABLE_BS_SPARSE_KERNEL
            transition_store_write(model, previous, current,
                                   probability, cursor);
#else
            ElementType score = probability;
#if A_LAYOUT_SELECTED == A_LAYOUT_TRANSPOSED
            model->A[current][previous] = score;
#else
            model->A[previous][current] = score;
#endif
#endif
        }
    }
    fclose(input);
#if ENABLE_ADAPTIVE_A_STORE || ENABLE_BS_SPARSE_KERNEL
    transition_store_finish(model, degree, cursor);
#endif
}

static void init_element(VIT *model, const char *kind,
                         const char *specific_file) {
    char path[512];
    build_path(path, sizeof(path), kind, specific_file);
    FILE *input = fopen(path, "r");
    if (!input) {
        fprintf(stderr, "[Error] Cannot open file: %s\n", path);
        exit(1);
    }

    if (strcmp(kind, "Pi") == 0) {
        for (int i = 0; i < K_STATE; ++i)
            fscanf(input, "%lf", &model->Pi[i]);
    } else if (strcmp(kind, "B") == 0) {
#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
        for (int observation = 0; observation < T_STATE; ++observation)
            for (int state = 0; state < K_STATE; ++state)
                fscanf(input, "%lf", &model->B[observation][state]);
#else
        for (int state = 0; state < K_STATE; ++state)
            for (int observation = 0; observation < T_STATE; ++observation)
                fscanf(input, "%lf", &model->B[observation][state]);
#endif
    } else if (strcmp(kind, "ob") == 0) {
        for (int i = 0; i < obserRouteLEN; ++i)
            fscanf(input, "%d", &model->Obroute[i]);
    } else {
        fprintf(stderr, "[Error] Unknown matrix type: %s\n", kind);
        fclose(input);
        exit(1);
    }
    fclose(input);
}

static VIT *create_vit(const char *b_file) {
    VIT *model = malloc(sizeof(*model));
    if (!model) {
        perror("malloc failed");
        exit(1);
    }
    model->A = NULL;
    transition_sparse_init(model);

    for (int i = 0; i < obserRouteLEN; ++i) model->Ans[i] = -1;
    uint32_t transition_degree[K_STATE];
    uint32_t transition_nonzero_count = 0;

#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL

    scan_transition_file(transition_degree, &transition_nonzero_count,
                         REAL_A_FILENAME);
    init_element(model, "Pi", REAL_PI_FILENAME);
    init_element(model, "B", b_file);
    for (int i = 0; i < obserRouteLEN; ++i) model->Obroute[i] = i;
#else
    (void)b_file;
    scan_transition_file(transition_degree, &transition_nonzero_count, NULL);
    init_element(model, "B", NULL);
    init_element(model, "Pi", NULL);
    init_element(model, "ob", NULL);
#endif

    materialize_transition_file(model, transition_degree,
                                transition_nonzero_count,
#if FLASH_DATA_MODE == FLASH_DATA_MODE_REAL
                                REAL_A_FILENAME
#else
                                NULL
#endif
    );
    return model;
}

static void model_apply_prelog(VIT *model) {
    model_log_preprocess_time = 0.0;
#if ENABLE_MODEL_PRELOG
    struct timespec start = {0, 0}, end = {0, 0};
    clock_gettime(CLOCK_MONOTONIC, &start);
#if ENABLE_ADAPTIVE_A_STORE || ENABLE_BS_SPARSE_KERNEL
    if (model->use_sparse_transition_kernel) {

        for (uint32_t i = 0; i < model->a_nonzero_count; ++i)
            model->a_sparse_values[i] = log(model->a_sparse_values[i]);
    } else
#endif
    {
        for (int i = 0; i < K_STATE; ++i)
            for (int j = 0; j < K_STATE; ++j)
                model->A[i][j] = log(model->A[i][j]);
    }
    for (int i = 0; i < K_STATE; ++i)
        model->Pi[i] = log(model->Pi[i]);
    for (int i = 0; i < T_STATE; ++i)
        for (int j = 0; j < K_STATE; ++j)
            model->B[i][j] = log(model->B[i][j]);
    clock_gettime(CLOCK_MONOTONIC, &end);
    model_log_preprocess_time = model_elapsed_seconds(&start, &end);
#else
    (void)model;
#endif
}

static inline void delete_vit(VIT *model) {
    transition_sparse_delete(model);
    free(model->A);
    free(model);
}

static void print_ans(const VIT *model) {
    printf("path: [");
    for (int i = 0; i < obserRouteLEN; ++i) printf("%d ", model->Ans[i]);
    puts("]");
}

#endif
