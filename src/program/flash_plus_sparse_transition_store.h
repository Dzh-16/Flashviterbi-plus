#ifndef FLASHFINAL_FLASH_PLUS_SPARSE_TRANSITION_STORE_H
#define FLASHFINAL_FLASH_PLUS_SPARSE_TRANSITION_STORE_H

#if ENABLE_ADAPTIVE_A_STORE
typedef SparseStateIndex TransitionSparseStateIndex;
#elif ENABLE_BS_SPARSE_KERNEL
typedef BSSparseStateIndex TransitionSparseStateIndex;
#endif

#if ENABLE_ADAPTIVE_A_STORE || ENABLE_BS_SPARSE_KERNEL

static inline ElementType
transition_dense_at(const VIT *model, int previous, int current)
{
#if A_LAYOUT_SELECTED == A_LAYOUT_TRANSPOSED
    return model->A[current][previous];
#else
    return model->A[previous][current];
#endif
}

static inline int transition_sparse_policy_selected(uint32_t nonzero_count)
{
#if ENABLE_ADAPTIVE_A_STORE
#if PRELOG_SPARSE_POLICY == PRELOG_SPARSE_FORCE_DENSE
    (void)nonzero_count;
    return 0;
#elif PRELOG_SPARSE_POLICY == PRELOG_SPARSE_FORCE_SPARSE
    (void)nonzero_count;
    return 1;
#else
    return (uint64_t)nonzero_count * 100u <=
           (uint64_t)K_STATE * K_STATE *
           PRELOG_SPARSE_MAX_DENSITY_PERCENT;
#endif
#else
#if BS_TRANSITION_STORE_POLICY == BS_SPARSE_POLICY_DENSE
    (void)nonzero_count;
    return 0;
#elif BS_TRANSITION_STORE_POLICY == BS_SPARSE_POLICY_FORCE
    (void)nonzero_count;
    return 1;
#else
    return (uint64_t)nonzero_count * 100u <=
           (uint64_t)K_STATE * K_STATE *
           BS_SPARSE_BUILD_MAX_DENSITY_PERCENT;
#endif
#endif
}

static inline void transition_sparse_init(VIT *model)
{
    model->a_sparse_offsets = NULL;
    model->a_sparse_key_offsets = NULL;
    model->a_sparse_previous = NULL;
    model->a_sparse_values = NULL;
    model->a_sparse_bitmap = NULL;
    model->a_sparse_bitmap_rank = NULL;
    model->a_sparse_column_kind = NULL;
    model->a_nonzero_count = 0;
    model->a_list_entry_count = 0;
    model->a_bitmap_column_count = 0;
    model->use_sparse_transition_kernel = 0;
}

static void transition_sparse_allocation_failed(void)
{
    perror("malloc sparse transition store");
    exit(1);
}

static void transition_store_allocate(VIT *model, uint32_t nonzero_count,
                                      const uint32_t degree[K_STATE])
{
    model->a_nonzero_count = nonzero_count;
    model->use_sparse_transition_kernel =
        transition_sparse_policy_selected(nonzero_count);
    if (!model->use_sparse_transition_kernel) {
        model->A = malloc((size_t)K_STATE * sizeof(*model->A));
        if (!model->A) transition_sparse_allocation_failed();
        return;
    }

#if ENABLE_SPARSE_BITMAP_COLUMNS
    int allow_bitmap_columns = 1;
    const uint32_t bitmap_index_bytes = SPARSE_BITMAP_WORDS *
        (uint32_t)(sizeof(uint64_t) + sizeof(SparseRankIndex));
#if BS_COST_AUTO_BITMAP_STORAGE_BUDGET

    uint64_t hybrid_index_bytes = (K_STATE + 1ULL) * sizeof(uint32_t)
                               + (uint64_t)K_STATE * sizeof(unsigned char);
    for (int current = 0; current < K_STATE; ++current) {
        uint64_t list_bytes = (uint64_t)degree[current]
                           * sizeof(TransitionSparseStateIndex);
        hybrid_index_bytes += list_bytes <= bitmap_index_bytes
                            ? list_bytes : bitmap_index_bytes;
    }
    allow_bitmap_columns = hybrid_index_bytes <=
        (uint64_t)nonzero_count * sizeof(TransitionSparseStateIndex);
#endif
#endif
    model->a_sparse_offsets =
        malloc((K_STATE + 1ULL) * sizeof(uint32_t));
#if ENABLE_SPARSE_BITMAP_COLUMNS
    if (allow_bitmap_columns) {
        model->a_sparse_key_offsets =
            malloc((K_STATE + 1ULL) * sizeof(uint32_t));
        model->a_sparse_column_kind =
            malloc((size_t)K_STATE * sizeof(unsigned char));
    }
#endif
    model->a_sparse_values = nonzero_count
        ? malloc((size_t)nonzero_count * sizeof(ElementType)) : NULL;
    if (!model->a_sparse_offsets ||
#if ENABLE_SPARSE_BITMAP_COLUMNS
        (allow_bitmap_columns &&
         (!model->a_sparse_key_offsets || !model->a_sparse_column_kind)) ||
#endif
        (nonzero_count && !model->a_sparse_values))
        transition_sparse_allocation_failed();

    uint32_t value_cursor = 0;
    uint32_t list_cursor = 0;
    uint32_t bitmap_word_cursor = 0;

    for (int current = 0; current < K_STATE; ++current) {
        model->a_sparse_offsets[current] = value_cursor;
        value_cursor += degree[current];
#if ENABLE_SPARSE_BITMAP_COLUMNS
        if (!allow_bitmap_columns ||
            (uint64_t)degree[current] * sizeof(TransitionSparseStateIndex) *
                SPARSE_BITMAP_SPACE_FACTOR_DENOMINATOR
            <= (uint64_t)bitmap_index_bytes *
                SPARSE_BITMAP_SPACE_FACTOR_NUMERATOR) {
            if (allow_bitmap_columns) {
                model->a_sparse_column_kind[current] = SPARSE_COLUMN_LIST;
                model->a_sparse_key_offsets[current] = list_cursor;
            }
            list_cursor += degree[current];
        } else {
            model->a_sparse_column_kind[current] = SPARSE_COLUMN_BITMAP;
            model->a_sparse_key_offsets[current] = bitmap_word_cursor;
            bitmap_word_cursor += SPARSE_BITMAP_WORDS;
            ++model->a_bitmap_column_count;
        }
#else
        list_cursor += degree[current];
#endif
    }
    model->a_sparse_offsets[K_STATE] = value_cursor;
#if ENABLE_SPARSE_BITMAP_COLUMNS
    if (allow_bitmap_columns)
        model->a_sparse_key_offsets[K_STATE] = list_cursor + bitmap_word_cursor;
#endif
    model->a_list_entry_count = list_cursor;

    model->a_sparse_previous = list_cursor
        ? malloc((size_t)list_cursor * sizeof(TransitionSparseStateIndex))
        : NULL;
    model->a_sparse_bitmap = bitmap_word_cursor
        ? calloc((size_t)bitmap_word_cursor, sizeof(uint64_t)) : NULL;
    model->a_sparse_bitmap_rank = bitmap_word_cursor
        ? malloc((size_t)bitmap_word_cursor * sizeof(SparseRankIndex)) : NULL;
    if ((list_cursor && !model->a_sparse_previous) ||
        (bitmap_word_cursor &&
         (!model->a_sparse_bitmap || !model->a_sparse_bitmap_rank)))
        transition_sparse_allocation_failed();

    if (value_cursor != nonzero_count) {
        fprintf(stderr,
                "[Error] sparse degree sum changed: expected=%u actual=%u\n",
                nonzero_count, value_cursor);
        exit(1);
    }
}

static inline void
transition_store_write(VIT *model, int previous, int current,
                       ElementType probability,
                       uint32_t cursor[K_STATE])
{

    if (model->use_sparse_transition_kernel && probability <= 0.0) return;
    ElementType score = probability;
    if (!model->use_sparse_transition_kernel) {
#if A_LAYOUT_SELECTED == A_LAYOUT_TRANSPOSED
        model->A[current][previous] = score;
#else
        model->A[previous][current] = score;
#endif
        return;
    }

    uint32_t local = cursor[current]++;
    uint32_t value_begin = model->a_sparse_offsets[current];
#if ENABLE_SPARSE_BITMAP_COLUMNS
#if BS_COST_AUTO_BITMAP_STORAGE_BUDGET
    uint32_t key_begin = model->a_sparse_key_offsets
                       ? model->a_sparse_key_offsets[current] : value_begin;
#else
    uint32_t key_begin = model->a_sparse_key_offsets[current];
#endif
#else
    uint32_t key_begin = value_begin;
#endif
    model->a_sparse_values[value_begin + local] = score;
#if ENABLE_SPARSE_BITMAP_COLUMNS
#if BS_COST_AUTO_BITMAP_STORAGE_BUDGET
    if (!model->a_sparse_column_kind ||
        model->a_sparse_column_kind[current] == SPARSE_COLUMN_LIST) {
#else
    if (model->a_sparse_column_kind[current] == SPARSE_COLUMN_LIST) {
#endif
        model->a_sparse_previous[key_begin + local] =
            (TransitionSparseStateIndex)previous;
    } else {
        uint32_t word = (uint32_t)previous / SPARSE_BITMAP_WORD_BITS;
        uint32_t bit = (uint32_t)previous % SPARSE_BITMAP_WORD_BITS;
        model->a_sparse_bitmap[key_begin + word] |= 1ULL << bit;
    }
#else
    model->a_sparse_previous[key_begin + local] =
        (TransitionSparseStateIndex)previous;
#endif
}

static void transition_store_finish(VIT *model,
                                    const uint32_t degree[K_STATE],
                                    const uint32_t cursor[K_STATE])
{
    if (!model->use_sparse_transition_kernel) return;
    uint32_t filled = 0;
    for (int current = 0; current < K_STATE; ++current) {
        if (cursor[current] != degree[current]) {
            fprintf(stderr,
                    "[Error] sparse column degree changed: current=%d "
                    "expected=%u actual=%u\n",
                    current, degree[current], cursor[current]);
            exit(1);
        }
        filled += cursor[current];
#if ENABLE_SPARSE_BITMAP_COLUMNS
        if (model->a_bitmap_column_count &&
            model->a_sparse_column_kind[current] == SPARSE_COLUMN_BITMAP) {
            uint32_t key_begin = model->a_sparse_key_offsets[current];
            SparseRankIndex rank = 0;
            for (uint32_t word = 0; word < SPARSE_BITMAP_WORDS; ++word) {
                model->a_sparse_bitmap_rank[key_begin + word] = rank;
                rank = (SparseRankIndex)(rank +
                    __builtin_popcountll(model->a_sparse_bitmap[key_begin + word]));
            }
        }
#endif
    }
    if (filled != model->a_nonzero_count) {
        fprintf(stderr,
                "[Error] sparse transition count changed: expected=%u "
                "actual=%u\n",
                model->a_nonzero_count, filled);
        exit(1);
    }
}

static inline ElementType
transition_sparse_at(const VIT *model, int previous, int current)
{
    if ((unsigned)previous >= K_STATE || (unsigned)current >= K_STATE)
        return ElementTypeNegMin;
    uint32_t value_begin = model->a_sparse_offsets[current];
    uint32_t value_end = model->a_sparse_offsets[current + 1];
#if ENABLE_SPARSE_BITMAP_COLUMNS
#if BS_COST_AUTO_BITMAP_STORAGE_BUDGET
    uint32_t key_begin = model->a_sparse_key_offsets
                       ? model->a_sparse_key_offsets[current] : value_begin;
#else
    uint32_t key_begin = model->a_sparse_key_offsets[current];
#endif
#else
    uint32_t key_begin = value_begin;
#endif
#if !ENABLE_SPARSE_BITMAP_COLUMNS
    {
#else
#if BS_COST_AUTO_BITMAP_STORAGE_BUDGET
    if (!model->a_sparse_column_kind ||
        model->a_sparse_column_kind[current] == SPARSE_COLUMN_LIST) {
#else
    if (model->a_sparse_column_kind[current] == SPARSE_COLUMN_LIST) {
#endif
#endif
        uint32_t left = 0;
        uint32_t right = value_end - value_begin;
        while (left < right) {
            uint32_t middle = left + (right - left) / 2;
            int state = model->a_sparse_previous[key_begin + middle];
            if (state < previous) left = middle + 1;
            else right = middle;
        }
        if (left == value_end - value_begin ||
            model->a_sparse_previous[key_begin + left] != previous)
            return ElementTypeNegMin;
        return model->a_sparse_values[value_begin + left];
    }

    uint32_t word_index = (uint32_t)previous / SPARSE_BITMAP_WORD_BITS;
    uint32_t bit = (uint32_t)previous % SPARSE_BITMAP_WORD_BITS;
    uint64_t word = model->a_sparse_bitmap[key_begin + word_index];
    uint64_t target = 1ULL << bit;
    if (!(word & target)) return ElementTypeNegMin;
    uint64_t lower = bit ? word & (target - 1ULL) : 0ULL;
    uint32_t rank = model->a_sparse_bitmap_rank[key_begin + word_index]
                  + (uint32_t)__builtin_popcountll(lower);
    return model->a_sparse_values[value_begin + rank];
}

static inline ElementType
transition_score_at(const VIT *model, int previous, int current)
{
    return model->use_sparse_transition_kernel
        ? transition_sparse_at(model, previous, current)
        : transition_dense_at(model, previous, current);
}

static inline void transition_sparse_delete(VIT *model)
{
    free(model->a_sparse_offsets);
    free(model->a_sparse_key_offsets);
    free(model->a_sparse_previous);
    free(model->a_sparse_values);
    free(model->a_sparse_bitmap);
    free(model->a_sparse_bitmap_rank);
    free(model->a_sparse_column_kind);
}

#else

static inline ElementType
transition_dense_at(const VIT *model, int previous, int current)
{
#if A_LAYOUT_SELECTED == A_LAYOUT_TRANSPOSED
    return model->A[current][previous];
#else
    return model->A[previous][current];
#endif
}

#define transition_score_at(model, previous, current) \
    transition_dense_at((model), (previous), (current))
#define transition_sparse_init(model) ((void)0)
#define transition_sparse_delete(model) ((void)0)

#endif

#endif
