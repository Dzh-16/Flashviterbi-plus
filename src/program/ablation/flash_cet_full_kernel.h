#ifndef FLASHFINAL_FLASH_CET_FULL_KERNEL_H
#define FLASHFINAL_FLASH_CET_FULL_KERNEL_H

static __attribute__((always_inline)) inline ElementType
a1_no_prelog_best(const ElementType *prev_score, int current,
                  int observation, int *arg_max)
{
    ElementType emission_raw = vit->B[current][observation];
    if(emission_raw <= 0.0) {

        if(arg_max) *arg_max = -1;
        return ElementTypeNegMin;
    }

    ElementType emission = log(emission_raw);
    ElementType score = ElementTypeNegMin;
    int arg = -1;
    if(!vit->use_sparse_transition_kernel) {

        for(int previous = 0; previous < K_STATE; ++previous) {
            ElementType candidate = emission + prev_score[previous]
                                  + log(transition_dense_at(vit, previous,
                                                            current));
            if(candidate > score) arg = previous, score = candidate;
        }
    } else {

        uint32_t begin = vit->a_sparse_offsets[current];
        uint32_t end = vit->a_sparse_offsets[current + 1];
#if ENABLE_SPARSE_BITMAP_COLUMNS
        uint32_t key = vit->a_sparse_key_offsets[current];
        if(vit->a_sparse_column_kind[current] == SPARSE_COLUMN_BITMAP) {
            uint32_t q = begin;
            for(uint32_t w = 0; w < SPARSE_BITMAP_WORDS; ++w) {
                uint64_t bits = vit->a_sparse_bitmap[key + w];
                while(bits) {
                    uint32_t bit = (uint32_t)__builtin_ctzll(bits);
                    int previous = (int)(w * SPARSE_BITMAP_WORD_BITS + bit);
                    ElementType candidate = emission + prev_score[previous]
                                          + log(vit->a_sparse_values[q++]);
                    if(candidate > score) arg = previous, score = candidate;
                    bits &= bits - 1ULL;
                }
            }
        } else
#endif
        {
#if !ENABLE_SPARSE_BITMAP_COLUMNS
            uint32_t key = begin;
#endif
            for(uint32_t q = begin; q < end; ++q, ++key) {
                int previous = vit->a_sparse_previous[key];
                ElementType candidate = emission + prev_score[previous]
                                      + log(vit->a_sparse_values[q]);
                if(candidate > score) arg = previous, score = candidate;
            }
        }
    }
    if(arg_max) *arg_max = arg;
    return score;
}

#endif
