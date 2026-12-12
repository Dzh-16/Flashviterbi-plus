#if !defined(BS_TRANSITION_NAME) || !defined(BS_TRANSITION_TRACK_ARG)
#error "Define the transition specialization before including this file"
#endif

BS_SPARSE_ALWAYS_INLINE ElementType
BS_TRANSITION_NAME(const element *heap, int total, int current,
                          ElementType emission, int *selection)
{
    ElementType best = ElementTypeNegMin;
    int best_arg = -1;
    if (emission <= ElementTypeNegMin) {
        *selection = BS_TRANSITION_TRACK_ARG ? -1 : 0;
        return best;
    }

#if CONVERGENT_SPARSE_A_STORE
    if (bs_sparse_use_column(current, total)) {
        uint32_t begin = vit->a_sparse_offsets[current];
        uint32_t end = vit->a_sparse_offsets[current + 1];
#if ENABLE_SPARSE_BITMAP_COLUMNS
#if BS_COST_AUTO_BITMAP_STORAGE_BUDGET
        uint32_t key = vit->a_bitmap_column_count
                     ? vit->a_sparse_key_offsets[current] : begin;
#else
        uint32_t key = vit->a_sparse_key_offsets[current];
#endif
#endif

#if !ENABLE_SPARSE_BITMAP_COLUMNS
        for (uint32_t q = begin; q < end; ++q) {
            int previous = vit->a_sparse_previous[q];
            int heap_slot = bs_beam_lookup(previous);
            if (!heap_slot) continue;

            ElementType previous_score = BS_PREVIOUS_SCORE(heap, heap_slot, previous);
            if (previous_score <= ElementTypeNegMin) continue;
            ElementType candidate = emission + previous_score
                                  + BS_SPARSE_STORED_SCORE(
                                        vit->a_sparse_values[q]);
            if (candidate > best ||
                (candidate == best &&
                 (best_arg < 0 || (BS_TRANSITION_TRACK_ARG && heap_slot - 1 < best_arg)))) {
                best = candidate;
                best_arg = BS_TRANSITION_TRACK_ARG ? heap_slot - 1 : 0;
            }
        }
#else
        if (vit->a_bitmap_column_count == 0) {
            for (uint32_t q = begin; q < end; ++q) {
                int previous = vit->a_sparse_previous[q];
                int heap_slot = bs_beam_lookup(previous);
                if (!heap_slot) continue;

                ElementType previous_score = BS_PREVIOUS_SCORE(heap, heap_slot, previous);
                if (previous_score <= ElementTypeNegMin) continue;
                ElementType candidate = emission + previous_score
                                      + BS_SPARSE_STORED_SCORE(
                                            vit->a_sparse_values[q]);
                if (candidate > best ||
                    (candidate == best &&
                     (best_arg < 0 || (BS_TRANSITION_TRACK_ARG && heap_slot - 1 < best_arg)))) {
                    best = candidate;
                    best_arg = BS_TRANSITION_TRACK_ARG ? heap_slot - 1 : 0;
                }
            }
        } else if (vit->a_sparse_column_kind[current] == SPARSE_COLUMN_LIST) {
            for (uint32_t q = begin; q < end; ++q, ++key) {
                int previous = vit->a_sparse_previous[key];
                int heap_slot = bs_beam_lookup(previous);
                if (!heap_slot) continue;

                ElementType previous_score = BS_PREVIOUS_SCORE(heap, heap_slot, previous);
                if (previous_score <= ElementTypeNegMin) continue;
                ElementType candidate = emission + previous_score
                                      + BS_SPARSE_STORED_SCORE(
                                            vit->a_sparse_values[q]);
                if (candidate > best ||
                    (candidate == best &&
                     (best_arg < 0 || (BS_TRANSITION_TRACK_ARG && heap_slot - 1 < best_arg)))) {
                    best = candidate;
                    best_arg = BS_TRANSITION_TRACK_ARG ? heap_slot - 1 : 0;
                }
            }
        } else {
#if ENABLE_BS_BEAM_RANK_LOOKUP

            for (uint32_t w = 0; w < SPARSE_BITMAP_WORDS; ++w) {
                uint64_t column_bits = vit->a_sparse_bitmap[key + w];
                uint64_t beam_bits = bs_beam_bits[w];
                uint64_t hits = column_bits & beam_bits;
                while (hits) {
                    unsigned bit = (unsigned)__builtin_ctzll(hits);
                    uint64_t lower = (UINT64_C(1) << bit) - UINT64_C(1);
                    unsigned beam_rank = bs_beam_prefix[w]
                                       + bs_beam_popcount(beam_bits & lower);
                    int heap_slot = bs_beam_rank_slots[beam_rank];
                    uint32_t q = begin + vit->a_sparse_bitmap_rank[key + w]
                               + bs_beam_popcount(column_bits & lower);
                    int previous = (int)(w * SPARSE_BITMAP_WORD_BITS + bit);

                    ElementType previous_score = BS_PREVIOUS_SCORE(heap, heap_slot, previous);
                    ElementType candidate = emission + previous_score
                                          + BS_SPARSE_STORED_SCORE(vit->a_sparse_values[q]);
                    if (previous_score > ElementTypeNegMin &&
                        (candidate > best ||
                         (candidate == best &&
                          (best_arg < 0 || (BS_TRANSITION_TRACK_ARG && heap_slot - 1 < best_arg))))) {
                        best = candidate;
                        best_arg = BS_TRANSITION_TRACK_ARG ? heap_slot - 1 : 0;
                    }
                    hits &= hits - UINT64_C(1);
                }
            }
#else
            uint32_t q = begin;
            for (uint32_t w = 0; w < SPARSE_BITMAP_WORDS; ++w) {
                uint64_t bits = vit->a_sparse_bitmap[key + w];
                while (bits) {
                    uint32_t bit = (uint32_t)__builtin_ctzll(bits);
                    int previous = (int)(w * SPARSE_BITMAP_WORD_BITS + bit);
                    int heap_slot = bs_beam_lookup(previous);
                    if (heap_slot) {

                        ElementType previous_score = BS_PREVIOUS_SCORE(heap, heap_slot, previous);
                        ElementType candidate = emission + previous_score
                                              + BS_SPARSE_STORED_SCORE(
                                                    vit->a_sparse_values[q]);
                        if (previous_score > ElementTypeNegMin &&
                            (candidate > best ||
                             (candidate == best &&
                              (best_arg < 0 || (BS_TRANSITION_TRACK_ARG && heap_slot - 1 < best_arg))))) {
                            best = candidate;
                            best_arg = BS_TRANSITION_TRACK_ARG ? heap_slot - 1 : 0;
                        }
                    }
                    ++q;
                    bits &= bits - 1ULL;
                }
            }
#endif
        }
#endif
    } else {

        if (vit->use_sparse_transition_kernel) {
            for (int k = 0; k < total; ++k) {
                int previous = heap[k + 1].State;
                if ((unsigned)previous >= K_STATE) continue;
                ElementType transition = BS_SPARSE_STORED_SCORE(
                    transition_sparse_at(vit, previous, current));
                if (transition <= ElementTypeNegMin) continue;
                ElementType candidate = emission + heap[k + 1].Value
                                      + transition;
                if (candidate > best) {
                    best = candidate;
                    best_arg = BS_TRANSITION_TRACK_ARG ? k : 0;
                }
            }
        } else {
            for (int k = 0; k < total; ++k) {
                int previous = heap[k + 1].State;
                ElementType candidate = emission + heap[k + 1].Value
                                      + BS_SPARSE_A_SCORE(previous, current);
                if (candidate > best) {
                    best = candidate;
                    best_arg = BS_TRANSITION_TRACK_ARG ? k : 0;
                }
            }
        }
    }
#else
    if (bs_sparse_use_column(current, total)) {
        uint32_t begin = vit->a_sparse_offsets[current];
        uint32_t end = vit->a_sparse_offsets[current + 1];

        for (uint32_t q = begin; q < end; ++q) {
            int previous = vit->a_sparse_previous[q];
            int heap_slot = bs_beam_lookup(previous);
            if (!heap_slot) continue;

            ElementType previous_score = BS_PREVIOUS_SCORE(heap, heap_slot, previous);
            if (previous_score <= ElementTypeNegMin) continue;
            ElementType candidate = emission + previous_score
                                  + BS_SPARSE_A_SCORE(previous, current);
            if (candidate > best ||
                (candidate == best &&
                 (best_arg < 0 || (BS_TRANSITION_TRACK_ARG && heap_slot - 1 < best_arg)))) {
                best = candidate;
                best_arg = BS_TRANSITION_TRACK_ARG ? heap_slot - 1 : 0;
            }
        }
    } else {

        for (int k = 0; k < total; ++k) {
            int previous = heap[k + 1].State;
            if ((unsigned)previous >= K_STATE ||
                heap[k + 1].Value <= ElementTypeNegMin) continue;
            ElementType transition = BS_SPARSE_A_SCORE(previous, current);
            if (transition <= ElementTypeNegMin) continue;
            ElementType candidate = emission + heap[k + 1].Value + transition;
            if (candidate > best) {
                best = candidate;
                best_arg = BS_TRANSITION_TRACK_ARG ? k : 0;
            }
        }
    }
#endif
    *selection = BS_TRANSITION_TRACK_ARG ? best_arg : best_arg >= 0;
    return best;
}
