#ifndef FLASHFINAL_FLASH_BS_PLUS_SPARSE_KERNEL_H
#define FLASHFINAL_FLASH_BS_PLUS_SPARSE_KERNEL_H

#include "flash_bs_plus_sparse_config.h"
#include "flash_plus_transition_config.h"

#if ENABLE_BS_SPARSE_KERNEL

#ifndef CONVERGENT_SPARSE_A_STORE
#define CONVERGENT_SPARSE_A_STORE 0
#endif

#if !CONVERGENT_SPARSE_A_STORE
#ifndef BS_SPARSE_RAW_A
#define BS_SPARSE_RAW_A(model, previous, current) \
    ((model)->A[(previous)][(current)])
#endif
#endif

#ifndef BS_SPARSE_A_SCORE
#define BS_SPARSE_A_SCORE(previous, current) \
    log_prob(vit->A[(previous)][(current)])
#endif

#ifndef BS_SPARSE_STORED_SCORE
#define BS_SPARSE_STORED_SCORE(value) (value)
#endif

#if defined(__GNUC__) || defined(__clang__)
#define BS_SPARSE_ALWAYS_INLINE static inline __attribute__((always_inline))
#else
#define BS_SPARSE_ALWAYS_INLINE static inline
#endif

#if ENABLE_BS_BEAM_RANK_LOOKUP
#define BS_BEAM_RANK_WORDS ((K_STATE + 63u) / 64u)
static _Thread_local uint64_t bs_beam_bits[BS_BEAM_RANK_WORDS];
static _Thread_local BSBeamSlotIndex bs_beam_prefix[BS_BEAM_RANK_WORDS + 1u];
static _Thread_local BSBeamSlotIndex bs_beam_rank_slots[BEAM_SEARCH_WIDTH];
#define BS_BEAM_LOOKUP_BYTES \
    ((long long)sizeof(bs_beam_bits) + sizeof(bs_beam_prefix) + sizeof(bs_beam_rank_slots))
BS_SPARSE_ALWAYS_INLINE unsigned bs_beam_popcount(uint64_t bits)
{

    bits -= (bits >> 1) & UINT64_C(0x5555555555555555);
    bits = (bits & UINT64_C(0x3333333333333333))
         + ((bits >> 2) & UINT64_C(0x3333333333333333));
    bits = (bits + (bits >> 4)) & UINT64_C(0x0f0f0f0f0f0f0f0f);
    return (unsigned)((bits * UINT64_C(0x0101010101010101)) >> 56);
}
BS_SPARSE_ALWAYS_INLINE int bs_beam_lookup(int state)
{
    unsigned word = (unsigned)state >> 6;
    uint64_t mask = UINT64_C(1) << ((unsigned)state & 63u);
    uint64_t bits = bs_beam_bits[word];
    if (!(bits & mask)) return 0;
    unsigned rank = (unsigned)bs_beam_prefix[word]
                  + bs_beam_popcount(bits & (mask - UINT64_C(1)));
    return (int)bs_beam_rank_slots[rank];
}
#else
static _Thread_local BSBeamSlotIndex bs_beam_slot[K_STATE];
#define BS_BEAM_LOOKUP_BYTES ((long long)sizeof(bs_beam_slot))
BS_SPARSE_ALWAYS_INLINE int bs_beam_lookup(int state)
{
    return (int)bs_beam_slot[state];
}
#endif
#if ENABLE_BS_STATE_SCORE_CACHE
static _Thread_local ElementType bs_state_score[K_STATE];
#define BS_PREVIOUS_SCORE(heap, slot, state) bs_state_score[(state)]
#else
#define BS_PREVIOUS_SCORE(heap, slot, state) ((heap)[(slot)].Value)
#endif

#if !CONVERGENT_SPARSE_A_STORE

static void bs_sparse_build_index(VIT *model)
{
    model->a_sparse_offsets = NULL;
    model->a_sparse_previous = NULL;
    model->a_nonzero_count = 0;
    model->use_sparse_transition_kernel = 0;
#if BS_SPARSE_KERNEL_POLICY == BS_SPARSE_POLICY_DENSE
    return;
#else
    uint64_t count = 0;
    for (int previous = 0; previous < K_STATE; ++previous)
        for (int current = 0; current < K_STATE; ++current)
            if (BS_SPARSE_RAW_A(model, previous, current) > 0.0) ++count;
    if (count > UINT32_MAX) {
        fprintf(stderr, "[Error] BS sparse index exceeds uint32_t\n");
        exit(1);
    }
    model->a_nonzero_count = (uint32_t)count;
#if BS_SPARSE_KERNEL_POLICY == BS_SPARSE_POLICY_AUTO
    if (count * 100ULL > (uint64_t)K_STATE * K_STATE *
                         BS_SPARSE_BUILD_MAX_DENSITY_PERCENT)
        return;
#endif
    model->a_sparse_offsets = malloc((K_STATE + 1ULL) * sizeof(uint32_t));
    model->a_sparse_previous = count
        ? malloc((size_t)count * sizeof(BSSparseStateIndex)) : NULL;
    if (!model->a_sparse_offsets || (count && !model->a_sparse_previous)) {
        perror("malloc BS sparse index");
        exit(1);
    }
    uint32_t position = 0;
    for (int current = 0; current < K_STATE; ++current) {
        model->a_sparse_offsets[current] = position;
        for (int previous = 0; previous < K_STATE; ++previous)
            if (BS_SPARSE_RAW_A(model, previous, current) > 0.0)
                model->a_sparse_previous[position++] =
                    (BSSparseStateIndex)previous;
    }
    model->a_sparse_offsets[K_STATE] = position;
    model->a_nonzero_count = position;
    model->use_sparse_transition_kernel = 1;
#endif
}

static inline void bs_sparse_delete_index(VIT *model)
{
    free(model->a_sparse_offsets);
    free(model->a_sparse_previous);
    model->a_sparse_offsets = NULL;
    model->a_sparse_previous = NULL;
}
#endif

BS_SPARSE_ALWAYS_INLINE void
bs_sparse_prepare_beam(const element *heap, int total)
{
    if (!vit->use_sparse_transition_kernel) return;
#if ENABLE_BS_BEAM_RANK_LOOKUP

    memset(bs_beam_bits, 0, sizeof(bs_beam_bits));
    for (int k = 0; k < total; ++k) {
        int state = heap[k + 1].State;
        if ((unsigned)state < K_STATE)
            bs_beam_bits[(unsigned)state >> 6] |= UINT64_C(1) << ((unsigned)state & 63u);
    }
    unsigned prefix = 0;
    bs_beam_prefix[0] = 0;
    for (unsigned w = 0; w < BS_BEAM_RANK_WORDS; ++w) {
        prefix += bs_beam_popcount(bs_beam_bits[w]);
        bs_beam_prefix[w + 1u] = (BSBeamSlotIndex)prefix;
    }
    for (int k = 0; k < total; ++k) {
        int state = heap[k + 1].State;
        if ((unsigned)state >= K_STATE) continue;
        unsigned word = (unsigned)state >> 6;
        uint64_t mask = UINT64_C(1) << ((unsigned)state & 63u);
        unsigned rank = (unsigned)bs_beam_prefix[word]
                      + bs_beam_popcount(bs_beam_bits[word] & (mask - UINT64_C(1)));

        bs_beam_rank_slots[rank] = (BSBeamSlotIndex)(k + 1);
#if ENABLE_BS_STATE_SCORE_CACHE
        bs_state_score[state] = heap[k + 1].Value;
#endif
    }
#else
    for (int k = 0; k < total; ++k) {
        int state = heap[k + 1].State;
        if (state >= 0 && state < K_STATE) {
            bs_beam_slot[state] = (BSBeamSlotIndex)(k + 1);
#if ENABLE_BS_STATE_SCORE_CACHE
            bs_state_score[state] = heap[k + 1].Value;
#endif
        }
    }
#endif
}

BS_SPARSE_ALWAYS_INLINE void
bs_sparse_release_beam(const element *heap, int total)
{
    if (!vit->use_sparse_transition_kernel) return;
#if ENABLE_BS_BEAM_RANK_LOOKUP
    (void)heap;
    (void)total;
    memset(bs_beam_bits, 0, sizeof(bs_beam_bits));
#else
    for (int k = 0; k < total; ++k) {
        int state = heap[k + 1].State;
        if (state >= 0 && state < K_STATE) bs_beam_slot[state] = 0;
    }
#endif
}

BS_SPARSE_ALWAYS_INLINE int
bs_sparse_use_column(int current, int total)
{
    if (!vit->use_sparse_transition_kernel) return 0;
#if CONVERGENT_SPARSE_A_STORE
#if !ENABLE_SPARSE_BITMAP_COLUMNS
#if !BS_SPARSE_LIST_ENABLE_BEAM_LOOKUP
    (void)current;
    (void)total;
    return 1;
#elif BS_SPARSE_KERNEL_POLICY == BS_SPARSE_POLICY_FORCE
    (void)current;
    (void)total;
    return 1;
#else
    uint32_t degree = vit->a_sparse_offsets[current + 1]
                    - vit->a_sparse_offsets[current];
    return (uint64_t)degree * BS_SPARSE_ALPHA_DENOMINATOR
         < (uint64_t)total * BS_SPARSE_ALPHA_NUMERATOR;
#endif
#else
#if BS_SPARSE_KERNEL_POLICY == BS_SPARSE_POLICY_FORCE
    (void)current;
    (void)total;
    return 1;
#else
    uint32_t degree = vit->a_sparse_offsets[current + 1]
                    - vit->a_sparse_offsets[current];
    return (uint64_t)degree * BS_SPARSE_ALPHA_DENOMINATOR
         < (uint64_t)total * BS_SPARSE_ALPHA_NUMERATOR;
#endif
#endif
#else
#if BS_SPARSE_KERNEL_POLICY == BS_SPARSE_POLICY_FORCE
    (void)current;
    (void)total;
    return 1;
#else
    uint32_t degree = vit->a_sparse_offsets[current + 1]
                    - vit->a_sparse_offsets[current];
    return (uint64_t)degree * BS_SPARSE_ALPHA_DENOMINATOR
         < (uint64_t)total * BS_SPARSE_ALPHA_NUMERATOR;
#endif
#endif
}

#define BS_TRANSITION_NAME bs_sparse_best_transition
#define BS_TRANSITION_TRACK_ARG 1
#include "flash_bs_plus_transition_kernel.h"
#undef BS_TRANSITION_TRACK_ARG
#undef BS_TRANSITION_NAME

#define BS_TRANSITION_NAME bs_sparse_best_score
#define BS_TRANSITION_TRACK_ARG 0
#include "flash_bs_plus_transition_kernel.h"
#undef BS_TRANSITION_TRACK_ARG
#undef BS_TRANSITION_NAME

static inline long long bs_sparse_logical_memory(void)
{
    long long score_cache_bytes = 0;
#if ENABLE_BS_STATE_SCORE_CACHE
    score_cache_bytes = (long long)sizeof(bs_state_score) * MAX_THREADS;
#endif
#if CONVERGENT_SPARSE_A_STORE

    return BS_BEAM_LOOKUP_BYTES * MAX_THREADS
           + score_cache_bytes;
#else
    long long bytes = BS_BEAM_LOOKUP_BYTES * MAX_THREADS
                      + score_cache_bytes;
    bytes += 2LL * (long long)sizeof(void *)
           + (long long)sizeof(uint32_t) + (long long)sizeof(int);
    if (vit->use_sparse_transition_kernel)
        bytes += (long long)(K_STATE + 1) * sizeof(uint32_t)
               + (long long)vit->a_nonzero_count * sizeof(BSSparseStateIndex);
    return bytes;
#endif
}

#undef BS_SPARSE_ALWAYS_INLINE
#undef BS_SPARSE_STORED_SCORE

#else

#define bs_sparse_prepare_beam(heap, total) ((void)0)
#define bs_sparse_release_beam(heap, total) ((void)0)
#define bs_sparse_build_index(model) ((void)0)
#define bs_sparse_delete_index(model) ((void)0)
#define bs_sparse_logical_memory() 0LL

#endif

#endif
