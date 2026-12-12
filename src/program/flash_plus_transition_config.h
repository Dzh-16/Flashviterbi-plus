#ifndef FLASHFINAL_FLASH_PLUS_TRANSITION_CONFIG_H
#define FLASHFINAL_FLASH_PLUS_TRANSITION_CONFIG_H

#include <stdint.h>

#define PRELOG_SPARSE_AUTO         0
#define PRELOG_SPARSE_FORCE_DENSE  1
#define PRELOG_SPARSE_FORCE_SPARSE 2

#ifndef ENABLE_PRELOG_SPARSE
#define ENABLE_PRELOG_SPARSE 0
#endif

#ifndef ENABLE_ADAPTIVE_A_STORE
#define ENABLE_ADAPTIVE_A_STORE ENABLE_PRELOG_SPARSE
#endif
#ifndef PRELOG_SPARSE_POLICY
#define PRELOG_SPARSE_POLICY PRELOG_SPARSE_AUTO
#endif
#ifndef PRELOG_SPARSE_MAX_DENSITY_PERCENT

#define PRELOG_SPARSE_MAX_DENSITY_PERCENT 60
#endif

#if ENABLE_PRELOG_SPARSE && !ENABLE_MODEL_PRELOG
#error "PreLog sparse transition index requires ENABLE_MODEL_PRELOG=1"
#endif
#if ENABLE_ADAPTIVE_A_STORE != 0 && ENABLE_ADAPTIVE_A_STORE != 1
#error "ENABLE_ADAPTIVE_A_STORE must be 0 or 1"
#endif
#if PRELOG_SPARSE_POLICY < PRELOG_SPARSE_AUTO || \
    PRELOG_SPARSE_POLICY > PRELOG_SPARSE_FORCE_SPARSE
#error "PRELOG_SPARSE_POLICY must be auto, force-dense, or force-sparse"
#endif
#if PRELOG_SPARSE_MAX_DENSITY_PERCENT < 0 || \
    PRELOG_SPARSE_MAX_DENSITY_PERCENT > 100
#error "PRELOG_SPARSE_MAX_DENSITY_PERCENT must be in [0, 100]"
#endif

#if ENABLE_ADAPTIVE_A_STORE

#if K_STATE <= 64
typedef uint8_t SparseStateIndex;
#elif K_STATE <= 65536
typedef uint16_t SparseStateIndex;
#else
typedef uint32_t SparseStateIndex;
#endif
#endif


#define SPARSE_COLUMN_LIST   0u
#define SPARSE_COLUMN_BITMAP 1u
#define SPARSE_BITMAP_WORD_BITS 64u
#define SPARSE_BITMAP_WORDS \
    ((K_STATE + SPARSE_BITMAP_WORD_BITS - 1u) / SPARSE_BITMAP_WORD_BITS)

#ifndef ENABLE_SPARSE_BITMAP_COLUMNS
#define ENABLE_SPARSE_BITMAP_COLUMNS 0
#endif
#if ENABLE_SPARSE_BITMAP_COLUMNS != 0 && ENABLE_SPARSE_BITMAP_COLUMNS != 1
#error "ENABLE_SPARSE_BITMAP_COLUMNS must be 0 or 1"
#endif

#ifndef SPARSE_BITMAP_SPACE_FACTOR_NUMERATOR
#define SPARSE_BITMAP_SPACE_FACTOR_NUMERATOR 3u
#endif
#ifndef SPARSE_BITMAP_SPACE_FACTOR_DENOMINATOR
#define SPARSE_BITMAP_SPACE_FACTOR_DENOMINATOR 1u
#endif
#if SPARSE_BITMAP_SPACE_FACTOR_NUMERATOR == 0 || \
    SPARSE_BITMAP_SPACE_FACTOR_DENOMINATOR == 0
#error "Sparse bitmap space factor must be positive"
#endif

#if K_STATE <= 256
typedef uint8_t SparseRankIndex;
#elif K_STATE <= 65536
typedef uint16_t SparseRankIndex;
#else
typedef uint32_t SparseRankIndex;
#endif

#define A_LAYOUT_AUTO       0
#define A_LAYOUT_TRANSPOSED 1
#define A_LAYOUT_NATIVE     2

#ifndef A_LAYOUT_POLICY
#define A_LAYOUT_POLICY A_LAYOUT_AUTO
#endif
#ifndef A_LAYOUT_SMALL_BEAM_MAX
#define A_LAYOUT_SMALL_BEAM_MAX 128
#endif
#ifndef A_LAYOUT_LARGE_K_MIN
#define A_LAYOUT_LARGE_K_MIN 2048
#endif
#ifndef A_LAYOUT_BEAM_WIDTH
#define A_LAYOUT_BEAM_WIDTH K_STATE
#endif

#if A_LAYOUT_POLICY == A_LAYOUT_AUTO
#if (A_LAYOUT_BEAM_WIDTH <= A_LAYOUT_SMALL_BEAM_MAX) && \
    (K_STATE >= A_LAYOUT_LARGE_K_MIN)
#define A_LAYOUT_SELECTED A_LAYOUT_NATIVE
#else
#define A_LAYOUT_SELECTED A_LAYOUT_TRANSPOSED
#endif
#elif A_LAYOUT_POLICY == A_LAYOUT_TRANSPOSED || \
      A_LAYOUT_POLICY == A_LAYOUT_NATIVE
#define A_LAYOUT_SELECTED A_LAYOUT_POLICY
#else
#error "A_LAYOUT_POLICY must be auto, transposed, or native"
#endif

#if A_LAYOUT_BEAM_WIDTH > K_STATE
#error "A_LAYOUT_BEAM_WIDTH must not exceed K_STATE"
#endif

#ifndef MODEL_SCORE
#define MODEL_SCORE(value) (value)
#endif

#if A_LAYOUT_SELECTED == A_LAYOUT_TRANSPOSED
#define A_SCORE(previous, current) \
    MODEL_SCORE(vit->A[(current)][(previous)])
#define CACHE_A_CURRENT_ROW(name, current) \
    const ElementType *name = vit->A[(current)]
#define A_CACHED_CURRENT(name, previous, current) \
    MODEL_SCORE((name)[(previous)])
#else
#define A_SCORE(previous, current) \
    MODEL_SCORE(vit->A[(previous)][(current)])
#define CACHE_A_CURRENT_ROW(name, current) ((void)0)
#define A_CACHED_CURRENT(name, previous, current) \
    MODEL_SCORE(vit->A[(previous)][(current)])
#endif

#endif
