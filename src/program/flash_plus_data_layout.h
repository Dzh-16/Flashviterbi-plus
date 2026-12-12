#ifndef FLASHFINAL_FLASH_PLUS_DATA_LAYOUT_H
#define FLASHFINAL_FLASH_PLUS_DATA_LAYOUT_H

#include "flash_plus_transition_config.h"
#include "flash_bs_plus_sparse_config.h"

#if ENABLE_ADAPTIVE_A_STORE && ENABLE_BS_SPARSE_KERNEL
#error "Full sparse index and BS beam sparse index cannot share VIT fields"
#endif

#define LOCAL_RECOVERY_MAX_PERCENT INTERVAL_MERGE_MAX_SPAN_PERCENT
#define LOCAL_RECOVERY_MAX_LEN \
    MAX2(1, CEIL_DIV(obserRouteLEN * LOCAL_RECOVERY_MAX_PERCENT, 100))
#define LOCAL_RECOVERY_WS_REQUIRED \
    MAX2(1, WS_EXPOSED_TASKS_FOR_LEN(LOCAL_RECOVERY_MAX_LEN))
#define BOUNDED_RECOVERY_WS_REQUIRED \
    MAX2(WS_REQUIRED_EFFECTIVE, LOCAL_RECOVERY_WS_REQUIRED)
#define NORMAL_WS_Q_SIZE WS_Q_SIZE
#define NORMAL_WS_Q_MASK WS_Q_MASK
#define RECOVERY_WS_Q_SIZE NEXT_POW2_SMALL(BOUNDED_RECOVERY_WS_REQUIRED)
#define RECOVERY_WS_Q_MASK (RECOVERY_WS_Q_SIZE - 1)

#if (RECOVERY_WS_Q_SIZE & (RECOVERY_WS_Q_SIZE - 1)) != 0
#error "RECOVERY_WS_Q_SIZE must be a power of two"
#endif

#if obserRouteLEN <= 2
#define NORMAL_INTERVAL_BITS 1
#elif obserRouteLEN <= 4
#define NORMAL_INTERVAL_BITS 2
#elif obserRouteLEN <= 8
#define NORMAL_INTERVAL_BITS 3
#elif obserRouteLEN <= 16
#define NORMAL_INTERVAL_BITS 4
#elif obserRouteLEN <= 32
#define NORMAL_INTERVAL_BITS 5
#elif obserRouteLEN <= 64
#define NORMAL_INTERVAL_BITS 6
#elif obserRouteLEN <= 128
#define NORMAL_INTERVAL_BITS 7
#elif obserRouteLEN <= 256
#define NORMAL_INTERVAL_BITS 8
#elif obserRouteLEN <= 512
#define NORMAL_INTERVAL_BITS 9
#elif obserRouteLEN <= 1024
#define NORMAL_INTERVAL_BITS 10
#elif obserRouteLEN <= 2048
#define NORMAL_INTERVAL_BITS 11
#elif obserRouteLEN <= 4096
#define NORMAL_INTERVAL_BITS 12
#elif obserRouteLEN <= 8192
#define NORMAL_INTERVAL_BITS 13
#elif obserRouteLEN <= 16384
#define NORMAL_INTERVAL_BITS 14
#else
#error "Normal task encoding requires obserRouteLEN <= 16384"
#endif

#if MAX_THREADS <= 1
#define NORMAL_ROOT_BITS 1
#elif MAX_THREADS <= 3
#define NORMAL_ROOT_BITS 2
#elif MAX_THREADS <= 7
#define NORMAL_ROOT_BITS 3
#elif MAX_THREADS <= 15
#define NORMAL_ROOT_BITS 4
#elif MAX_THREADS <= 31
#define NORMAL_ROOT_BITS 5
#elif MAX_THREADS <= 63
#define NORMAL_ROOT_BITS 6
#elif MAX_THREADS <= 127
#define NORMAL_ROOT_BITS 7
#elif MAX_THREADS <= 255
#define NORMAL_ROOT_BITS 8
#else
#define NORMAL_ROOT_BITS 16
#endif

#define NORMAL_TASK_BITS_REQUIRED \
    (2 * NORMAL_INTERVAL_BITS + NORMAL_ROOT_BITS + 2)
#if NORMAL_TASK_BITS_REQUIRED <= 32
typedef uint32_t NormalEncodedTask;
#else
typedef uint64_t NormalEncodedTask;
#endif
typedef _Atomic(NormalEncodedTask) AtomicNormalTask;

typedef double ElementType;
const ElementType ElementTypeNegMin = -DBL_MAX;

typedef struct {
    alignas(CACHE_LINE_SIZE) atomic_int top;
    alignas(CACHE_LINE_SIZE) atomic_int bottom;
    AtomicNormalTask tasks[NORMAL_WS_Q_SIZE];
    char padding[CACHE_LINE_SIZE];
} WSDeque;

typedef struct {
    alignas(CACHE_LINE_SIZE) atomic_int top;
    alignas(CACHE_LINE_SIZE) atomic_int bottom;
    atomic_uint_fast64_t tasks[RECOVERY_WS_Q_SIZE];
    char padding[CACHE_LINE_SIZE];
} RecoveryWSDeque;

typedef union {
    WSDeque normal[MAX_THREADS];
    RecoveryWSDeque recovery[MAX_THREADS];
} WSDequeStorage;

typedef struct {
    ElementType Pi[K_STATE];

    ElementType (*A)[K_STATE];
    ElementType B[T_STATE][K_STATE];
    int Obroute[obserRouteLEN];
    int Ans[obserRouteLEN];
#if ENABLE_ADAPTIVE_A_STORE
    uint32_t *a_sparse_offsets;
    uint32_t *a_sparse_key_offsets;
    SparseStateIndex *a_sparse_previous;
    ElementType *a_sparse_values;
    uint64_t *a_sparse_bitmap;
    SparseRankIndex *a_sparse_bitmap_rank;
    unsigned char *a_sparse_column_kind;
    uint32_t a_nonzero_count;
    uint32_t a_list_entry_count;
    uint32_t a_bitmap_column_count;
    int use_sparse_transition_kernel;
#endif
#if ENABLE_BS_SPARSE_KERNEL
    uint32_t *a_sparse_offsets;
    uint32_t *a_sparse_key_offsets;
    BSSparseStateIndex *a_sparse_previous;
    ElementType *a_sparse_values;
    uint64_t *a_sparse_bitmap;
    SparseRankIndex *a_sparse_bitmap_rank;
    unsigned char *a_sparse_column_kind;
    uint32_t a_nonzero_count;
    uint32_t a_list_entry_count;
    uint32_t a_bitmap_column_count;
    int use_sparse_transition_kernel;
#endif
    long long memory;
} VIT;

#endif
