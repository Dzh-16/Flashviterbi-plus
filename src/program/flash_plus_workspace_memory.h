#ifndef FLASHFINAL_FLASH_PLUS_WORKSPACE_MEMORY_H
#define FLASHFINAL_FLASH_PLUS_WORKSPACE_MEMORY_H

#include "flash_workspace_memory_accounting.h"

#ifndef CONVERGENT_ONE_WORKER_SCRATCH_MEMORY
#error "Define CONVERGENT_ONE_WORKER_SCRATCH_MEMORY before including flash_plus_workspace_memory.h"
#endif
#ifndef CONVERGENT_REDIVIDE_CORE_MEMORY
#error "Define CONVERGENT_REDIVIDE_CORE_MEMORY before including flash_plus_workspace_memory.h"
#endif

#define ATOMIC_INT_LOGICAL_MEMORY LOGICAL_BYTES(1, int)
#define UNIFIED_TASK_LOGICAL_MEMORY \
    (5LL * LOGICAL_BYTES(1, int) \
     + LOGICAL_BYTES(1, IntervalConnectivity) \
     + LOGICAL_BYTES(1, unsigned))
#define RECOVERY_PLAN_LOGICAL_MEMORY \
    ((7LL + 6LL * MAX_THREADS) * LOGICAL_BYTES(1, int) \
     + LOGICAL_BYTES(1, RecoveryDecision))
#define REPLAY_CANDIDATE_LOGICAL_MEMORY (3LL * LOGICAL_BYTES(1, int))

static long long calculate_memory(void) {

    long long normal_deque_memory = (long long)MAX_THREADS
        * (2LL * ATOMIC_INT_LOGICAL_MEMORY
           + LOGICAL_BYTES(NORMAL_WS_Q_SIZE, NormalEncodedTask));
    long long recovery_deque_memory = (long long)MAX_THREADS
        * (2LL * ATOMIC_INT_LOGICAL_MEMORY
           + LOGICAL_BYTES(RECOVERY_WS_Q_SIZE, EncodedTask));
    long long deque_memory = LOGICAL_MAX2(normal_deque_memory,
                                           recovery_deque_memory);

    long long worker_context_memory = (long long)MAX_THREADS
        * (LOGICAL_BYTES(1, pthread_t) + LOGICAL_BYTES(1, int));
    long long boundary_memory = (long long)MAX_THREADS
        * (LOGICAL_BYTES(1, int) + ATOMIC_INT_LOGICAL_MEMORY);
    long long segment_memory = (long long)MAX_THREADS
        * 4LL * ATOMIC_INT_LOGICAL_MEMORY;

    long long control_memory = 3LL * ATOMIC_INT_LOGICAL_MEMORY
        + 5LL * LOGICAL_BYTES(1, int) + LOGICAL_BYTES(1, VIT *);
#if MAX_THREADS > 1

    control_memory += ATOMIC_INT_LOGICAL_MEMORY;
#endif

    long long runtime_memory = deque_memory + worker_context_memory
        + boundary_memory + segment_memory + control_memory;
#if ENABLE_PERSISTENT_THREAD_POOL && MAX_THREADS > 1 && \
    CONVERGENT_SELECTED_PLAN == CONVERGENT_PLAN_SPECULATIVE
    runtime_memory += LOGICAL_BYTES(1, pthread_mutex_t)
        + 2LL * LOGICAL_BYTES(1, pthread_cond_t)
        + 4LL * LOGICAL_BYTES(1, int);
#endif

    long long one_worker_scratch = CONVERGENT_ONE_WORKER_SCRATCH_MEMORY;
    long long worker_epoch_memory = (long long)MAX_THREADS
        * (one_worker_scratch + UNIFIED_TASK_LOGICAL_MEMORY);
    long long worker_execution_memory = worker_epoch_memory
        + (USE_UNIFIED_BOUNDARY_PLAN
           ? (long long)MAX_THREADS * UNIFIED_TASK_LOGICAL_MEMORY
           : UNIFIED_TASK_LOGICAL_MEMORY);

    long long redivide_memory = CONVERGENT_REDIVIDE_CORE_MEMORY;
#if CONVERGENT_SELECTED_PLAN == CONVERGENT_PLAN_DIRECT
    redivide_memory += LOGICAL_BYTES(MAX_THREADS, int);
#endif

#if ENABLE_PERSISTENT_THREAD_POOL && MAX_THREADS > 1 && \
    CONVERGENT_SELECTED_PLAN == CONVERGENT_PLAN_SPECULATIVE

    long long persistent_idle_scratch = (long long)(MAX_THREADS - 1)
                                          * one_worker_scratch;
    redivide_memory += persistent_idle_scratch;
#endif

    long long scratch_memory = worker_execution_memory;
    if (USE_UNIFIED_BOUNDARY_PLAN)
        scratch_memory = LOGICAL_MAX2(scratch_memory, redivide_memory);
#if ENABLE_ADAPTIVE_RECOVERY && \
    CONVERGENT_SELECTED_PLAN == CONVERGENT_PLAN_SPECULATIVE
    long long recovery_plan_memory = RECOVERY_PLAN_LOGICAL_MEMORY
        + 2LL * LOGICAL_BYTES(MAX_THREADS, unsigned char)
        + (long long)MAX_THREADS * REPLAY_CANDIDATE_LOGICAL_MEMORY;
#if ENABLE_PERSISTENT_THREAD_POOL && MAX_THREADS > 1
    recovery_plan_memory += persistent_idle_scratch;
#endif
    if (USE_UNIFIED_BOUNDARY_PLAN)
        scratch_memory = LOGICAL_MAX2(scratch_memory, recovery_plan_memory);

    long long recovery_execution_memory = worker_epoch_memory
                                            + RECOVERY_PLAN_LOGICAL_MEMORY;
    if (USE_UNIFIED_BOUNDARY_PLAN)
        scratch_memory = LOGICAL_MAX2(scratch_memory,
                                       recovery_execution_memory);
#endif

    long long sparse_runtime_memory = 0;
#if ENABLE_BS_SPARSE_KERNEL

    sparse_runtime_memory += bs_sparse_logical_memory();
#endif
    return runtime_memory + scratch_memory + sparse_runtime_memory;
}

#undef ATOMIC_INT_LOGICAL_MEMORY
#undef UNIFIED_TASK_LOGICAL_MEMORY
#undef RECOVERY_PLAN_LOGICAL_MEMORY
#undef REPLAY_CANDIDATE_LOGICAL_MEMORY

#endif
