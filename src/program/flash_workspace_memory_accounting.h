#ifndef FLASHFINAL_FLASH_WORKSPACE_MEMORY_ACCOUNTING_H
#define FLASHFINAL_FLASH_WORKSPACE_MEMORY_ACCOUNTING_H

#define LOGICAL_BYTES(count, type) \
    ((long long)(count) * (long long)sizeof(type))
#define LOGICAL_MAX2(a, b) ((a) > (b) ? (a) : (b))
#define LOGICAL_MAX3(a, b, c) LOGICAL_MAX2(LOGICAL_MAX2((a), (b)), (c))

#define LOGICAL_INTERVAL_QUEUE_MEMORY(length) \
    (2LL * LOGICAL_BYTES((length), int))

#define LOGICAL_LEGACY_THREAD_POOL_MEMORY(thread_count) \
    (LOGICAL_BYTES((thread_count), pthread_t) \
     + LOGICAL_BYTES(1, pthread_mutex_t) \
     + LOGICAL_BYTES(1, pthread_cond_t) \
     + 3LL * LOGICAL_BYTES(1, int))

#define LOGICAL_FULL_WORKER_SCRATCH(state_count) \
    (2LL * LOGICAL_BYTES((state_count), ElementType) \
     + 2LL * LOGICAL_BYTES((state_count), int))

#define LOGICAL_NDIVIDE_RETIREMENT_MEMORY(trace_count) \
    (3LL * LOGICAL_BYTES((trace_count), unsigned char) \
     + 4LL * LOGICAL_BYTES((trace_count), int))

#endif
