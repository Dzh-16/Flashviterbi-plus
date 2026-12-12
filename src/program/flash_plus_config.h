#ifndef FLASHFINAL_FLASH_PLUS_CONFIG_H
#define FLASHFINAL_FLASH_PLUS_CONFIG_H

#if defined(__GNUC__) && K_STATE >= 256 && K_STATE <= 1024
#define HOT_FUNCTION __attribute__((aligned(64)))
#else
#define HOT_FUNCTION
#endif

#ifndef ENABLE_ADAPTIVE_RECOVERY
#define ENABLE_ADAPTIVE_RECOVERY 1
#endif
#ifndef CONVERGENT_BOUNDED_LOCAL_RECOVERY
#define CONVERGENT_BOUNDED_LOCAL_RECOVERY 1
#endif
#ifndef ENABLE_PERSISTENT_THREAD_POOL
#define ENABLE_PERSISTENT_THREAD_POOL 1
#endif
#ifndef BOUNDARY_PROBE_BOUNDED
#define BOUNDARY_PROBE_BOUNDED 1
#endif
#ifndef BOUNDARY_PROBE_MIN
#define BOUNDARY_PROBE_MIN 32
#endif

#ifndef BOUNDARY_PROBE_DMAX_MULTIPLIER
#define BOUNDARY_PROBE_DMAX_MULTIPLIER 2
#endif
#ifndef BOUNDARY_PROBE_DMAX_PERCENT
#define BOUNDARY_PROBE_DMAX_PERCENT (100 * BOUNDARY_PROBE_DMAX_MULTIPLIER)
#endif

#ifndef BOUNDARY_PROBE_CONFIRM_STEPS
#define BOUNDARY_PROBE_CONFIRM_STEPS 1
#endif
#ifndef BOUNDARY_CONVERGENCE_REACHABLE_ONLY
#define BOUNDARY_CONVERGENCE_REACHABLE_ONLY 1
#endif
#ifndef INTERVAL_MERGE_MAX_SPAN_PERCENT
#define INTERVAL_MERGE_MAX_SPAN_PERCENT 60
#endif
#ifndef LOCAL_RECOVERY_MAX_GLOBAL_COST_PERCENT
#define LOCAL_RECOVERY_MAX_GLOBAL_COST_PERCENT 50
#endif

#if ENABLE_ADAPTIVE_RECOVERY != 0 && ENABLE_ADAPTIVE_RECOVERY != 1
#error "ENABLE_ADAPTIVE_RECOVERY must be 0 or 1"
#endif
#if CONVERGENT_BOUNDED_LOCAL_RECOVERY != 0 && \
    CONVERGENT_BOUNDED_LOCAL_RECOVERY != 1
#error "CONVERGENT_BOUNDED_LOCAL_RECOVERY must be 0 or 1"
#endif
#if ENABLE_PERSISTENT_THREAD_POOL != 0 && ENABLE_PERSISTENT_THREAD_POOL != 1
#error "ENABLE_PERSISTENT_THREAD_POOL must be 0 or 1"
#endif
#if BOUNDARY_PROBE_BOUNDED != 0 && BOUNDARY_PROBE_BOUNDED != 1
#error "BOUNDARY_PROBE_BOUNDED must be 0 or 1"
#endif
#if BOUNDARY_PROBE_MIN < 0
#error "BOUNDARY_PROBE_MIN must be non-negative"
#endif
#if BOUNDARY_PROBE_DMAX_MULTIPLIER < 1
#error "BOUNDARY_PROBE_DMAX_MULTIPLIER must be positive"
#endif
#if BOUNDARY_PROBE_DMAX_PERCENT < 1
#error "BOUNDARY_PROBE_DMAX_PERCENT must be positive"
#endif
#if BOUNDARY_PROBE_CONFIRM_STEPS < 0
#error "BOUNDARY_PROBE_CONFIRM_STEPS must be non-negative"
#endif
#if BOUNDARY_CONVERGENCE_REACHABLE_ONLY != 0 && \
    BOUNDARY_CONVERGENCE_REACHABLE_ONLY != 1
#error "BOUNDARY_CONVERGENCE_REACHABLE_ONLY must be 0 or 1"
#endif
#if INTERVAL_MERGE_MAX_SPAN_PERCENT < 0 || \
    INTERVAL_MERGE_MAX_SPAN_PERCENT > 100
#error "INTERVAL_MERGE_MAX_SPAN_PERCENT must be in [0, 100]"
#endif
#if LOCAL_RECOVERY_MAX_GLOBAL_COST_PERCENT < 0 || \
    LOCAL_RECOVERY_MAX_GLOBAL_COST_PERCENT > 100
#error "LOCAL_RECOVERY_MAX_GLOBAL_COST_PERCENT must be in [0, 100]"
#endif

#ifndef SW_WARM_UP
#define SW_WARM_UP 30
#endif

#define CONVERGENT_PLAN_AUTO 0
#define CONVERGENT_PLAN_SPECULATIVE 1
#define CONVERGENT_PLAN_DIRECT 2

#ifndef CONVERGENT_PLAN
#define CONVERGENT_PLAN CONVERGENT_PLAN_AUTO
#endif

#if CONVERGENT_PLAN < CONVERGENT_PLAN_AUTO || CONVERGENT_PLAN > CONVERGENT_PLAN_DIRECT
#error "CONVERGENT_PLAN must be 0 (auto), 1 (speculative), or 2 (direct)"
#endif

#define CONVERGENT_DIRECT_AUTO_SELECTED \
    ((MAX_THREADS > 2) && \
     (obserRouteLEN >= (MAX_THREADS << 1)) && \
     (obserRouteLEN <= 64) && \
     ((MAX_THREADS >= 16) || (K_STATE >= 512)))

#if CONVERGENT_PLAN == CONVERGENT_PLAN_AUTO
#if CONVERGENT_DIRECT_AUTO_SELECTED
#define CONVERGENT_SELECTED_PLAN CONVERGENT_PLAN_DIRECT
#else
#define CONVERGENT_SELECTED_PLAN CONVERGENT_PLAN_SPECULATIVE
#endif
#else
#define CONVERGENT_SELECTED_PLAN CONVERGENT_PLAN
#endif

#if CONVERGENT_SELECTED_PLAN == CONVERGENT_PLAN_DIRECT && \
    !((MAX_THREADS > 2) && (obserRouteLEN >= (MAX_THREADS << 1)))
#error "Direct Convergent requires the unified N-divide boundary plan"
#endif

#ifndef MAX_THREADS
#error "MAX_THREADS must be defined before including flash_plus_config.h"
#endif
#ifndef obserRouteLEN
#error "obserRouteLEN must be defined before including flash_plus_config.h"
#endif

#ifndef EARLY_WORK_MIN_LEN
#define EARLY_WORK_MIN_LEN 60
#endif
#ifndef EARLY_CHECK_INTERVAL
#define EARLY_CHECK_INTERVAL 4
#endif
#ifndef EARLY_CHECK_START_GAP
#define EARLY_CHECK_START_GAP 12
#endif
#ifndef EARLY_MIN_SAVED_STEPS
#define EARLY_MIN_SAVED_STEPS 4
#endif
#ifndef RIGHT_FIRST_MIN_LEN
#define RIGHT_FIRST_MIN_LEN (EARLY_WORK_MIN_LEN * 4)
#endif
#ifndef BOUNDARY_CANCEL_CHECK_INTERVAL
#define BOUNDARY_CANCEL_CHECK_INTERVAL 8
#endif

#if EARLY_CHECK_INTERVAL < 1
#error "EARLY_CHECK_INTERVAL must be at least 1"
#endif
#if EARLY_CHECK_START_GAP < 1
#error "EARLY_CHECK_START_GAP must be at least 1"
#endif

#ifndef UNIFIED_STEAL_PROBE_INTERVAL
#define UNIFIED_STEAL_PROBE_INTERVAL 16
#endif
#ifndef UNIFIED_STEAL_SAMPLE_COUNT
#define UNIFIED_STEAL_SAMPLE_COUNT 4
#endif
#ifndef UNIFIED_FULL_STEAL_AFTER_IDLE_ROUNDS
#define UNIFIED_FULL_STEAL_AFTER_IDLE_ROUNDS 64
#endif
#ifndef UNIFIED_FULL_STEAL_INTERVAL
#define UNIFIED_FULL_STEAL_INTERVAL 32
#endif
#ifndef UNIFIED_IDLE_PAUSE_ROUNDS
#define UNIFIED_IDLE_PAUSE_ROUNDS 8192
#endif
#ifndef UNIFIED_IDLE_YIELD_ROUNDS
#define UNIFIED_IDLE_YIELD_ROUNDS 32768
#endif
#ifndef UNIFIED_BACKOFF_MAX_PAUSES
#define UNIFIED_BACKOFF_MAX_PAUSES 1
#endif
#ifndef UNIFIED_BACKOFF_ENABLE_SLEEP
#define UNIFIED_BACKOFF_ENABLE_SLEEP 0
#endif
#ifndef UNIFIED_BACKOFF_MIN_NS
#define UNIFIED_BACKOFF_MIN_NS 1000L
#endif
#ifndef UNIFIED_BACKOFF_MAX_NS
#define UNIFIED_BACKOFF_MAX_NS 50000L
#endif

#define CACHE_LINE_SIZE 64
#define CEIL_DIV(a, b) (((a) + (b) - 1) / (b))

#if MAX_THREADS > 1
typedef struct {
    alignas(CACHE_LINE_SIZE) atomic_int value;
    char padding[CACHE_LINE_SIZE - sizeof(atomic_int)];
} QueuedTaskCounter;
_Static_assert(sizeof(QueuedTaskCounter) == CACHE_LINE_SIZE,
               "queued task counter must occupy one cache line");

#define QUEUED_TASK_PUBLISH() \
    atomic_fetch_add_explicit(&queued_tasks.value, 1, memory_order_relaxed)
#define QUEUED_TASK_TAKE() \
    atomic_fetch_sub_explicit(&queued_tasks.value, 1, memory_order_relaxed)
#define QUEUED_TASKS_AVAILABLE() \
    (atomic_load_explicit(&queued_tasks.value, memory_order_relaxed) > 0)
#else
#define QUEUED_TASK_PUBLISH() ((void)0)
#define QUEUED_TASK_TAKE() ((void)0)
#define QUEUED_TASKS_AVAILABLE() 1
#endif

#define USE_UNIFIED_BOUNDARY_PLAN \
    ((MAX_THREADS > 2) && (obserRouteLEN >= (MAX_THREADS << 1)))

#define WS_MAX_SEGMENT_LEN \
    (CEIL_DIV((obserRouteLEN - 1), MAX_THREADS) + 1)

#define WS_EXPOSED_TASKS_FOR_LEN(m) \
    ((m) <= 3 ? 0 : \
     (m) <= 6 ? 1 : \
     (m) <= 12 ? 2 : \
     (m) <= 24 ? 3 : \
     (m) <= 48 ? 4 : \
     (m) <= 96 ? 5 : \
     (m) <= 192 ? 6 : \
     (m) <= 384 ? 7 : \
     (m) <= 768 ? 8 : \
     (m) <= 1536 ? 9 : \
     (m) <= 3072 ? 10 : \
     (m) <= 6144 ? 11 : \
     (m) <= 12288 ? 12 : \
     13)

#define MAX2(a, b) ((a) > (b) ? (a) : (b))
#define WS_REQUIRED_WHOLE \
    MAX2(1, WS_EXPOSED_TASKS_FOR_LEN(obserRouteLEN))
#define WS_REQUIRED_UNIFIED \
    MAX2(2, 1 + WS_EXPOSED_TASKS_FOR_LEN(WS_MAX_SEGMENT_LEN))
#define WS_REQUIRED_EFFECTIVE \
    (USE_UNIFIED_BOUNDARY_PLAN ? WS_REQUIRED_UNIFIED : WS_REQUIRED_WHOLE)

#define NEXT_POW2_SMALL(x) \
    ((x) <= 1 ? 1 : \
     (x) <= 2 ? 2 : \
     (x) <= 4 ? 4 : \
     (x) <= 8 ? 8 : \
     16)

#if obserRouteLEN > (1 << 14)
#error "obserRouteLEN exceeds the 14-bit work-task interval encoding limit (16384)."
#endif

#define WS_Q_SIZE NEXT_POW2_SMALL(WS_REQUIRED_EFFECTIVE)

#if (WS_Q_SIZE & (WS_Q_SIZE - 1)) != 0
#error "WS_Q_SIZE must be a power of two because WS_Q_MASK is used for indexing."
#endif

#define WS_Q_MASK (WS_Q_SIZE - 1)

#endif
