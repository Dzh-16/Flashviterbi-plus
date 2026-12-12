#ifndef FLASHFINAL_FLASH_PLUS_RUNTIME_STATE_H
#define FLASHFINAL_FLASH_PLUS_RUNTIME_STATE_H

typedef struct {
    pthread_t thread;
    int thread_id;
} WorkerContext;

typedef enum {
    BOUNDARY_INIT = 0,
    BOUNDARY_READY = 1,
    BOUNDARY_FAILED = 2,
    BOUNDARY_REMOVED = 3
} BoundaryStatus;

typedef enum {
    SEGMENT_INIT = 0,
    SEGMENT_ENQUEUED = 1,
    SEGMENT_RUNNING = 2,
    SEGMENT_PROVISIONAL = 3,
    SEGMENT_DONE = 4,
    SEGMENT_FAILED = 5,
    SEGMENT_RECOVERING = 6
} SegmentStatus;

typedef enum {
    SEGMENT_FAILURE_NONE = 0,
    SEGMENT_FAILURE_ROOT_CONNECT = 1,
    SEGMENT_FAILURE_DEEP_CONNECT = 2,
    SEGMENT_FAILURE_INVALID_LEFT = 3,
    SEGMENT_FAILURE_INVALID_RIGHT = 4
} SegmentFailureKind;

typedef enum {
    RECOVERY_DECISION_NONE = 0,
    RECOVERY_DECISION_RESERVED_REPLAY = 1,
    RECOVERY_DECISION_INTERVAL_MERGE = 2,
    RECOVERY_DECISION_GLOBAL_NO_ANCHOR = 3,
    RECOVERY_DECISION_GLOBAL_COST = 4,
    RECOVERY_DECISION_GLOBAL_UNATTRIBUTED = 5,
    RECOVERY_DECISION_GLOBAL_LOCAL_RETRY_FAILED = 6,
    RECOVERY_DECISION_RESERVED_MIXED_LOCAL = 7
} RecoveryDecision;

typedef enum {
    INTERVAL_UNVERIFIED = 0,
    INTERVAL_CONNECTED = 1
} IntervalConnectivity;

typedef enum {
    WORK_CONNECT_FAILED = 0,
    WORK_CONNECT_FULL_OK = 1,
    WORK_CONNECT_EARLY_OK = 2
} WorkConnectStatus;

typedef enum {
    STARTUP_NONE = 0,
    STARTUP_BOUNDARIES = 1,
    STARTUP_WHOLE_RANGE = 2,
    STARTUP_SEGMENTS = 3
} StartupMode;

typedef enum {
    TASK_QUEUE_NORMAL = 0,
    TASK_QUEUE_RECOVERY = 1
} TaskQueueMode;

typedef struct {
    int boundary_idx;
    int segment_idx;
    int root_segment_idx;
    int L;
    int R;
    IntervalConnectivity connectivity;
    unsigned flags;
} UnifiedTask;

typedef struct {
    int target_idx;
    atomic_int status;
} BoundaryInfo;

typedef struct {
    atomic_int status;
    atomic_int failure_kind;
    atomic_int first_failed_L;
    atomic_int first_failed_R;
} SegmentInfo;

#define CONNECT_OK 1
#define CONNECT_FAILED 0

VIT *vit;
WSDequeStorage deque_storage;
#define deques (deque_storage.normal)
#define recovery_deques (deque_storage.recovery)
WorkerContext workers[MAX_THREADS];

#if ENABLE_PERSISTENT_THREAD_POOL && MAX_THREADS > 1 && \
    CONVERGENT_SELECTED_PLAN == CONVERGENT_PLAN_SPECULATIVE
static pthread_mutex_t worker_pool_mutex = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t worker_pool_start = PTHREAD_COND_INITIALIZER;
static pthread_cond_t worker_pool_done = PTHREAD_COND_INITIALIZER;
static int worker_pool_generation;
static int worker_pool_completed;
static int worker_pool_shutdown;
static int worker_pool_initialized;
#endif

atomic_int outstanding_tasks;
#if MAX_THREADS > 1
QueuedTaskCounter queued_tasks;
#endif
atomic_int full_fallback_requested;
atomic_int stop_requested;
static int startup_mode = STARTUP_NONE;
static int task_queue_mode = TASK_QUEUE_NORMAL;
static int run_recovery_decision = RECOVERY_DECISION_NONE;

BoundaryInfo boundaries[MAX_THREADS];
SegmentInfo segments[MAX_THREADS];
int boundary_count = 0;
int segment_count = 0;

typedef uint64_t EncodedTask;

#define NORMAL_INTERVAL_MASK \
    ((uint64_t)((1ULL << NORMAL_INTERVAL_BITS) - 1ULL))
#define NORMAL_ROOT_MASK ((uint64_t)((1ULL << NORMAL_ROOT_BITS) - 1ULL))
#define NORMAL_ROOT_SHIFT (2 * NORMAL_INTERVAL_BITS)
#define NORMAL_CONNECTED_SHIFT (NORMAL_ROOT_SHIFT + NORMAL_ROOT_BITS)
#define NORMAL_SEGMENT_SHIFT (NORMAL_CONNECTED_SHIFT + 1)
#define NORMAL_CONNECTED_FLAG ((uint64_t)1ULL << NORMAL_CONNECTED_SHIFT)
#define NORMAL_SEGMENT_FLAG ((uint64_t)1ULL << NORMAL_SEGMENT_SHIFT)
#define NORMAL_EMPTY ((NormalEncodedTask)~(NormalEncodedTask)0)

_Static_assert(NORMAL_TASK_BITS_REQUIRED <= 64,
               "Normal task payload exceeds 64 bits");

static inline NormalEncodedTask normal_encode_work_task(
    int L, int R, IntervalConnectivity connectivity, int root_segment_idx) {

    uint64_t root = root_segment_idx < 0
        ? 0 : (uint64_t)root_segment_idx + 1;
    uint64_t encoded = ((uint64_t)R & NORMAL_INTERVAL_MASK) |
        (((uint64_t)L & NORMAL_INTERVAL_MASK) << NORMAL_INTERVAL_BITS) |
        ((root & NORMAL_ROOT_MASK) << NORMAL_ROOT_SHIFT);
    if (connectivity == INTERVAL_CONNECTED) encoded |= NORMAL_CONNECTED_FLAG;
    return (NormalEncodedTask)encoded;
}

static inline NormalEncodedTask normal_encode_segment_task(int segment_idx) {
    return (NormalEncodedTask)(NORMAL_SEGMENT_FLAG |
                               ((uint64_t)segment_idx & NORMAL_INTERVAL_MASK));
}

static inline int normal_decode_L(NormalEncodedTask task) {
    return (int)(((uint64_t)task >> NORMAL_INTERVAL_BITS) &
                 NORMAL_INTERVAL_MASK);
}

static inline int normal_decode_R(NormalEncodedTask task) {
    return (int)((uint64_t)task & NORMAL_INTERVAL_MASK);
}

static inline int normal_decode_root_segment(NormalEncodedTask task) {
    int root = (int)(((uint64_t)task >> NORMAL_ROOT_SHIFT) & NORMAL_ROOT_MASK);
    return root - 1;
}

static inline IntervalConnectivity normal_decode_connectivity(
    NormalEncodedTask task) {
    return ((uint64_t)task & NORMAL_CONNECTED_FLAG)
        ? INTERVAL_CONNECTED : INTERVAL_UNVERIFIED;
}

#define TASK_FLAG_RECOVERY_TASK    (1u << 1)
#define ENCODED_CONNECTED_FLAG     (1u << 2)
#define ENCODED_INTERVAL_MASK      ((1ULL << 14) - 1)
#define ENCODED_ROOT_MASK          ((1ULL << 16) - 1)
#define ENCODED_TASK_FLAGS_MASK    ((1ULL << 3) - 1)
#define ENCODED_ROOT_SHIFT         28
#define ENCODED_TASK_FLAGS_SHIFT   44
#define ENCODED_SEGMENT_FLAG       (1ULL << 48)
#define ENCODED_SEGMENT_INDEX_MASK ((1ULL << 16) - 1)
#define ENCODED_EMPTY              UINT64_MAX

_Static_assert(obserRouteLEN <= (1 << 14),
               "Encoded task interval requires obserRouteLEN <= 16384");
_Static_assert(MAX_THREADS < (1 << 16),
               "Encoded root segment index overflow");

static inline EncodedTask encode_work_task(
    int L, int R, IntervalConnectivity connectivity,
    int root_segment_idx, unsigned task_flags) {
    uint64_t encoded_root = root_segment_idx < 0
        ? 0 : (uint64_t)root_segment_idx + 1;
    unsigned encoded_flags = task_flags &
        TASK_FLAG_RECOVERY_TASK;
    if (connectivity == INTERVAL_CONNECTED)
        encoded_flags |= ENCODED_CONNECTED_FLAG;
    return ((uint64_t)R & ENCODED_INTERVAL_MASK) |
        (((uint64_t)L & ENCODED_INTERVAL_MASK) << 14) |
        ((encoded_root & ENCODED_ROOT_MASK) << ENCODED_ROOT_SHIFT) |
        (((uint64_t)encoded_flags & ENCODED_TASK_FLAGS_MASK)
         << ENCODED_TASK_FLAGS_SHIFT);
}

static inline int decode_L(EncodedTask task) {
    return (int)((task >> 14) & ENCODED_INTERVAL_MASK);
}
static inline int decode_R(EncodedTask task) {
    return (int)(task & ENCODED_INTERVAL_MASK);
}
static inline int decode_root_segment(EncodedTask task) {
    int encoded = (int)((task >> ENCODED_ROOT_SHIFT) & ENCODED_ROOT_MASK);
    return encoded - 1;
}
static inline unsigned decode_task_flags(EncodedTask task) {
    return (unsigned)((task >> ENCODED_TASK_FLAGS_SHIFT) &
                      ENCODED_TASK_FLAGS_MASK);
}
static inline IntervalConnectivity decode_connectivity(EncodedTask task) {
    unsigned flags = decode_task_flags(task);
    return (flags & ENCODED_CONNECTED_FLAG)
        ? INTERVAL_CONNECTED : INTERVAL_UNVERIFIED;
}

#endif
