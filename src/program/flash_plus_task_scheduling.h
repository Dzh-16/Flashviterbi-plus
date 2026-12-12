#ifndef FLASHFINAL_FLASH_PLUS_TASK_SCHEDULING_H
#define FLASHFINAL_FLASH_PLUS_TASK_SCHEDULING_H

static inline void fill_work_task(UnifiedTask *task, int L, int R) {
    task->boundary_idx = -1;
    task->segment_idx = -1;
    task->root_segment_idx = -1;
    task->L = L;
    task->R = R;
    task->connectivity = INTERVAL_UNVERIFIED;
    task->flags = 0;
}

static inline int root_task_publish(int root_segment_idx) {
    if (root_segment_idx < 0) return 1;
    SegmentInfo *segment = &segments[root_segment_idx];
    return atomic_load_explicit(&segment->status, memory_order_acquire) !=
           SEGMENT_FAILED;
}

static void enqueue_root_work_task(
    int owner_id, int L, int R, IntervalConnectivity connectivity,
    int root_segment_idx, unsigned flags) {
    if (atomic_load_explicit(&stop_requested, memory_order_acquire)) return;
    if (!root_task_publish(root_segment_idx)) return;

    atomic_fetch_add_explicit(&outstanding_tasks, 1, memory_order_release);
    QUEUED_TASK_PUBLISH();
    if (task_queue_mode == TASK_QUEUE_RECOVERY) {
        EncodedTask task = encode_work_task(
            L, R, connectivity, root_segment_idx, flags);
        recovery_push_bottom(&recovery_deques[owner_id], task);
    } else {
        NormalEncodedTask task = normal_encode_work_task(
            L, R, connectivity, root_segment_idx);
        push_bottom(&deques[owner_id], task);
    }
}

static inline int segment_left(int segment_idx);
static inline int segment_right(int segment_idx);

static void enqueue_segment_task(int owner_id, int segment_idx) {
    if (atomic_load_explicit(&stop_requested, memory_order_acquire)) return;
    atomic_fetch_add_explicit(&outstanding_tasks, 1, memory_order_release);
    QUEUED_TASK_PUBLISH();
    push_bottom(&deques[owner_id], normal_encode_segment_task(segment_idx));
}

static int take_segment_task(int segment_idx, UnifiedTask *task) {
    if (segment_idx < 0 || segment_idx >= segment_count) {
        fprintf(stderr, "[Error] Invalid encoded segment index.\n");
        exit(1);
    }
    fill_work_task(task, segment_left(segment_idx), segment_right(segment_idx));
    task->segment_idx = segment_idx;
    task->root_segment_idx = segment_idx;
    int expected = SEGMENT_ENQUEUED;
    atomic_compare_exchange_strong_explicit(
        &segments[segment_idx].status, &expected, SEGMENT_RUNNING,
        memory_order_acq_rel, memory_order_acquire);
    return 1;
}

static int take_normal_work_task(
    NormalEncodedTask encoded_task, UnifiedTask *task) {
    if (encoded_task == NORMAL_EMPTY) return 0;
    QUEUED_TASK_TAKE();
    if ((uint64_t)encoded_task & NORMAL_SEGMENT_FLAG)
        return take_segment_task(
            (int)((uint64_t)encoded_task & NORMAL_INTERVAL_MASK), task);
    fill_work_task(task, normal_decode_L(encoded_task),
                   normal_decode_R(encoded_task));
    task->root_segment_idx = normal_decode_root_segment(encoded_task);
    task->connectivity = normal_decode_connectivity(encoded_task);
    return 1;
}

static int take_recovery_work_task(
    EncodedTask encoded_task, UnifiedTask *task) {
    if (encoded_task == ENCODED_EMPTY) return 0;
    QUEUED_TASK_TAKE();
    if (encoded_task & ENCODED_SEGMENT_FLAG)
        return take_segment_task(
            (int)(encoded_task & ENCODED_SEGMENT_INDEX_MASK), task);
    fill_work_task(task, decode_L(encoded_task), decode_R(encoded_task));
    task->root_segment_idx = decode_root_segment(encoded_task);
    task->connectivity = decode_connectivity(encoded_task);
    task->flags = decode_task_flags(encoded_task) &
        TASK_FLAG_RECOVERY_TASK;
    return 1;
}

static inline void unified_cpu_pause(void) {
#if defined(__x86_64__) || defined(__i386__)
    _mm_pause();
#else
    sched_yield();
#endif
}

static inline void unified_idle_backoff(int idle_rounds, long *backoff_ns) {
#if !UNIFIED_BACKOFF_ENABLE_SLEEP
    (void)backoff_ns;
#endif
    if (idle_rounds < UNIFIED_IDLE_PAUSE_ROUNDS) {
        int pause_iters = 1 + idle_rounds / UNIFIED_STEAL_PROBE_INTERVAL;
        if (pause_iters > UNIFIED_BACKOFF_MAX_PAUSES) pause_iters = UNIFIED_BACKOFF_MAX_PAUSES;
        for (int i = 0; i < pause_iters; ++i) unified_cpu_pause();
        return;
    }
    if (idle_rounds < UNIFIED_IDLE_YIELD_ROUNDS) {
        sched_yield();
        return;
    }

#if UNIFIED_BACKOFF_ENABLE_SLEEP
    struct timespec req = {0, *backoff_ns};
    nanosleep(&req, NULL);
    if (*backoff_ns < UNIFIED_BACKOFF_MAX_NS) {
        long next_ns = (*backoff_ns) << 1;
        *backoff_ns = next_ns > UNIFIED_BACKOFF_MAX_NS ? UNIFIED_BACKOFF_MAX_NS : next_ns;
    }
#else
    sched_yield();
#endif
}

static inline int deque_maybe_has_work(WSDeque *q) {
    int t = atomic_load_explicit(&q->top, memory_order_acquire);
    int b = atomic_load_explicit(&q->bottom, memory_order_acquire);
    return t < b;
}

static inline int deque_approx_len(WSDeque *q) {
    int t = atomic_load_explicit(&q->top, memory_order_acquire);
    int b = atomic_load_explicit(&q->bottom, memory_order_acquire);
    int len = b - t;
    return len > 0 ? len : 0;
}

static inline int recovery_deque_maybe_has_work(RecoveryWSDeque *q) {
    int t = atomic_load_explicit(&q->top, memory_order_acquire);
    int b = atomic_load_explicit(&q->bottom, memory_order_acquire);
    return t < b;
}

static inline int recovery_deque_approx_len(RecoveryWSDeque *q) {
    int t = atomic_load_explicit(&q->top, memory_order_acquire);
    int b = atomic_load_explicit(&q->bottom, memory_order_acquire);
    int len = b - t;
    return len > 0 ? len : 0;
}

static inline unsigned ws_xorshift32(unsigned *state) {
    unsigned x = *state;
    if (x == 0) x = 0x9e3779b9u;
    x ^= x << 13;
    x ^= x >> 17;
    x ^= x << 5;
    *state = x;
    return x;
}

#define DEFINE_QUEUE_TASK_GETTERS(prefix, encoded_type, queue_array,           \
                                  maybe_work, approx_len, pop_local,           \
                                  steal_remote, take_task)                     \
static int prefix##_try_steal_victim(                                        \
    int my_id, int victim, UnifiedTask *task) {                               \
    if (victim == my_id) return 0;                                             \
                                                        \
    if (!maybe_work(&(queue_array)[victim])) {                                 \
                                                        \
        return 0;                                                              \
    }                                                                          \
    encoded_type encoded_task = steal_remote(&(queue_array)[victim]);         \
    int taken = take_task(encoded_task, task);                                 \
                                                   \
    return taken;                                                              \
}                                                                             \
static int prefix##_try_steal_sampled(                                        \
    int my_id, unsigned *rng_state, UnifiedTask *task) {                       \
    if (MAX_THREADS <= 1) return 0;                                            \
    int sample_count = UNIFIED_STEAL_SAMPLE_COUNT;                             \
    if (sample_count > MAX_THREADS - 1) sample_count = MAX_THREADS - 1;        \
    int best_victim = -1;                                                      \
    int best_len = 0;                                                          \
    for (int i = 0; i < sample_count; ++i) {                                   \
        int victim = (int)(ws_xorshift32(rng_state) % (unsigned)MAX_THREADS);  \
        if (victim == my_id) victim = (victim + 1) % MAX_THREADS;              \
        int len = approx_len(&(queue_array)[victim]);                          \
        if (len > best_len) {                                                  \
            best_len = len;                                                    \
            best_victim = victim;                                              \
        }                                                                      \
    }                                                                          \
    return best_victim >= 0 && best_len > 0 &&                                 \
        prefix##_try_steal_victim(my_id, best_victim, task);                   \
}                                                                             \
static int prefix##_try_steal_all(int my_id, UnifiedTask *task) {              \
    for (int offset = 1; offset < MAX_THREADS; ++offset) {                     \
        int victim = (my_id + offset) % MAX_THREADS;                           \
        if (prefix##_try_steal_victim(my_id, victim, task)) return 1;          \
    }                                                                          \
    return 0;                                                                  \
}                                                                             \
static int prefix##_get_task(int my_id, UnifiedTask *task) {                   \
    int idle_rounds = 0;                                                       \
    long backoff_ns = UNIFIED_BACKOFF_MIN_NS;                                  \
    unsigned steal_rng =                                                       \
        0x9e3779b9u ^ (unsigned)(my_id + 1) * 0x85ebca6bu;                    \
    while (1) {                                                                \
        if (atomic_load_explicit(&stop_requested, memory_order_acquire))       \
            return 0;                                                          \
        if (QUEUED_TASKS_AVAILABLE()) {                                        \
            encoded_type encoded_task = pop_local(&(queue_array)[my_id]);      \
            if (take_task(encoded_task, task)) {                               \
                                                            \
                return 1;                                                      \
            }                                                                  \
            if (prefix##_try_steal_sampled(my_id, &steal_rng, task)) return 1; \
            if (idle_rounds >= UNIFIED_FULL_STEAL_AFTER_IDLE_ROUNDS &&         \
                (idle_rounds % UNIFIED_FULL_STEAL_INTERVAL) == 0 &&            \
                prefix##_try_steal_all(my_id, task))                           \
                return 1;                                                      \
        }                                                                      \
        if (atomic_load_explicit(&stop_requested, memory_order_acquire))       \
            return 0;                                                          \
        if (atomic_load_explicit(&outstanding_tasks, memory_order_acquire)     \
            == 0)                                                              \
            return 0;                                                          \
        ++idle_rounds;                                                         \
        unified_idle_backoff(idle_rounds, &backoff_ns);                        \
    }                                                                          \
}

DEFINE_QUEUE_TASK_GETTERS(normal, NormalEncodedTask, deques,
                          deque_maybe_has_work, deque_approx_len,
                          pop_bottom, steal, take_normal_work_task)
DEFINE_QUEUE_TASK_GETTERS(recovery, EncodedTask, recovery_deques,
                          recovery_deque_maybe_has_work,
                          recovery_deque_approx_len, recovery_pop_bottom,
                          recovery_steal, take_recovery_work_task)
#undef DEFINE_QUEUE_TASK_GETTERS

static void finish_task(void) {
    atomic_fetch_sub_explicit(&outstanding_tasks, 1, memory_order_release);
}

static void request_stop_for_redivide(void) {

    atomic_store_explicit(&stop_requested, 1, memory_order_release);
}

static void mark_root_segment_failed(
    int root_segment_idx, SegmentFailureKind kind, int L, int R) {
#if ENABLE_ADAPTIVE_RECOVERY
    if (root_segment_idx >= 0 &&
        (CONVERGENT_BOUNDED_LOCAL_RECOVERY ||
         kind == SEGMENT_FAILURE_ROOT_CONNECT)) {
        SegmentInfo *segment = &segments[root_segment_idx];
        int old = atomic_exchange_explicit(&segment->status, SEGMENT_FAILED,
                                           memory_order_acq_rel);
        if (old != SEGMENT_FAILED) {
            atomic_store_explicit(&segment->failure_kind, kind,
                                  memory_order_release);
            atomic_store_explicit(&segment->first_failed_L, L,
                                  memory_order_release);
            atomic_store_explicit(&segment->first_failed_R, R,
                                  memory_order_release);

        }
        return;
    }
#else
    (void)root_segment_idx;
    (void)kind;
    (void)L;
    (void)R;
#endif
    atomic_store_explicit(&full_fallback_requested, 1, memory_order_release);
    request_stop_for_redivide();
}

static int pool_failure_requested(void) {
    return atomic_load_explicit(&stop_requested, memory_order_acquire) ||
        atomic_load_explicit(&full_fallback_requested, memory_order_acquire);
}

static int boundary_ready_atomic(int idx) {
    return idx < 0 || (idx < boundary_count &&
        atomic_load_explicit(&boundaries[idx].status, memory_order_acquire) == BOUNDARY_READY);
}

static inline int segment_left_boundary_idx(int segment_idx) {
    return segment_idx - 1;
}

static inline int segment_right_boundary_idx(int segment_idx) {
    return segment_idx;
}

static inline int segment_left(int segment_idx) {
    return segment_idx == 0 ? 0 : boundaries[segment_idx - 1].target_idx + 1;
}

static inline int segment_right(int segment_idx) {
    return boundaries[segment_idx].target_idx;
}

static void maybe_enqueue_segment_atomic(int segment_idx, int owner_id) {
    if (segment_idx < 0 || segment_idx >= segment_count) return;
    SegmentInfo *seg = &segments[segment_idx];
    if (!boundary_ready_atomic(segment_left_boundary_idx(segment_idx))) return;
    if (!boundary_ready_atomic(segment_right_boundary_idx(segment_idx))) return;

    int expected = SEGMENT_INIT;
    if (!atomic_compare_exchange_strong_explicit(
        &seg->status, &expected, SEGMENT_ENQUEUED, memory_order_acq_rel, memory_order_acquire)) {
        return;
    }

    enqueue_segment_task(owner_id, segment_idx);
}

static void publish_boundary_result(int boundary_idx, int my_id) {
    atomic_store_explicit(&boundaries[boundary_idx].status, BOUNDARY_READY, memory_order_release);

    atomic_thread_fence(memory_order_seq_cst);
    maybe_enqueue_segment_atomic(boundary_idx, my_id);
    maybe_enqueue_segment_atomic(boundary_idx + 1, my_id);
}

static void publish_boundary_failure(int boundary_idx) {

    atomic_store_explicit(&boundaries[boundary_idx].status, BOUNDARY_FAILED, memory_order_release);
#if !ENABLE_ADAPTIVE_RECOVERY
    request_stop_for_redivide();
#endif
}

static inline int boundary_probe_distance(int boundary_idx) {
    int target = boundaries[boundary_idx].target_idx;
    int remaining = obserRouteLEN - 1 - target;
    if (remaining <= 0) return 0;
#if !CONVERGENT_BOUNDED_LOCAL_RECOVERY || !BOUNDARY_PROBE_BOUNDED
    return remaining;
#else

    int partitions = boundary_count > 0 ? boundary_count : MAX_THREADS;
    int partition_span =
        (obserRouteLEN + partitions - 1) / partitions;
    long long probe_distance =
        ((long long)BOUNDARY_PROBE_DMAX_PERCENT * partition_span + 99) / 100;
    if (probe_distance < BOUNDARY_PROBE_MIN)
        probe_distance = BOUNDARY_PROBE_MIN;
    return probe_distance < remaining ? (int)probe_distance : remaining;
#endif
}

#endif
