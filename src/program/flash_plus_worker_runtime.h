#ifndef FLASHFINAL_FLASH_PLUS_WORKER_RUNTIME_H
#define FLASHFINAL_FLASH_PLUS_WORKER_RUNTIME_H

#ifndef CONVERGENT_WORKSPACE_PARAMETERS
#error "Define CONVERGENT_WORKSPACE_PARAMETERS before including this header"
#endif
#ifndef CONVERGENT_WORKSPACE_ARGUMENTS
#error "Define CONVERGENT_WORKSPACE_ARGUMENTS before including this header"
#endif
#ifndef CONVERGENT_WORKSPACE_DECLARATION
#error "Define CONVERGENT_WORKSPACE_DECLARATION before including this header"
#endif

static void run_worker_epoch(WorkerContext *ctx,
                             CONVERGENT_WORKSPACE_PARAMETERS) {
    int my_id = ctx->thread_id;
    UnifiedTask task;

    run_startup_tasks_for_worker(my_id, CONVERGENT_WORKSPACE_ARGUMENTS);
    if (task_queue_mode == TASK_QUEUE_RECOVERY) {
        while (recovery_get_task(my_id, &task)) {
            run_work_task(&task, my_id, CONVERGENT_WORKSPACE_ARGUMENTS);
            finish_task();
        }
    } else {
        while (normal_get_task(my_id, &task)) {
            run_work_task(&task, my_id, CONVERGENT_WORKSPACE_ARGUMENTS);
            finish_task();
        }
    }
}

static void *worker(void *arg) {
    WorkerContext *ctx = (WorkerContext *)arg;
    CONVERGENT_WORKSPACE_DECLARATION;
    run_worker_epoch(ctx, CONVERGENT_WORKSPACE_ARGUMENTS);
    return NULL;
}

#if ENABLE_PERSISTENT_THREAD_POOL && MAX_THREADS > 1 && \
    CONVERGENT_SELECTED_PLAN == CONVERGENT_PLAN_SPECULATIVE
static void *persistent_worker(void *arg) {
    WorkerContext *ctx = (WorkerContext *)arg;
    CONVERGENT_WORKSPACE_DECLARATION;
    int observed_generation = 0;

    pthread_mutex_lock(&worker_pool_mutex);
    for (;;) {
        while (!worker_pool_shutdown &&
               worker_pool_generation == observed_generation)
            pthread_cond_wait(&worker_pool_start, &worker_pool_mutex);
        if (worker_pool_shutdown) {
            pthread_mutex_unlock(&worker_pool_mutex);
            return NULL;
        }
        observed_generation = worker_pool_generation;
        pthread_mutex_unlock(&worker_pool_mutex);

        run_worker_epoch(ctx, CONVERGENT_WORKSPACE_ARGUMENTS);

        pthread_mutex_lock(&worker_pool_mutex);
        if (++worker_pool_completed == MAX_THREADS - 1)
            pthread_cond_signal(&worker_pool_done);
    }
}

static void initialize_worker_pool(void) {
    if (worker_pool_initialized) return;
    worker_pool_generation = 0;
    worker_pool_completed = 0;
    worker_pool_shutdown = 0;
    for (int i = 1; i < MAX_THREADS; ++i) {
        int error = pthread_create(&workers[i].thread, NULL,
                                   persistent_worker, &workers[i]);
        if (error != 0) {
            fprintf(stderr,
                    "[Error] Failed to create persistent worker %d: %s\n",
                    i, strerror(error));
            exit(1);
        }
    }
    worker_pool_initialized = 1;
}

static void shutdown_worker_pool(void) {
    if (!worker_pool_initialized) return;
    pthread_mutex_lock(&worker_pool_mutex);
    worker_pool_shutdown = 1;
    pthread_cond_broadcast(&worker_pool_start);
    pthread_mutex_unlock(&worker_pool_mutex);
    for (int i = 1; i < MAX_THREADS; ++i)
        pthread_join(workers[i].thread, NULL);
    worker_pool_initialized = 0;
}
#else
static inline void shutdown_worker_pool(void) {}
#endif

static void init_boundaries_and_segments(int *midpoint, int count) {
    boundary_count = count;
    segment_count = count;
    for (int i = 0; i < boundary_count; ++i) {
        boundaries[i].target_idx = midpoint[i];
        atomic_store_explicit(&boundaries[i].status, BOUNDARY_INIT,
                              memory_order_relaxed);
    }
    for (int i = 0; i < segment_count; ++i) {
        atomic_store_explicit(&segments[i].status, SEGMENT_INIT,
                              memory_order_relaxed);
        atomic_store_explicit(&segments[i].failure_kind,
                              SEGMENT_FAILURE_NONE, memory_order_relaxed);
        atomic_store_explicit(&segments[i].first_failed_L, -1,
                              memory_order_relaxed);
        atomic_store_explicit(&segments[i].first_failed_R, -1,
                              memory_order_relaxed);
    }
}

static void reset_deques(void) {
    if (task_queue_mode == TASK_QUEUE_RECOVERY) {
        for (int i = 0; i < MAX_THREADS; ++i) {
            atomic_init(&recovery_deques[i].top, 0);
            atomic_init(&recovery_deques[i].bottom, 0);
        }
    } else {
        for (int i = 0; i < MAX_THREADS; ++i) {
            atomic_init(&deques[i].top, 0);
            atomic_init(&deques[i].bottom, 0);
        }
    }
}

static void reset_task_runtime(void) {
    atomic_store_explicit(&outstanding_tasks, 0, memory_order_relaxed);
#if MAX_THREADS > 1
    atomic_store_explicit(&queued_tasks.value, 0, memory_order_relaxed);
#endif
    atomic_store_explicit(&full_fallback_requested, 0, memory_order_relaxed);
    atomic_store_explicit(&stop_requested, 0, memory_order_relaxed);
    startup_mode = STARTUP_NONE;
    reset_deques();
}

static void start_and_join_workers(void) {
#if ENABLE_PERSISTENT_THREAD_POOL && MAX_THREADS > 1 && \
    CONVERGENT_SELECTED_PLAN == CONVERGENT_PLAN_SPECULATIVE
    initialize_worker_pool();
    pthread_mutex_lock(&worker_pool_mutex);
    worker_pool_completed = 0;
    ++worker_pool_generation;
    pthread_cond_broadcast(&worker_pool_start);
    pthread_mutex_unlock(&worker_pool_mutex);

    worker(&workers[0]);

    pthread_mutex_lock(&worker_pool_mutex);
    while (worker_pool_completed != MAX_THREADS - 1)
        pthread_cond_wait(&worker_pool_done, &worker_pool_mutex);
    pthread_mutex_unlock(&worker_pool_mutex);
#else
#if MAX_THREADS > 1
    for (int i = 1; i < MAX_THREADS; ++i)
        pthread_create(&workers[i].thread, NULL, worker, &workers[i]);
#endif
    worker(&workers[0]);
#if MAX_THREADS > 1
    for (int i = 1; i < MAX_THREADS; ++i)
        pthread_join(workers[i].thread, NULL);
#endif
#endif
}

static void finalize_completed_root_segments(void) {
    if (atomic_load_explicit(&stop_requested, memory_order_acquire) ||
        atomic_load_explicit(&full_fallback_requested, memory_order_acquire))
        return;
    for (int i = 0; i < segment_count; ++i) {
        int status = atomic_load_explicit(&segments[i].status,
                                          memory_order_acquire);
        if (status == SEGMENT_RUNNING || status == SEGMENT_PROVISIONAL)
            atomic_store_explicit(&segments[i].status, SEGMENT_DONE,
                                  memory_order_release);
    }
}

static int has_boundary_or_segment_failure(void) {
    if (pool_failure_requested()) return 1;
    for (int i = 0; i < boundary_count; ++i) {
        int status = atomic_load_explicit(&boundaries[i].status,
                                          memory_order_acquire);
        if (status != BOUNDARY_READY && status != BOUNDARY_REMOVED)
            return 1;
    }
    for (int i = 0; i < segment_count; ++i) {

        if (atomic_load_explicit(&segments[i].status,
                                 memory_order_acquire) != SEGMENT_DONE)
            return 1;
    }
    return 0;
}

#undef CONVERGENT_WORKSPACE_PARAMETERS
#undef CONVERGENT_WORKSPACE_ARGUMENTS
#undef CONVERGENT_WORKSPACE_DECLARATION

#endif
