#ifndef FLASHFINAL_FLASH_PLUS_WORK_STEALING_DEQUE_H
#define FLASHFINAL_FLASH_PLUS_WORK_STEALING_DEQUE_H

static inline void push_bottom(WSDeque *q, NormalEncodedTask task) {
    int bottom = atomic_load_explicit(&q->bottom, memory_order_relaxed);
    int top = atomic_load_explicit(&q->top, memory_order_acquire);
    if (bottom - top >= NORMAL_WS_Q_SIZE) {
        fprintf(stderr, "[Error] Local work-stealing deque overflow.\n");
        exit(1);
    }
    atomic_store_explicit(&q->tasks[bottom & NORMAL_WS_Q_MASK], task,
                          memory_order_relaxed);
    atomic_store_explicit(&q->bottom, bottom + 1, memory_order_release);

}

static inline NormalEncodedTask pop_bottom(WSDeque *q) {
    int bottom = atomic_load_explicit(&q->bottom, memory_order_relaxed) - 1;
    atomic_store_explicit(&q->bottom, bottom, memory_order_relaxed);
    atomic_thread_fence(memory_order_seq_cst);
    int top = atomic_load_explicit(&q->top, memory_order_relaxed);

    if (top <= bottom) {
        NormalEncodedTask task = atomic_load_explicit(
            &q->tasks[bottom & NORMAL_WS_Q_MASK], memory_order_relaxed);
        if (top == bottom) {
            if (!atomic_compare_exchange_strong_explicit(
                    &q->top, &top, top + 1, memory_order_seq_cst,
                    memory_order_relaxed))
                task = NORMAL_EMPTY;
            atomic_store_explicit(&q->bottom, bottom + 1,
                                  memory_order_relaxed);
        }
        return task;
    }

    atomic_store_explicit(&q->bottom, bottom + 1, memory_order_relaxed);
    return NORMAL_EMPTY;
}

static inline NormalEncodedTask steal(WSDeque *q) {
    int top = atomic_load_explicit(&q->top, memory_order_acquire);
    atomic_thread_fence(memory_order_seq_cst);
    int bottom = atomic_load_explicit(&q->bottom, memory_order_acquire);
    if (top < bottom) {
        NormalEncodedTask task = atomic_load_explicit(
            &q->tasks[top & NORMAL_WS_Q_MASK], memory_order_relaxed);
        if (atomic_compare_exchange_strong_explicit(
                &q->top, &top, top + 1, memory_order_seq_cst,
                memory_order_relaxed))
            return task;
    }
    return NORMAL_EMPTY;
}

static inline void recovery_push_bottom(RecoveryWSDeque *q,
                                        EncodedTask task) {
    int bottom = atomic_load_explicit(&q->bottom, memory_order_relaxed);
    int top = atomic_load_explicit(&q->top, memory_order_acquire);
    if (bottom - top >= RECOVERY_WS_Q_SIZE) {
        fprintf(stderr, "[Error] Recovery work-stealing deque overflow.\n");
        exit(1);
    }
    atomic_store_explicit(&q->tasks[bottom & RECOVERY_WS_Q_MASK], task,
                          memory_order_relaxed);
    atomic_store_explicit(&q->bottom, bottom + 1, memory_order_release);

}

static inline EncodedTask recovery_pop_bottom(RecoveryWSDeque *q) {
    int bottom = atomic_load_explicit(&q->bottom, memory_order_relaxed) - 1;
    atomic_store_explicit(&q->bottom, bottom, memory_order_relaxed);
    atomic_thread_fence(memory_order_seq_cst);
    int top = atomic_load_explicit(&q->top, memory_order_relaxed);

    if (top <= bottom) {
        EncodedTask task = atomic_load_explicit(
            &q->tasks[bottom & RECOVERY_WS_Q_MASK], memory_order_relaxed);
        if (top == bottom) {
            if (!atomic_compare_exchange_strong_explicit(
                    &q->top, &top, top + 1, memory_order_seq_cst,
                    memory_order_relaxed))
                task = ENCODED_EMPTY;
            atomic_store_explicit(&q->bottom, bottom + 1,
                                  memory_order_relaxed);
        }
        return task;
    }

    atomic_store_explicit(&q->bottom, bottom + 1, memory_order_relaxed);
    return ENCODED_EMPTY;
}

static inline EncodedTask recovery_steal(RecoveryWSDeque *q) {
    int top = atomic_load_explicit(&q->top, memory_order_acquire);
    atomic_thread_fence(memory_order_seq_cst);
    int bottom = atomic_load_explicit(&q->bottom, memory_order_acquire);
    if (top < bottom) {
        EncodedTask task = atomic_load_explicit(
            &q->tasks[top & RECOVERY_WS_Q_MASK], memory_order_relaxed);
        if (atomic_compare_exchange_strong_explicit(
                &q->top, &top, top + 1, memory_order_seq_cst,
                memory_order_relaxed))
            return task;
    }
    return ENCODED_EMPTY;
}

#endif
