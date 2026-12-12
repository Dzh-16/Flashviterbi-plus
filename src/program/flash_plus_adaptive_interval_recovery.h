#ifndef FLASHFINAL_FLASH_PLUS_ADAPTIVE_INTERVAL_RECOVERY_H
#define FLASHFINAL_FLASH_PLUS_ADAPTIVE_INTERVAL_RECOVERY_H

typedef struct {
    int L;
    int R;
    int first_removed_boundary;
    int last_removed_boundary;
    int right_boundary;
} RecoveryRegion;

typedef struct {
    int region_count;
    RecoveryRegion regions[MAX_THREADS];
    int merge_total_span;
    int merge_max_span;
    RecoveryDecision decision;
    int rejected_by_cost;
    int rejected_by_anchor;
} RecoveryPlan;

static int adjacent_separator_for_segment(int segment_idx) {
    return segment_idx + 1 < boundary_count ? segment_idx : segment_idx - 1;
}

static int build_bounded_recovery_plan(RecoveryPlan *plan) {
    unsigned char remove[MAX_THREADS] = {0};

    memset(plan, 0, sizeof(*plan));
    plan->decision = RECOVERY_DECISION_NONE;
    if (pool_failure_requested()) return CONNECT_FAILED;

    for (int i = 0; i < boundary_count; ++i) {
        if (atomic_load_explicit(&boundaries[i].status,
                                 memory_order_acquire) != BOUNDARY_FAILED)
            continue;
        if (i + 1 == boundary_count) {
            plan->rejected_by_anchor = 1;
            return CONNECT_FAILED;
        }
        remove[i] = 1;
    }

    for (int i = 0; i < segment_count; ++i) {
        if (atomic_load_explicit(&segments[i].status,
                                 memory_order_acquire) != SEGMENT_FAILED)
            continue;

        int separator = adjacent_separator_for_segment(i);
        if (separator < 0 || separator >= boundary_count) {
            plan->rejected_by_anchor = 1;
            return CONNECT_FAILED;
        }
        remove[separator] = 1;
    }

    for (int first = 0; first < boundary_count;) {
        if (!remove[first]) {
            ++first;
            continue;
        }
        int last = first;
        while (last + 1 < boundary_count && remove[last + 1]) ++last;
        int right_boundary = last + 1;
        if (right_boundary >= boundary_count ||
            !boundary_ready_atomic(right_boundary) ||
            !boundary_ready_atomic(first - 1)) {
            plan->rejected_by_anchor = 1;
            return CONNECT_FAILED;
        }

        RecoveryRegion *region = &plan->regions[plan->region_count++];
        region->L = first == 0 ? 0 : boundaries[first - 1].target_idx + 1;
        region->R = boundaries[right_boundary].target_idx;
        region->first_removed_boundary = first;
        region->last_removed_boundary = last;
        region->right_boundary = right_boundary;
        int span = region->R - region->L + 1;
        plan->merge_total_span += span;
        if (span > plan->merge_max_span) plan->merge_max_span = span;
        first = right_boundary + 1;
    }

    if (CONVERGENT_BOUNDED_LOCAL_RECOVERY) {
        long long local_span = plan->merge_total_span;
        long long soft_budget =
            (long long)obserRouteLEN * INTERVAL_MERGE_MAX_SPAN_PERCENT;

        long long global_span = 2LL * obserRouteLEN;
        int merge_disabled =
            INTERVAL_MERGE_MAX_SPAN_PERCENT == 0 &&
            plan->merge_total_span > 0;
        int above_soft_limit =
            (long long)plan->merge_total_span * 100 > soft_budget;
        int cheaper_than_global =
            LOCAL_RECOVERY_MAX_GLOBAL_COST_PERCENT > 0 &&
            local_span * 100 <
                global_span * LOCAL_RECOVERY_MAX_GLOBAL_COST_PERCENT;
        if (merge_disabled ||
            (above_soft_limit && !cheaper_than_global)) {
            plan->rejected_by_cost = 1;
            return CONNECT_FAILED;
        }
    }

    if (plan->region_count > 0)
        plan->decision = RECOVERY_DECISION_INTERVAL_MERGE;
    return CONNECT_OK;
}

static void apply_recovery_decision(const RecoveryPlan *plan) {
    run_recovery_decision = plan->decision;
}

static int commit_and_run_bounded_recovery_plan(const RecoveryPlan *plan) {
    if (plan->region_count == 0)
        return CONNECT_OK;

    task_queue_mode = TASK_QUEUE_RECOVERY;
    reset_task_runtime();

    for (int r = 0; r < plan->region_count; ++r) {
        const RecoveryRegion *region = &plan->regions[r];
        for (int i = region->first_removed_boundary;
             i <= region->last_removed_boundary; ++i)
            atomic_store_explicit(&boundaries[i].status, BOUNDARY_REMOVED,
                                  memory_order_release);
        for (int i = region->first_removed_boundary;
             i <= region->right_boundary; ++i) {
            atomic_store_explicit(&segments[i].failure_kind,
                                  SEGMENT_FAILURE_NONE,
                                  memory_order_relaxed);
            atomic_store_explicit(&segments[i].first_failed_L, -1,
                                  memory_order_relaxed);
            atomic_store_explicit(&segments[i].first_failed_R, -1,
                                  memory_order_relaxed);
            atomic_store_explicit(&segments[i].status, SEGMENT_RECOVERING,
                                  memory_order_release);
        }
        enqueue_root_work_task(r % MAX_THREADS,
                               region->L, region->R, INTERVAL_UNVERIFIED, -1,
                               TASK_FLAG_RECOVERY_TASK);
    }

    apply_recovery_decision(plan);
    startup_mode = STARTUP_NONE;
    start_and_join_workers();
    finalize_completed_root_segments();

    if (pool_failure_requested()) {
        return CONNECT_FAILED;
    }

    for (int r = 0; r < plan->region_count; ++r) {
        const RecoveryRegion *region = &plan->regions[r];
        for (int i = region->first_removed_boundary;
             i <= region->right_boundary; ++i)
            atomic_store_explicit(&segments[i].status, SEGMENT_DONE,
                                  memory_order_release);
    }
    return CONNECT_OK;
}

static int run_bounded_local_recovery(void) {
    for (int epoch = 0; epoch < 2; ++epoch) {
        if (!has_boundary_or_segment_failure()) return CONNECT_OK;

        RecoveryPlan plan;
        int valid = build_bounded_recovery_plan(&plan);
        if (valid != CONNECT_OK || plan.decision == RECOVERY_DECISION_NONE) {
            return CONNECT_FAILED;
        }
        if (commit_and_run_bounded_recovery_plan(&plan) != CONNECT_OK)
            return CONNECT_FAILED;
    }
    return has_boundary_or_segment_failure() ? CONNECT_FAILED : CONNECT_OK;
}

#endif
