#ifndef FLASHFINAL_FLASH_CGPI_INTERVAL_RECOVERY_H
#define FLASHFINAL_FLASH_CGPI_INTERVAL_RECOVERY_H

typedef struct {
    unsigned char remove_boundary[MAX_THREADS];
    int region_count;
    int merge_span;
    int merge_max_span;
    A2RecoveryRegion regions[MAX_THREADS];
} A2SegmentRecoveryPlan;

static int a2_boundary_ready(int idx)
{
    return idx < 0 || (idx < ablation_boundary_count &&
        ablation_boundaries[idx].status == A2_BOUNDARY_READY);
}

static int a2_adjacent_separator(int segment_idx)
{
    return segment_idx + 1 < ablation_boundary_count
        ? segment_idx : segment_idx - 1;
}

static int build_a2_segment_recovery_plan(A2SegmentRecoveryPlan *plan)
{
    memset(plan, 0, sizeof(*plan));
    for(int i = 0; i < ablation_segment_count; ++i) {
        if(ablation_segments[i].status != A2_SEGMENT_FAILED) continue;
        int separator = a2_adjacent_separator(i);
        if(separator < 0 || separator >= ablation_boundary_count - 1) {
            ablation_recovery_mode = ABLATION_RECOVERY_GLOBAL_NO_ANCHOR;
            return 0;
        }
        plan->remove_boundary[separator] = 1;
    }

    for(int first = 0; first < ablation_boundary_count - 1;) {
        if(!plan->remove_boundary[first]) {
            ++first;
            continue;
        }
        int last = first;
        while(last + 1 < ablation_boundary_count - 1 &&
              plan->remove_boundary[last + 1]) ++last;
        int right_anchor = last + 1;
        if(!a2_boundary_ready(first - 1) ||
           !a2_boundary_ready(right_anchor)) {
            ablation_recovery_mode = ABLATION_RECOVERY_GLOBAL_NO_ANCHOR;
            return 0;
        }
        A2RecoveryRegion *region = &plan->regions[plan->region_count++];
        region->first_failed = first;
        region->last_failed = last;
        region->right_anchor = right_anchor;
        region->L = first == 0 ? 0
            : ablation_boundaries[first - 1].target + 1;
        region->R = ablation_boundaries[right_anchor].target;
        int span = region->R - region->L + 1;
        plan->merge_span += span;
        if(span > plan->merge_max_span) plan->merge_max_span = span;
        first = right_anchor + 1;
    }

    long long local_span = plan->merge_span;
    int merge_disabled = INTERVAL_MERGE_MAX_SPAN_PERCENT == 0 &&
                         plan->merge_span > 0;
    int above_soft_limit = (long long)plan->merge_span * 100 >
        (long long)obserRouteLEN * INTERVAL_MERGE_MAX_SPAN_PERCENT;
    int cheaper_than_global = LOCAL_RECOVERY_MAX_GLOBAL_COST_PERCENT > 0 &&
        local_span * 100 <
            2LL * obserRouteLEN * LOCAL_RECOVERY_MAX_GLOBAL_COST_PERCENT;
    if(merge_disabled || (above_soft_limit && !cheaper_than_global)) {
        ablation_recovery_mode = ABLATION_RECOVERY_GLOBAL_COST;
        return 0;
    }
    return plan->region_count > 0;
}

static int execute_a2_segment_recovery_plan(
    const A2SegmentRecoveryPlan *plan)
{
    for(int r = 0; r < plan->region_count; ++r) {
        const A2RecoveryRegion *region = &plan->regions[r];
        for(int i = region->first_failed; i <= region->last_failed; ++i)
            ablation_boundaries[i].status = A2_BOUNDARY_REMOVED;
        if(!a2_recompute_segment(region->L, region->R)) {
            ablation_recovery_mode =
                ABLATION_RECOVERY_GLOBAL_LOCAL_RETRY_FAILED;
            return 0;
        }

        for(int i = region->first_failed;
            i <= region->right_anchor && i < ablation_segment_count; ++i)
            ablation_segments[i].status = A2_SEGMENT_DONE;
    }

    ablation_recovery_mode = ABLATION_RECOVERY_INTERVAL_MERGE;
    return 1;
}

static int recover_failed_segments(void)
{
    for(int epoch = 0; epoch < 2; ++epoch) {
        int any_failed = 0;
        for(int i = 0; i < ablation_segment_count; ++i)
            any_failed |= ablation_segments[i].status == A2_SEGMENT_FAILED;
        if(!any_failed) return 1;

        A2SegmentRecoveryPlan plan;
        if(!build_a2_segment_recovery_plan(&plan)) return 0;
        if(execute_a2_segment_recovery_plan(&plan)) return 1;
    }
    ablation_recovery_mode = ABLATION_RECOVERY_GLOBAL_LOCAL_RETRY_FAILED;
    return 0;
}

#endif
