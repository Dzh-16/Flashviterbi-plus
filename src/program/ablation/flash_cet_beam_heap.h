#ifndef FLASHFINAL_FLASH_CET_BEAM_HEAP_H
#define FLASHFINAL_FLASH_CET_BEAM_HEAP_H

static void insert_binary_tree(element *heap, ElementType Value,
                               int State, int T3_State)
{
    (*heap).Value = Value;
    (*heap).State = State;
    (*heap).T3_State = T3_State;
}

static void initial_heap_element(element *heap)
{
    (*heap).Value = 0;
    (*heap).State = -1;
    (*heap).T3_State = -1;
}
static int Find_T3_State(element **heap, int state)
{
    int total = (int)(*heap)[0].Value;

    for (int i = 1; i <= total; i++)
    {
        if ((*heap)[i].State == state)
        {
            return (*heap)[i].T3_State;
        }
    }

    return -1;
}

static void create_min_heap(element **heap)
{
    int total = (int)(**heap).Value;
    for (int node = total / 2; node > 0; node--)
    {
        int parent = node;
        int child = 2 * node;
        element temp = *((*heap) + parent);
        for (; child <= total; child *= 2)
        {
            if (child + 1 <= total &&
                (*((*heap) + child)).Value > (*((*heap) + child + 1)).Value)
            {
                child++;
            }
            if (temp.Value <= (*((*heap) + child)).Value)
            {
                break;
            }
            *((*heap) + parent) = *((*heap) + child);
            parent = child;
        }
        *((*heap) + parent) = temp;
    }
}

static void replace_min_heap_element(element **heap, ElementType newValue,
                                     int newState, int newT3_State)
{
    (*heap)[1].Value = newValue;
    (*heap)[1].State = newState;
    (*heap)[1].T3_State = newT3_State;

    int total = (int)(*heap)[0].Value;
    int parent = 1;
    int child = 2;

    while (child <= total)
    {
        if (child + 1 <= total && (*heap)[child].Value > (*heap)[child + 1].Value)
        {
            child++;
        }

        if ((*heap)[parent].Value <= (*heap)[child].Value)
        {
            break;
        }

        element temp = (*heap)[parent];
        (*heap)[parent] = (*heap)[child];
        (*heap)[child] = temp;

        parent = child;
        child *= 2;
    }
}

static Status generate_state_heap(ElementType probability_i, int i,
                                  element **heap_total, int T3_State)
{
    if(probability_i == ElementTypeNegMin || !isfinite(probability_i))
        return 2;

    element *num = *heap_total;
    int total = (int)(*num).Value;
    if (total < BeamSearchWidth)
    {
        element *position = *heap_total + total + 1;
        insert_binary_tree(position, probability_i, i, T3_State);
        (*num).Value++;
        if ((int)(*num).Value == BeamSearchWidth)
            create_min_heap(heap_total);
        return 0;
    }
    if (probability_i > (*heap_total)[1].Value)
    {
        replace_min_heap_element(heap_total, probability_i, i, T3_State);
        return 1;
    }
    return 2;
}

static inline int best_heap_index(element *heap)
{
    int total = (int)heap[0].Value;
    if(total <= 0)
        return -1;
    int best = 1;
    for(int i = 2; i <= total; ++i)
    {
        if(heap[i].Value > heap[best].Value ||
           (heap[i].Value == heap[best].Value && heap[i].State < heap[best].State))
            best = i;
    }
    return best;
}
#endif
