/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_kmap.h"

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    OMXGIndex vector;
    size_t target_index;
} OMXIndexedG;

static int compare_gindex(const OMXGIndex *a, const OMXGIndex *b)
{
    size_t i;
    for (i = 0; i < 3; ++i) {
        if (a->v[i] < b->v[i]) return -1;
        if (a->v[i] > b->v[i]) return 1;
    }
    return 0;
}

static int compare_indexed_g(const void *a, const void *b)
{
    const OMXIndexedG *x = (const OMXIndexedG *)a;
    const OMXIndexedG *y = (const OMXIndexedG *)b;
    return compare_gindex(&x->vector, &y->vector);
}

OMXStatus omx_kmap_build_g_permutation(const OMXKSymmetry *op,
                                       const int64_t bz_shift[3],
                                       const OMXGList *source,
                                       const OMXGList *target,
                                       size_t *source_to_target,
                                       size_t mapping_capacity)
{
    OMXIndexedG *sorted = NULL;
    size_t *temporary = NULL;
    unsigned char *used = NULL;
    size_t count, i, lo, hi, mid;
    OMXStatus st = OMX_OK;
    if (op == NULL || bz_shift == NULL || source == NULL || target == NULL ||
        source_to_target == NULL)
        return OMX_E_NULL;
    if (source->n_g == 0 || target->n_g != source->n_g)
        return OMX_E_RANGE;
    count = source->n_g;
    if (source->g == NULL || target->g == NULL)
        return OMX_E_NULL;
    if (source->capacity < count || target->capacity < count ||
        mapping_capacity < count)
        return OMX_E_CAPACITY;
    st = omx_kmap_validate_symmetry(op);
    if (st != OMX_OK) return st;
    if (count > SIZE_MAX / sizeof(*sorted) ||
        count > SIZE_MAX / sizeof(*temporary))
        return OMX_E_OVERFLOW;
    sorted = (OMXIndexedG *)malloc(count * sizeof(*sorted));
    temporary = (size_t *)malloc(count * sizeof(*temporary));
    used = (unsigned char *)calloc(count, 1);
    if (sorted == NULL || temporary == NULL || used == NULL) {
        st = OMX_E_MEMORY;
        goto done;
    }
    for (i = 0; i < count; ++i) {
        sorted[i].vector = target->g[i];
        sorted[i].target_index = i;
    }
    qsort(sorted, count, sizeof(*sorted), compare_indexed_g);
    for (i = 1; i < count; ++i) {
        if (compare_gindex(&sorted[i-1].vector, &sorted[i].vector) == 0) {
            st = OMX_E_DUPLICATE;
            goto done;
        }
    }
    for (i = 0; i < count; ++i) {
        OMXGIndex rotated;
        st = omx_kmap_transform_g(op, bz_shift, &source->g[i], &rotated);
        if (st != OMX_OK) goto done;
        lo = 0;
        hi = count;
        while (lo < hi) {
            mid = lo + (hi - lo) / 2;
            if (compare_gindex(&sorted[mid].vector, &rotated) < 0)
                lo = mid + 1;
            else
                hi = mid;
        }
        if (lo == count || compare_gindex(&sorted[lo].vector, &rotated) != 0) {
            st = OMX_E_GEOMETRY;
            goto done;
        }
        if (used[sorted[lo].target_index]) {
            st = OMX_E_DUPLICATE;
            goto done;
        }
        used[sorted[lo].target_index] = 1;
        temporary[i] = sorted[lo].target_index;
    }
    memcpy(source_to_target, temporary, count * sizeof(*temporary));
done:
    free(used);
    free(temporary);
    free(sorted);
    return st;
}
