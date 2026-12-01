/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#define _POSIX_C_SOURCE 200809L
#include "omx_respack_native_gate.h"

#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <sys/types.h>

struct OMXNativeGOrder {
    const OMXGList *list;
    size_t next;
};

static OMXStatus match_official_g_order(const OMXGIndex *g, void *context)
{
    struct OMXNativeGOrder *state = (struct OMXNativeGOrder *)context;
    const size_t index = state->next;
    size_t axis;
    if (index >= state->list->n_g)
        return OMX_E_RANGE;
    for (axis = 0; axis < 3; ++axis) {
        if (g->v[axis] < -150 || g->v[axis] > 150)
            return OMX_E_UNSUPPORTED;
        if (g->v[axis] != state->list->g[index].v[axis])
            return OMX_E_GEOMETRY;
    }
    ++state->next;
    return OMX_OK;
}

OMXStatus omx_respack_check_makekg0_order(
    const OMXGCutoffRequest *request, const OMXGList *recorded,
    size_t *verified_count)
{
    OMXStatus status;
    struct OMXNativeGOrder state;
    size_t total = 0;
    if (request == NULL || recorded == NULL || verified_count == NULL)
        return OMX_E_NULL;
    if (recorded->g == NULL || recorded->n_g == 0)
        return OMX_E_RANGE;
    if (recorded->capacity < recorded->n_g)
        return OMX_E_CAPACITY;
    if (request->scf == NULL)
        return OMX_E_NULL;
    state.list = recorded;
    state.next = 0;
    status = omx_g_cutoff_native_visit(
        request, match_official_g_order, &state, &total);
    if (status != OMX_OK) return status;
    if (total != recorded->n_g || state.next != recorded->n_g)
        return OMX_E_RANGE;
    *verified_count = total;
    return OMX_OK;
}

OMXStatus omx_respack_write_wan_k_record(
    FILE *stream, const double complex *coefficients,
    size_t n_g, size_t n_cwf)
{
    if (stream == NULL || coefficients == NULL)
        return OMX_E_NULL;
    if (n_g == 0 || n_cwf == 0)
        return OMX_E_RANGE;
    if (n_cwf > (size_t)INT32_MAX / 16u ||
        n_g > (size_t)INT32_MAX / (16u * n_cwf))
        return OMX_E_OVERFLOW;
    return omx_native_write_complex128_record(
        stream, coefficients, n_g * n_cwf);
}

#ifndef OMX_PRODUCTION_BUILD
#include "omx_devel_native_probe.inc"
#endif
