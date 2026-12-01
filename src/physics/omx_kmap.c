/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_kmap.h"

#include <limits.h>
#include <math.h>
#include <stdint.h>

OMXStatus omx_kmap_validate_symmetry(const OMXKSymmetry *op)
{
    int64_t a, b, c, d, e, f, g, h, i, determinant;
    size_t row, col;
    if (op == NULL) return OMX_E_NULL;
    if (op->time_reversal != 0 && op->time_reversal != 1)
        return OMX_E_RANGE;
    for (row = 0; row < 3; ++row) {
        if (!isfinite(op->fractional_translation[row]))
            return OMX_E_NONFINITE;
        if (fabs(op->fractional_translation[row]) > 1.0)
            return OMX_E_RANGE;
        for (col = 0; col < 3; ++col) {
            /* Exact int64 determinant evaluation is safe for this bound. */
            if (op->reciprocal_rotation[row][col] < -1000 ||
                op->reciprocal_rotation[row][col] > 1000)
                return OMX_E_OVERFLOW;
        }
    }
    a = op->reciprocal_rotation[0][0];
    b = op->reciprocal_rotation[0][1];
    c = op->reciprocal_rotation[0][2];
    d = op->reciprocal_rotation[1][0];
    e = op->reciprocal_rotation[1][1];
    f = op->reciprocal_rotation[1][2];
    g = op->reciprocal_rotation[2][0];
    h = op->reciprocal_rotation[2][1];
    i = op->reciprocal_rotation[2][2];
    determinant = a * (e * i - f * h) - b * (d * i - f * g)
                + c * (d * h - e * g);
    return (determinant == 1 || determinant == -1)
        ? OMX_OK : OMX_E_GEOMETRY;
}

OMXStatus omx_kmap_validate_full(const OMXKPointSet *points,
                                const OMXKSymmetry *operations,
                                size_t n_operations,
                                const OMXKMapEntry *entries,
                                size_t entry_capacity, double tolerance)
{
    size_t k, axis, j, op_index;
    OMXStatus st;
    if (points == NULL || operations == NULL || entries == NULL)
        return OMX_E_NULL;
    if (!isfinite(tolerance) || tolerance <= 0.0 ||
        tolerance > 1.0e-6)
        return OMX_E_RANGE;
    st = omx_validate_kpoint_set(points);
    if (st != OMX_OK) return st;
    if (n_operations == 0) return OMX_E_RANGE;
    if (entry_capacity < points->n_full) return OMX_E_CAPACITY;
    for (op_index = 0; op_index < n_operations; ++op_index) {
        st = omx_kmap_validate_symmetry(&operations[op_index]);
        if (st != OMX_OK) return st;
    }
    for (k = 0; k < points->n_full; ++k) {
        const OMXKMapEntry *entry = &entries[k];
        const OMXKSymmetry *op;
        double sign;
        if (entry->full_index != k ||
            entry->source_irr_index >= points->n_irr ||
            entry->symmetry_index >= n_operations ||
            entry->source_irr_index != points->full_to_irr[k])
            return OMX_E_RANGE;
        op = &operations[entry->symmetry_index];
        sign = op->time_reversal ? -1.0 : 1.0;
        for (axis = 0; axis < 3; ++axis) {
            long double transformed = 0.0L;
            for (j = 0; j < 3; ++j)
                transformed += (long double)op->reciprocal_rotation[axis][j]
                    * (long double)points->irreducible[entry->source_irr_index].fractional[j];
            transformed = sign * transformed - (long double)entry->bz_shift[axis];
            if (fabsl(transformed - (long double)points->full[k].fractional[axis])
                > tolerance)
                return OMX_E_GEOMETRY;
        }
    }
    return OMX_OK;
}

OMXStatus omx_kmap_transform_g(const OMXKSymmetry *op,
                              const int64_t bz_shift[3],
                              const OMXGIndex *source,
                              OMXGIndex *target)
{
    int64_t local[3];
    size_t axis, j;
    OMXStatus st;
    if (op == NULL || bz_shift == NULL || source == NULL || target == NULL)
        return OMX_E_NULL;
    st = omx_kmap_validate_symmetry(op);
    if (st != OMX_OK) return st;
    for (axis = 0; axis < 3; ++axis) {
        int64_t sum = bz_shift[axis];
        for (j = 0; j < 3; ++j) {
            int64_t factor = (int64_t)op->reciprocal_rotation[axis][j]
                           * (op->time_reversal ? -1 : 1);
            int64_t value = source->v[j];
            int64_t part;
            long double trial = (long double)factor * (long double)value;
            if (trial > (long double)INT64_MAX ||
                trial < (long double)INT64_MIN)
                return OMX_E_OVERFLOW;
            part = factor * value;
            if ((part > 0 && sum > INT64_MAX - part) ||
                (part < 0 && sum < INT64_MIN - part))
                return OMX_E_OVERFLOW;
            sum += part;
        }
        local[axis] = sum;
    }
    for (axis = 0; axis < 3; ++axis) target->v[axis] = local[axis];
    return OMX_OK;
}
