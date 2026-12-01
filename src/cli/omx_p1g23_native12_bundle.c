/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#define _POSIX_C_SOURCE 200809L
#include "omx_p1g23_native12_bundle.h"

#include <math.h>
#include <stdint.h>
#include <sys/types.h>

OMXStatus omx_p1g23_native12_validate_spatial(
    const OMXP1G23SerialRequest *serial, const OMXSpglibResult *spatial,
    double tolerance)
{
    size_t i, row, col, k, tr;
    int paired_tr;
    if (!serial || !spatial) return OMX_E_NULL;
    if (!serial->operations || !spatial->operations || !spatial->direct ||
        !spatial->atom_map || !spatial->n_atom || !spatial->n_operations ||
        spatial->version_major < 1 ||
        !isfinite(tolerance) || tolerance <= 0.0 || tolerance > 1e-7)
        return OMX_E_RANGE;

    /*
     * RESPACK's scalar full-k reader uses [spatial, spatial+TR] pairs,
     * whereas dat.symmetry contains only the spatial operations.
     * An unpaired array is accepted solely for explicit no-TR sources.
     */
    paired_tr = serial->n_operations != spatial->n_operations;
    if (paired_tr) {
        if (spatial->n_operations > SIZE_MAX/2 ||
            serial->n_operations != 2*spatial->n_operations)
            return OMX_E_RANGE;
    }
    for (i = 0; i < spatial->n_operations; ++i) {
        const OMXKSymmetry *b = &spatial->operations[i];
        if (b->time_reversal != 0 ||
            omx_kmap_validate_symmetry(b) != OMX_OK)
            return OMX_E_GEOMETRY;
        for (tr = 0; tr < (paired_tr ? 2u : 1u); ++tr) {
            const OMXKSymmetry *a =
                &serial->operations[paired_tr ? 2*i+tr : i];
            if (a->time_reversal != (int)tr ||
                omx_kmap_validate_symmetry(a) != OMX_OK)
                return OMX_E_GEOMETRY;
            for (row = 0; row < 3; ++row) {
                if (!isfinite(a->fractional_translation[row]) ||
                    !isfinite(b->fractional_translation[row]) ||
                    fabs(a->fractional_translation[row] -
                         b->fractional_translation[row]) > tolerance)
                    return OMX_E_GEOMETRY;
                for (col = 0; col < 3; ++col) {
                    int64_t dot = 0;
                    if (a->reciprocal_rotation[row][col] !=
                        b->reciprocal_rotation[row][col])
                        return OMX_E_GEOMETRY;
                    /* Direct^T times reciprocal must equal identity. */
                    for (k = 0; k < 3; ++k)
                        dot += (int64_t)spatial->direct[i][k][row] *
                               b->reciprocal_rotation[k][col];
                    if (dot != (int64_t)(row == col))
                        return OMX_E_GEOMETRY;
                }
            }
        }
        for (row = 0; row < spatial->n_atom; ++row)
            if (spatial->atom_map[i * spatial->n_atom + row] >=
                spatial->n_atom)
                return OMX_E_RANGE;
    }
    return OMX_OK;
}

#ifndef OMX_PRODUCTION_BUILD
#include "omx_p1g23_devel_native_bundle.inc"
#endif
