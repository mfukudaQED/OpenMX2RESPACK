/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_p1g3_wan_expand.h"

#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* Predeclared acceptance threshold from the phase-1 design C2 norm gate. */
static const double unitary_tolerance = 1.0e-8;

static int finite_complex(double complex x)
{
    return isfinite(creal(x)) && isfinite(cimag(x));
}

OMXStatus omx_p1g3_expand_scalar_wan_k(
    const OMXKSymmetry *operation, const int64_t bz_shift[3],
    const OMXGList *source_g, const OMXGList *target_g,
    const double complex *source_coefficients, size_t n_cwf,
    const double complex *cwf_mixing, double complex *target_coefficients,
    size_t target_capacity)
{
    double complex *scratch = NULL;
    size_t *permutation = NULL;
    size_t n_g, elements, a, b, g, row, column, inner;
    OMXStatus status = OMX_OK;
    const long double two_pi = 6.283185307179586476925286766559005768L;

    if (operation == NULL || bz_shift == NULL || source_g == NULL ||
        target_g == NULL || source_coefficients == NULL ||
        cwf_mixing == NULL || target_coefficients == NULL)
        return OMX_E_NULL;
    if (source_coefficients == target_coefficients)
        return OMX_E_RANGE;
    if (n_cwf == 0 || source_g->n_g == 0 ||
        source_g->n_g != target_g->n_g)
        return OMX_E_RANGE;
    n_g = source_g->n_g;
    if (n_cwf > SIZE_MAX / n_cwf ||
        n_cwf > (size_t)INT32_MAX / 16u ||
        n_g > (size_t)INT32_MAX / (16u * n_cwf))
        return OMX_E_OVERFLOW;
    elements = n_g * n_cwf;
    if (target_capacity < elements)
        return OMX_E_CAPACITY;
    if (elements > SIZE_MAX / sizeof(*scratch) ||
        n_g > SIZE_MAX / sizeof(*permutation))
        return OMX_E_OVERFLOW;

    for (a = 0; a < n_cwf * n_cwf; ++a) {
        if (!finite_complex(cwf_mixing[a]))
            return OMX_E_NONFINITE;
    }
    for (a = 0; a < elements; ++a) {
        if (!finite_complex(source_coefficients[a]))
            return OMX_E_NONFINITE;
    }
    for (column = 0; column < n_cwf; ++column) {
        for (row = 0; row < n_cwf; ++row) {
            double complex overlap = 0.0;
            for (inner = 0; inner < n_cwf; ++inner)
                overlap += conj(cwf_mixing[inner*n_cwf+row]) *
                           cwf_mixing[inner*n_cwf+column];
            if (!finite_complex(overlap))
                return OMX_E_NONFINITE;
            if (cabs(overlap - (row == column ? 1.0 : 0.0)) >
                unitary_tolerance)
                return OMX_E_GEOMETRY;
        }
    }

    permutation = (size_t *)malloc(n_g * sizeof(*permutation));
    scratch = (double complex *)malloc(elements * sizeof(*scratch));
    if (scratch == NULL || permutation == NULL) {
        status = OMX_E_MEMORY;
        goto done;
    }
    status = omx_kmap_build_g_permutation(
        operation, bz_shift, source_g, target_g, permutation, n_g);
    if (status != OMX_OK)
        goto done;

    for (g = 0; g < n_g; ++g) {
        const size_t target_g_index = permutation[g];
        long double fractional_phase = 0.0L;
        double complex phase;
        double radians;
        for (row = 0; row < 3; ++row)
            fractional_phase += (long double)target_g->g[target_g_index].v[row] *
                                (long double)operation->fractional_translation[row];
        if (!isfinite(fractional_phase)) {
            status = OMX_E_NONFINITE;
            goto done;
        }
        /* Reduce before converting long-double G dot tau to radians. */
        radians = (double)remainderl(-two_pi * fractional_phase, two_pi);
        phase = cos(radians) + I * sin(radians);
        for (b = 0; b < n_cwf; ++b) {
            double complex coefficient = 0.0;
            for (a = 0; a < n_cwf; ++a) {
                double complex transformed =
                    source_coefficients[a*n_g+g] * phase;
                if (operation->time_reversal)
                    transformed = conj(transformed);
                coefficient += transformed * cwf_mixing[a*n_cwf+b];
            }
            if (!finite_complex(coefficient)) {
                status = OMX_E_NONFINITE;
                goto done;
            }
            scratch[b*n_g+target_g_index] = coefficient;
        }
    }
    memcpy(target_coefficients, scratch, elements * sizeof(*scratch));
done:
    free(scratch);
    free(permutation);
    return status;
}
