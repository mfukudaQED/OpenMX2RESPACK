/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_guide.h"

#include <complex.h>
#include <math.h>
#include <stddef.h>

static int finite_z(OMXInputComplex z)
{
    return isfinite(z.real) && isfinite(z.imag);
}

static double complex val(OMXInputComplex z)
{
    return z.real + I * z.imag;
}

static OMXInputComplex out_z(double complex z)
{
    OMXInputComplex r = {creal(z), cimag(z)};
    return r;
}

OMXStatus omx_cwf_project_weighted_guides(
    const OMXCWFGuideProjection *v)
{
    size_t n2, nc, ng, nw, w, a, mu, nu, j;
    OMXStatus st;
    if (!v || !v->s || !v->c || !v->guides ||
        !v->weights || !v->amn) return OMX_E_NULL;
    if (v->n_ao == 0 || v->n_band == 0 ||
        v->n_cwf == 0 || v->window.n_window_band < v->n_cwf ||
        v->window.band_start >= v->n_band ||
        v->window.n_window_band >
            v->n_band - v->window.band_start)
        return OMX_E_RANGE;
    st = omx_checked_multiply(v->n_ao, v->n_ao, &n2);
    if (st != OMX_OK) return st;
    st = omx_checked_multiply(v->n_ao, v->n_band, &nc);
    if (st != OMX_OK) return st;
    st = omx_checked_multiply(v->n_ao, v->n_cwf, &ng);
    if (st != OMX_OK) return st;
    st = omx_checked_multiply(v->window.n_window_band, v->n_cwf, &nw);
    if (st != OMX_OK) return st;
    if (v->s_capacity < n2 || v->c_capacity < nc ||
        v->guide_capacity < ng ||
        v->weight_capacity < v->window.n_window_band ||
        v->amn_capacity < nw)
        return OMX_E_CAPACITY;

    /* Validate all inputs before touching caller buffers. */
    for (j = 0; j < n2; ++j)
        if (!finite_z(v->s[j])) return OMX_E_NONFINITE;
    for (j = 0; j < nc; ++j)
        if (!finite_z(v->c[j])) return OMX_E_NONFINITE;
    for (j = 0; j < ng; ++j)
        if (!finite_z(v->guides[j])) return OMX_E_NONFINITE;
    for (w = 0; w < v->window.n_window_band; ++w)
        if (!isfinite(v->weights[w]) || v->weights[w] < 0.0)
            return OMX_E_WEIGHT;

    for (w = 0; w < v->window.n_window_band; ++w) {
        size_t n = v->window.band_start + w;
        for (a = 0; a < v->n_cwf; ++a) {
            double complex z = 0.0;
            for (mu = 0; mu < v->n_ao; ++mu) {
                double complex sg = 0.0;
                for (nu = 0; nu < v->n_ao; ++nu)
                    sg += val(v->s[mu * v->n_ao + nu]) *
                          val(v->guides[nu * v->n_cwf + a]);
                z += conj(val(v->c[mu * v->n_band + n])) * sg;
            }
            z *= v->weights[w];
            if (!isfinite(creal(z)) || !isfinite(cimag(z)))
                return OMX_E_NONFINITE;
            v->amn[w * v->n_cwf + a] = out_z(z);
        }
    }
    return OMX_OK;
}

OMXStatus omx_cwf_compare_amplitudes(
    const OMXInputComplex *calculated, size_t calculated_capacity,
    const OMXInputComplex *reference, size_t reference_capacity,
    size_t n_window_band, size_t n_cwf, double abs_tol,
    double *max_abs_difference)
{
    size_t n, j;
    double worst = 0.0;
    OMXStatus st;
    if (!calculated || !reference || !max_abs_difference)
        return OMX_E_NULL;
    if (n_window_band == 0 || n_cwf == 0 ||
        !isfinite(abs_tol) || abs_tol <= 0.0)
        return OMX_E_RANGE;
    st = omx_checked_multiply(n_window_band, n_cwf, &n);
    if (st != OMX_OK) return st;
    if (calculated_capacity < n || reference_capacity < n)
        return OMX_E_CAPACITY;
    for (j = 0; j < n; ++j) {
        double discrepancy;
        if (!finite_z(calculated[j]) || !finite_z(reference[j]))
            return OMX_E_NONFINITE;
        discrepancy = cabs(val(calculated[j]) - val(reference[j]));
        if (discrepancy > worst) worst = discrepancy;
    }
    *max_abs_difference = worst;
    return worst <= abs_tol ? OMX_OK : OMX_E_RANGE;
}
