/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_source_k.h"

#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static OMXStatus fail(OMXStatus status, char *error, size_t cap,
                      const char *message)
{
    if (error && cap != 0)
        (void)snprintf(error, cap, "%s", message);
    return status;
}

static int sha256_shape(const char *s)
{
#ifdef OMX_PRODUCTION_BUILD
    return omx_session_ref_valid(s);
#else
    size_t i;
    if (!s) return 0;
    for (i = 0; i < 64; ++i) {
        unsigned char ch = (unsigned char)s[i];
        if (ch == 0 || !isxdigit(ch)) return 0;
    }
    return s[64] == '\0';
#endif
}

static int finite_complex(OMXInputComplex v)
{
    return isfinite(v.real) && isfinite(v.imag);
}

OMXStatus omx_p1g2_source_k_validate(
    const OMXP1G2SourceKView *v, const OMXInputSCFOUT *scf,
    char *error, size_t error_capacity)
{
    size_t nc = 0, ng = 0, i, j, ao = 0;
    unsigned char *seen = NULL;
    OMXStatus st;

    if (error && error_capacity) error[0] = '\0';
    if (!v || !scf)
        return fail(OMX_E_NULL,error,error_capacity,"missing source or SCFOUT");
    if (!v->selected_source_band_ids0 || !v->window_source_band_ids0 ||
        !v->source_energy_ha || !v->source_c_ao_band ||
        !v->source_guide_ao_cwf || !v->window_weights ||
        !v->run_manifest_sha256 || !scf->ao_per_atom || !scf->ao_offsets)
        return fail(OMX_E_NULL,error,error_capacity,"missing source array or digest");
    if (scf->spin != 0)
        return fail(OMX_E_UNSUPPORTED,error,error_capacity,"spin/SOC mode outside scalar source profile");
    if (scf->n_atom == 0 || scf->n_ao == 0 ||
        v->n_ao != scf->n_ao || v->n_source_band == 0 ||
        v->n_source_band > v->n_ao || v->n_cwf == 0 ||
        v->n_cwf > v->n_ao || v->n_selected_band == 0 ||
        v->n_selected_band > v->n_source_band ||
        v->n_window_band == 0 || v->n_window_band > v->n_source_band)
        return fail(OMX_E_RANGE,error,error_capacity,"invalid source dimensions");
    for (i = 0; i < 3; ++i)
        if (!isfinite(v->k_frac[i]))
            return fail(OMX_E_NONFINITE,error,error_capacity,"nonfinite source k coordinate");
    if (!sha256_shape(v->run_manifest_sha256))
        return fail(OMX_E_RANGE,error,error_capacity,"invalid manifest digest format");
    st = omx_checked_multiply(v->n_ao,v->n_source_band,&nc);
    if (st != OMX_OK)
        return fail(st,error,error_capacity,"KS capacity size overflow");
    st = omx_checked_multiply(v->n_ao,v->n_cwf,&ng);
    if (st != OMX_OK)
        return fail(st,error,error_capacity,"guide capacity size overflow");
    if (v->selected_ids_capacity < v->n_selected_band ||
        v->window_ids_capacity < v->n_window_band ||
        v->source_energy_capacity < v->n_source_band ||
        v->source_c_capacity < nc ||
        v->source_guide_capacity < ng ||
        v->weight_capacity < v->n_window_band)
        return fail(OMX_E_CAPACITY,error,error_capacity,"source array undersized");

    /* Native MP and per-atom AO ordering must agree with the SCFOUT model. */
    for (i = 0; i < scf->n_atom; ++i) {
        if (!scf->ao_per_atom[i] || scf->ao_offsets[i] != ao ||
            scf->ao_per_atom[i] > v->n_ao-ao)
            return fail(OMX_E_RANGE,error,error_capacity,"noncontiguous source AO mapping");
        ao += scf->ao_per_atom[i];
    }
    if (ao != v->n_ao)
        return fail(OMX_E_RANGE,error,error_capacity,"source AO count mismatch");

    for (i = 0; i < v->n_source_band; ++i)
        if (!isfinite(v->source_energy_ha[i]))
            return fail(OMX_E_NONFINITE,error,error_capacity,"nonfinite absolute source KS energy");
    for (i = 0; i < nc; ++i)
        if (!finite_complex(v->source_c_ao_band[i]))
            return fail(OMX_E_NONFINITE,error,error_capacity,"nonfinite source KS coefficient");
    for (i = 0; i < ng; ++i)
        if (!finite_complex(v->source_guide_ao_cwf[i]))
            return fail(OMX_E_NONFINITE,error,error_capacity,"nonfinite source guide coefficient");
    for (i = 0; i < v->n_window_band; ++i)
        if (!isfinite(v->window_weights[i]) || v->window_weights[i] < 0.0)
            return fail(OMX_E_WEIGHT,error,error_capacity,"invalid source window weight");

    /* Explicit IDs preserve source order, including non-contiguous windows. */
    seen = (unsigned char *)calloc(v->n_source_band,1);
    if (!seen)
        return fail(OMX_E_MEMORY,error,error_capacity,"source index set allocation failed");
    for (i = 0; i < v->n_selected_band; ++i) {
        j = v->selected_source_band_ids0[i];
        if (j >= v->n_source_band) {
            st = OMX_E_RANGE;
            goto bad_ids;
        }
        if (seen[j]) {
            st = OMX_E_DUPLICATE;
            goto bad_ids;
        }
        seen[j] = 1;
    }
    /* A hard window is independent of the selected/diagnostic KS set. */
    memset(seen,0,v->n_source_band);
    for (i = 0; i < v->n_window_band; ++i) {
        j = v->window_source_band_ids0[i];
        if (j >= v->n_source_band) {
            st = OMX_E_RANGE;
            goto bad_ids;
        }
        if (seen[j]) {
            st = OMX_E_DUPLICATE;
            goto bad_ids;
        }
        seen[j] = 1;
    }
    free(seen);
    return OMX_OK;

bad_ids:
    free(seen);
    return fail(st,error,error_capacity,"invalid or duplicate native band indices");
}
