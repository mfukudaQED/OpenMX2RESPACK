/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "omx_fourier.h"
#include "omx_p1g23_omp_evidence.h"

#include <math.h>
#include <stddef.h>

static int finite_pair(OMXInputComplex z)
{
    return isfinite(z.real) && isfinite(z.imag);
}

OMXStatus omx_pw_project_tile(const OMXPWTile *v)
{
    size_t nb, nc, nt, nk, nw;
    size_t mu;
    int failed=0;
    OMXStatus status;

    if (v == NULL || v->b_ga == NULL || v->c_ab == NULL ||
        v->t_wa == NULL || v->ks_gb == NULL || v->cwf_ga == NULL)
        return OMX_E_NULL;
    if (v->n_g == 0 || v->n_ao == 0 || v->n_band == 0 ||
        v->n_cwf == 0 || v->window.n_window_band < v->n_cwf ||
        v->window.band_start >= v->n_band ||
        v->window.n_window_band > v->n_band - v->window.band_start)
        return OMX_E_RANGE;

    status = omx_checked_multiply(v->n_g, v->n_ao, &nb);
    if (status != OMX_OK) return status;
    status = omx_checked_multiply(v->n_ao, v->n_band, &nc);
    if (status != OMX_OK) return status;
    status = omx_checked_multiply(v->window.n_window_band, v->n_cwf, &nt);
    if (status != OMX_OK) return status;
    status = omx_checked_multiply(v->n_g, v->n_band, &nk);
    if (status != OMX_OK) return status;
    status = omx_checked_multiply(v->n_g, v->n_cwf, &nw);
    if (status != OMX_OK) return status;
    if (v->b_capacity < nb || v->c_capacity < nc || v->t_capacity < nt ||
        v->ks_capacity < nk || v->cwf_capacity < nw)
        return OMX_E_CAPACITY;

    /* Reject invalid input before modifying either output buffer. */
    for (mu = 0; mu < nb; ++mu)
        if (!finite_pair(v->b_ga[mu])) return OMX_E_NONFINITE;
    for (mu = 0; mu < nc; ++mu)
        if (!finite_pair(v->c_ab[mu])) return OMX_E_NONFINITE;
    for (mu = 0; mu < nt; ++mu)
        if (!finite_pair(v->t_wa[mu])) return OMX_E_NONFINITE;

    /* Independent G rows; never parallelize the AO or window summation. */
    int team=0;
    static atomic_flag reported=ATOMIC_FLAG_INIT;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) default(none) shared(v,team) reduction(|:failed)
#endif
    for (size_t g = 0; g < v->n_g; ++g) {
        if(g==0)team=omx_p1g23_actual_team();
        int row_failed=0;
        for (size_t band = 0; band < v->n_band; ++band) {
            OMXInputComplex z = {0.0, 0.0};
            for (size_t mu = 0; mu < v->n_ao; ++mu) {
                OMXInputComplex b = v->b_ga[g * v->n_ao + mu];
                OMXInputComplex c = v->c_ab[mu * v->n_band + band];
                z.real += b.real * c.real - b.imag * c.imag;
                z.imag += b.real * c.imag + b.imag * c.real;
            }
            if (!finite_pair(z)) {row_failed=1;break;}
            v->ks_gb[g * v->n_band + band] = z;
        }
        for (size_t a = 0; a < v->n_cwf && !row_failed; ++a) {
            OMXInputComplex z = {0.0, 0.0};
            for (size_t w = 0; w < v->window.n_window_band; ++w) {
                OMXInputComplex psi =
                    v->ks_gb[g * v->n_band + v->window.band_start + w];
                OMXInputComplex t = v->t_wa[w * v->n_cwf + a];
                z.real += psi.real * t.real - psi.imag * t.imag;
                z.imag += psi.real * t.imag + psi.imag * t.real;
            }
            if (!finite_pair(z)) {row_failed=1;break;}
            v->cwf_ga[g * v->n_cwf + a] = z;
        }
        failed |= row_failed;
#ifndef _OPENMP
        if(failed)return OMX_E_NONFINITE;
#endif
    }
    return failed?OMX_E_NONFINITE:omx_p1g23_omp_evidence(team,v->n_g,"KS_CWF_TILE",&reported);
}

/* KS-only destination for a second, explicitly distinct native KS gauge. */
OMXStatus omx_pw_project_ks_only_tile(const OMXPWKSOnlyTile *v)
{
    size_t nb, nc, nk;
    OMXStatus status;
    if(!v || !v->b_ga || !v->c_ab || !v->ks_gb)
        return OMX_E_NULL;
    if(!v->n_g || !v->n_ao || !v->n_band)
        return OMX_E_RANGE;
    status=omx_checked_multiply(v->n_g,v->n_ao,&nb);
    if(status!=OMX_OK)return status;
    status=omx_checked_multiply(v->n_ao,v->n_band,&nc);
    if(status!=OMX_OK)return status;
    status=omx_checked_multiply(v->n_g,v->n_band,&nk);
    if(status!=OMX_OK)return status;
    if(v->b_capacity<nb || v->c_capacity<nc || v->ks_capacity<nk)
        return OMX_E_CAPACITY;
    for(size_t i=0;i<nb;++i)
        if(!finite_pair(v->b_ga[i]))return OMX_E_NONFINITE;
    for(size_t i=0;i<nc;++i)
        if(!finite_pair(v->c_ab[i]))return OMX_E_NONFINITE;
    int failed=0,team=0;
    static atomic_flag reported=ATOMIC_FLAG_INIT;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) default(none) shared(v,team) reduction(|:failed)
#endif
    for(size_t g=0;g<v->n_g;++g){
        if(g==0)team=omx_p1g23_actual_team();
        for(size_t band=0;band<v->n_band;++band) {
            OMXInputComplex z={0.0,0.0};
            for(size_t mu=0;mu<v->n_ao;++mu) {
                OMXInputComplex b=v->b_ga[g*v->n_ao+mu];
                OMXInputComplex c=v->c_ab[mu*v->n_band+band];
                z.real+=b.real*c.real-b.imag*c.imag;
                z.imag+=b.real*c.imag+b.imag*c.real;
            }
            if(!finite_pair(z)){failed=1;break;}
            v->ks_gb[g*v->n_band+band]=z;
        }
#ifndef _OPENMP
        if(failed)return OMX_E_NONFINITE;
#endif
    }
    return failed?OMX_E_NONFINITE:omx_p1g23_omp_evidence(team,v->n_g,"KS_ONLY_TILE",&reported);
}
