/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_KS_LAPACK_OPTIN_H
#define OMX_KS_LAPACK_OPTIN_H
#include "omx_input.h"
#include "omx_types.h"

/* Explicit source identity. The caller independently verifies the hashes
 * against the actual SCFOUT and input. This API checks identity, not files. */
typedef struct {
    char input_sha256[65], scfout_sha256[65];
    size_t native_k0;
    double k_frac[3];
} OMXKSLapackSource;

typedef struct {
    size_t n_ao, n_band;
    const OMXInputComplex *h_raw, *s_raw;
    size_t h_capacity, s_capacity;
    const size_t *band_ids0; /* Explicit ascending prefix 0..n_band-1. */
    size_t ids_capacity;
    const OMXKSLapackSource *source, *expected_source;
    OMXInputComplex *c_ao_band; /* Row-major [AO][band], Ha energies. */
    size_t c_capacity;
    double *energy_ha;
    size_t energy_capacity;
    double hermitian_tol;
} OMXKSLapackOptin;

typedef struct {
    OMXKSLapackSource source;
    size_t n_band;
    double raw_h_antihermiticity, raw_s_antihermiticity;
    double raw_orth_max, hermitian_orth_max;
    double raw_residual_upper_max, hermitian_residual_upper_max;
    int symmetrized;
} OMXKSLapackDiagnostics;

/* MKL LP64 sequential ZHEGVD, ITYPE=1. No fallback or metric floor.
 * All arrays are nonoverlapping output buffers vs inputs; on failure
 * outputs and diagnostics stay unchanged. Raw orthogonality <= 1e-8,
 * conservative relative residual <= 1e-7, also for Hermitian work metric.
 * No source-gauge or CWF acceptance is implied. */
OMXStatus omx_ks_lapack_optin_solve(const OMXKSLapackOptin *r,
                                   OMXKSLapackDiagnostics *diagnostics);
#endif
