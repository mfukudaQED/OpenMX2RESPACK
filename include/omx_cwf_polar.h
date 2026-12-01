/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_CWF_POLAR_H
#define OMX_CWF_POLAR_H

#include "omx_input.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * P1-G2 section 17.5: polar Q and CWF projectors for one genuine source-k
 * window in a scalar, non-SOC calculation. The caller has already formed
 * A[w,a] = f_w C_w^dagger S G_a in the verified native KS/guide gauge.
 *
 * All matrices use row-major complex128 (explicit real/imag double):
 * A [n_window][n_cwf], C_window [n_ao][n_window],
 * S [n_ao][n_ao]. Source band IDs are zero-based, distinct, and supplied
 * explicitly, not inferred from the nonzero support of the weights.
 * Energies are source-KS absolute Ha in the same window order.
 *
 * Q = polar(A), P_band = Q Q^dagger,
 * Phi = C_window Q, P_ao = Phi Phi^dagger S,
 * H_cwf = Q^dagger diag(E_window) Q.
 *
 * Inputs are borrowed read-only, outputs are caller-owned and non-aliasing.
 * Capacities are element counts. No output is modified on failure.
 * A one-sided complex Jacobi SVD computes singular values without squaring
 * the condition number through A^dagger A. Rank ratio < 1e-10 is rejected
 * without regularization. Tolerances are fixed by design section 17.5.
 *
 * Numerical acceptance does not authenticate any native source/run manifest,
 * hard window, guide semantics, degeneracy alignment, or OpenMX zgesvd ABI.
 */
typedef struct {
    size_t n_ao, n_source_band, n_window, n_cwf;
    const size_t *window_source_band_ids0;
    size_t window_ids_capacity;
    const double *energy_window_ha;
    size_t energy_capacity;
    const OMXInputComplex *a_weighted, *c_window, *s;
    size_t a_capacity, c_capacity, s_capacity;
    OMXInputComplex *q, *p_band, *p_ao, *h_cwf;
    size_t q_capacity, p_band_capacity, p_ao_capacity, h_capacity;
    double *singular_values;  /* [n_cwf], descending */
    size_t singular_capacity;
} OMXCWFPolarRequest;

typedef struct {
    double sigma_max, sigma_min, condition_number;
    double max_c_s_orthogonality;
    double max_q_orthogonality;
    double max_band_hermiticity, max_band_idempotence;
    double band_trace_error;
    double max_ao_idempotence, max_ao_s_hermiticity;
    double max_h_hermiticity;
    size_t jacobi_sweeps;
} OMXCWFPolarDiagnostics;

OMXStatus omx_cwf_polar_projectors(
    const OMXCWFPolarRequest *request, OMXCWFPolarDiagnostics *diagnostics);

#ifdef __cplusplus
}
#endif
#endif
