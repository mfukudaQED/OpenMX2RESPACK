/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_GUIDE_H
#define OMX_GUIDE_H

#include "omx_input.h"
#include "omx_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * P1-G2 weighted AO guide projection at one k:
 * A[w,a] = weight[w] * (C[:,start+w]^dagger S G[:,a]).
 * Native references: Band_DFT_Col_CWF.c (InProd_BasisFunc, QAO_coes,
 * Poly/Fermi weight application), CWF2W90.c (pm -> amn).
 *
 * All matrices are dense row-major complex doubles. C uses the SAME AO
 * basis/Bloch gauge as S; guide columns are caller-provided in that AO
 * basis. weights must be explicitly supplied from the native window
 * formula. This does NOT establish native guide ordering, source KS gauge,
 * full-k time-reversal sign, or AMN equivalence by itself.
 * Borrowed inputs and non-overlapping caller-owned output; capacities
 * are element counts. Outputs are only valid when OMX_OK is returned.
 */
typedef struct {
    size_t n_ao, n_band, n_cwf;
    OMXBandWindow window;
    const OMXInputComplex *s, *c, *guides;
    const double *weights;
    size_t s_capacity, c_capacity, guide_capacity, weight_capacity;
    OMXInputComplex *amn;
    size_t amn_capacity;
} OMXCWFGuideProjection;

OMXStatus omx_cwf_project_weighted_guides(
    const OMXCWFGuideProjection *request);

/*
 * Compare calculated and supplied AMN in an explicitly agreed k/band/guide
 * order and gauge; this only checks numerical equality of two matrices.
 * Proving native source eigenvectors/guide definitions and TR sign is
 * the caller's separate obligation. Never label this alone a gauge PASS.
 */
OMXStatus omx_cwf_compare_amplitudes(
    const OMXInputComplex *calculated, size_t calculated_capacity,
    const OMXInputComplex *reference, size_t reference_capacity,
    size_t n_window_band, size_t n_cwf, double abs_tol,
    double *max_abs_difference);

#ifdef __cplusplus
}
#endif
#endif
