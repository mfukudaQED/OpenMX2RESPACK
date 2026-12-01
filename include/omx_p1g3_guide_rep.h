/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G3_GUIDE_REP_H
#define OMX_P1G3_GUIDE_REP_H

#include "omx_types.h"

#include <complex.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Derive the scalar CWF-guide representation in an arbitrary AO basis.
 * All matrices are dense, row-major, complex128 and borrowed read-only:
 *   ao_action      [nAO,nAO]: source-authenticated AO symmetry at k
 *   guide_source   [nAO,nCWF]: arbitrary complex AO/HO/MO guide columns
 *   guide_target   [nAO,nCWF]: target-frame guide columns
 *   metric_source  [nAO,nAO]: source AO overlap S(k_source)
 *   metric_target  [nAO,nAO]: target AO overlap S(k_target)
 *
 * A = ao_action * (antiunitary ? conj(guide_source) : guide_source)
 * Solve (A^dag S_target A) * U = A^dag S_target guide_target.
 * Require U^dag U = I, A U = guide_target, and source/transport
 * guide Gram conservation, all within caller-supplied tolerance.
 *
 * ao_action MUST include authentic site/orbital/Bloch symmetry phases.
 * This kernel does not infer AO representation from chemical species,
 * atom labels, or an old target dat.wan. It cannot prove the supplied
 * action's provenance; an unattested action is NOT sufficient to pass C3.
 * The returned U already includes the AO action's phases; do not
 * duplicate center/Bloch phases with omx_p1g3_build_center_mixing.
 *
 * This is a guide-space covariance check, NOT a proof that full-k CWFs
 * have the same gauge: source KS/CWF covariance must be audited separately.
 * No global input changes. Output is unchanged on every error.
 */
OMXStatus omx_p1g3_derive_guide_unitary(
    size_t n_ao, size_t n_cwf,
    const double complex *ao_action,
    const double complex *guide_source,
    const double complex *guide_target,
    const double complex *metric_source,
    const double complex *metric_target,
    int antiunitary, double tolerance,
    double complex *guide_unitary, size_t output_capacity);

/* Failure-only observer: borrowed action/candidate, valid only during the
 * callback. Candidate is NULL until the original solve has succeeded.
 * The observer cannot change acceptance or the caller's output. */
typedef void (*OMXP1G3GuideFailureObserver)(void *context,
    const char *stage,const double complex *action,
    const double complex *candidate,size_t first_ao,size_t first_col,
    double first_diff);
OMXStatus omx_p1g3_derive_guide_unitary_observed(
    size_t n_ao,size_t n_cwf,const double complex *ao_action,
    const double complex *guide_source,const double complex *guide_target,
    const double complex *metric_source,const double complex *metric_target,
    int antiunitary,double tolerance,double complex *guide_unitary,
    size_t output_capacity,OMXP1G3GuideFailureObserver observer,void *context);

OMXStatus omx_p1g3_derive_physical_unitary_benchmark(
    size_t n_ao, size_t n_cwf,
    const double complex *ao_action,
    const double complex *guide_source,
    const double complex *guide_target,
    const double complex *metric_source,
    const double complex *metric_target,
    int antiunitary, double tolerance,
    double complex *guide_unitary, size_t output_capacity,
    double *span);

/* Diagnostic only, for a unitary site stabilizer with diagonal expected U0.
 * All inputs are borrowed; no acceptance or wavefunction outputs are modified.
 * Candidate-related fields are NaN if no candidate was available. */
typedef struct {
    double ao_metric_covariance,expected_span,candidate_span;
    double normal_residual,u_expected_difference,candidate_unitarity;
    double source_gram_identity,target_gram_identity;
} OMXP1G3StabilizerMetrics;
OMXStatus omx_p1g3_measure_stabilizer(
    size_t n,size_t nc,const double complex *action,
    const double complex *source,const double complex *target,
    const double complex *ss,const double complex *ts,
    const double complex *expected_diag,const double complex *candidate,
    OMXP1G3StabilizerMetrics *metrics);

#ifdef __cplusplus
}
#endif
#endif
