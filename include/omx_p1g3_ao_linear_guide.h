/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G3_AO_LINEAR_GUIDE_H
#define OMX_P1G3_AO_LINEAR_GUIDE_H

#include "omx_types.h"

#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Generic, source-attested, scalar AO-coordinate guiding coefficients.
 * Entries are in the ORIGINAL OpenMX AO order and carry an orbital witness:
 * atom, l, real-harmonic component m and radial shell. No material, element,
 * k-mesh, t2g or band dimension is assumed.
 *
 * Input weights are arbitrary finite complex amplitudes. Each guide column
 * is normalized by its Euclidean coefficient norm, matching the ordinary
 * OpenMX guiding coefficients. This does NOT replace S(k) normalization,
 * genuine KS/PM polar projection, or symmetry/gauge verification.
 *
 * Duplicate (AO,CWF) entries and rank-deficient columns are rejected
 * rather than silently combined/fitted. Results are published atomically:
 * the caller's output is unchanged on every failure.
 */
typedef struct {
    size_t ao_index;
    size_t guide_index;
    size_t atom_index;
    int l;
    int m;
    size_t radial_index;
    double complex coefficient;
} OMXP1G3AOLinearGuideTerm;

typedef struct {
    const OMXCrystal *crystal;
    const OMXBasis *basis;
    const OMXP1G3AOLinearGuideTerm *terms;
    size_t n_terms;
    size_t n_cwf;
    double complex *guide;         /* AO-major [nAO,nCWF] */
    size_t guide_capacity;         /* complex elements */
} OMXP1G3AOLinearGuideRequest;

OMXStatus omx_p1g3_build_ao_linear_guide(
    const OMXP1G3AOLinearGuideRequest *request);

#ifdef __cplusplus
}
#endif

#endif
