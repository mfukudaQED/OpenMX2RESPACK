/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_DERIVED_TARGET_H
#define OMX_P1G23_DERIVED_TARGET_H
#include "omx_p1g23_fresh_fullk.h"
#include "omx_p1g23_fresh_source_view.h"

/* Derived, NOT a directly emitted native KS source. The source must already
 * be independently authenticated. The target uses reconstructed raw H/S and
 * a fresh polar CWF, never a transported CWF or a saved U. Output arrays
 * contain [nAO,nAO] S and [nAO,nCWF] phi; unchanged on failure. */
typedef struct {
    const OMXP1G23FreshFullK *full;
    const OMXBasis *basis;
    const OMXP1G23FreshSourceViewInput *source;
    size_t full_index;
    double tolerance, s_match_tol, relative_residual_tol;
} OMXP1G23DerivedTargetRequest;
OMXStatus omx_p1g23_derive_target(
    const OMXP1G23DerivedTargetRequest *request,
    double complex *metric,size_t metric_capacity,
    double complex *phi,size_t phi_capacity);
#endif
