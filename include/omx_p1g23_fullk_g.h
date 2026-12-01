/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_FULLK_G_H
#define OMX_P1G23_FULLK_G_H

#include "omx_p1g23_fullk_source.h"
#include "omx_g_cutoff.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Generate RESPACK-compatible source/full-k G lists from the SAME
 * source reciprocal metric and cutoff (Rydberg) using the existing
 * scalar native G sphere. No source-specific band/guide assumptions.
 *
 * Caller supplies a source-approved upper bound per k. For GW Reader
 * conventions where time-reversed targets require reverse order, the
 * signed native-order switch must be authenticated against the
 * unmodified RESPACK Reader before use; G membership and permutation
 * are checked regardless of ordering.
 */
typedef struct {
    const OMXP1G23FullKSource *fullk;
    const OMXInputSCFOUT *scf;
    double ecut_ry;
    size_t max_g_per_k;
    int reverse_time_reversed_full_order;
} OMXP1G23GRequest;

typedef struct {
    OMXGList *irr_g,*full_g;
    OMXGIndex **irr_values,**full_values;
    size_t n_irr,n_full;
    size_t total_irr_g,total_full_g;
} OMXP1G23GBundle;

OMXStatus omx_p1g23_build_g_bundle(
    const OMXP1G23GRequest *request, OMXP1G23GBundle *result);

void omx_p1g23_g_bundle_free(OMXP1G23GBundle *result);

#ifdef __cplusplus
}
#endif
#endif
