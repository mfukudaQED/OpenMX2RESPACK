/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G2_FRESH_KS_CWF_BRIDGE_H
#define OMX_P1G2_FRESH_KS_CWF_BRIDGE_H

#include "omx_cwf_polar.h"
#include "omx_guide.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * P1-G2 / fresh-source single-k bridge, independent of the KS solver.
 * The caller must supply KS, S, original AO guide, energies and native
 * Poly/Fermi window weights from ONE NEW calculation in ONE Bloch gauge.
 * No historical PM/AMN, cached U, or previous CWF result is an input.
 *
 * The input full KS [nAO,nBand] is preserved for the later KS-PW writer.
 * All coefficients are row-major OMXInputComplex; guides [nAO,nCWF]
 * must be the already authenticated AO-linear columns. Window is
 * contiguous with explicit band_start and window weights.
 *
 * Results: weighted projection [nWindow,nCWF], polar Q of the SAME
 * source KS, CWF in the original AO gauge [nAO,nCWF], and H_CWF.
 * All outputs and diagnostics remain unchanged on EVERY failure.
 * No KS solver, SCF, legacy source file or filesystem access occurs.
 */
typedef struct {
    size_t n_ao, n_band, n_cwf;
    OMXBandWindow window;
    const OMXInputComplex *s, *ks_full;
    const OMXInputComplex *ao_guides;
    const double *energy_all_ha, *window_weights;
    size_t s_capacity, ks_capacity, guides_capacity;
    size_t energy_capacity, weights_capacity;

    OMXInputComplex *weighted_amns, *polar_q;
    OMXInputComplex *cwf_ao, *h_cwf;
    size_t amn_capacity, q_capacity, cwf_capacity, h_capacity;
} OMXP1G2FreshKSCWFRequest;

typedef struct {
    double max_full_ks_gram; /* raw S, existing KS-STRICT 1e-8 */
    double max_cwf_gram;
    OMXCWFPolarDiagnostics polar;
} OMXP1G2FreshKSCWFDiagnostics;

OMXStatus omx_p1g2_fresh_ks_cwf_bridge(
    const OMXP1G2FreshKSCWFRequest *request,
    OMXP1G2FreshKSCWFDiagnostics *diagnostics);

#ifdef __cplusplus
}
#endif
#endif
