/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G3_OPENMX_AO_GUIDE_H
#define OMX_P1G3_OPENMX_AO_GUIDE_H

#include "omx_openmx_dat.h"
#include "omx_types.h"

#include <complex.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Construct the official ordinary OpenMX AO guiding columns in native
 * AO order, exclusively from an independently verified source input,
 * original AO/PAO provenance and its matching crystal/basis model.
 *
 * OpenMX Cluster_DFT_Col_CWF.c AO mode writes a unit coefficient for
 * each component of each selected (l, radial) shell in atom,l,radial,m
 * order. Neither HO nor MO (which require additional original eigenvectors
 * and molecular orbitals) nor the experimental V-t2g radial mixture can
 * use this routine. Source metadata alone does not establish the CWF/KS
 * gauge or the k-dependent overlap S(k).
 *
 * Inputs are borrowed. source_guide[nAO,nGuide] and selected_ao[nGuide]
 * are caller-owned and are BOTH left unchanged on ALL errors.
 * The caller must subsequently supply the output to the authenticated
 * spglib guide-provider with true source/target metric and source CWF.
 */
typedef struct {
    const OMXInputOpenMX *input;
    const OMXCrystal *crystal;
    const OMXBasis *basis;
    double complex *source_guide;
    size_t source_guide_capacity;
    size_t *selected_ao;
    size_t selected_ao_capacity;
    size_t n_guide;
    int experimental_t2g_enabled; /* explicit source adapter flag; 1 rejects */
} OMXP1G3OpenMXAOGuideRequest;

OMXStatus omx_p1g3_build_openmx_ao_guides(
    const OMXP1G3OpenMXAOGuideRequest *request);

#ifdef __cplusplus
}
#endif
#endif
