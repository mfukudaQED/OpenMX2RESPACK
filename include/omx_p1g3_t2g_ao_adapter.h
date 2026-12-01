/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G3_T2G_AO_ADAPTER_H
#define OMX_P1G3_T2G_AO_ADAPTER_H

#include "omx_p1g3_ao_linear_guide.h"
#include "omx_t2g_experimental.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Input-only experimental SrVO3 V-t2g bridge:
 *
 * Explicit CWF.Guiding.T2G settings -> generic sparse AO coefficients.
 * This adapter is allowed to know V and d(m=0,1,2); the generic guide
 * producer, polar kernel and native writer remain material-independent.
 *
 * The OpenMX input, PAO-origin basis and crystal are caller-authenticated.
 * No SCFOUT/KS/CWF/old dat.wan is an input to the guide construction.
 * Both outputs remain unchanged on any failure.
 */
typedef struct {
    const OMXT2GExperimental *settings;
    const OMXInputOpenMX *input;
    const OMXCrystal *crystal;
    const OMXBasis *basis;
    double complex *guide;       /* [nAO,3] */
    size_t guide_capacity;
    double (*centers)[3];        /* [3][3] fractional in original cell */
    size_t centers_capacity;     /* number of centers */
} OMXP1G3T2GGuideRequest;

OMXStatus omx_p1g3_build_t2g_from_ao_coefficients(
    const OMXP1G3T2GGuideRequest *request);

#ifdef __cplusplus
}
#endif

#endif
