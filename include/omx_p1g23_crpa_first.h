/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_CRPA_FIRST_H
#define OMX_P1G23_CRPA_FIRST_H
#include <math.h>

/* Dedicated diagnostic build only. The regular build retains strict gates.
 * Raw strict residual is a recorded diagnostic; the source normwise bound
 * is mandatory before CWF generation. Never relax the overlap or rank gate. */
static inline int omx_crpa_first_raw_residual_allowed(double gram,double residual)
{
#ifdef OMX_ENABLE_CRPA_FIRST_DIAGNOSTIC
    return isfinite(gram) && gram>=0 && gram<=1e-8 &&
           isfinite(residual) && residual>1e-7;
#else
    (void)gram;(void)residual;return 0;
#endif
}
static inline int omx_crpa_first_cwf_allowed(double gram,double hdiff)
{
#ifdef OMX_ENABLE_CRPA_FIRST_DIAGNOSTIC
    return isfinite(gram) && gram>1e-7 && gram<=1e-5 &&
           isfinite(hdiff) && hdiff>=0 && hdiff<=1e-6;
#else
    (void)gram;(void)hdiff;return 0;
#endif
}
#endif
