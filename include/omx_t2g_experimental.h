/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_T2G_EXPERIMENTAL_H
#define OMX_T2G_EXPERIMENTAL_H

#include "omx_openmx_dat.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Isolated experimental adapter for the OpenMX 4.0.1 V-t2g opt-in patch.
 * This is not a generic guiding-orbital or KS/CWF-gauge implementation. */
typedef struct {
    int enabled;
    int seen_control;
    unsigned int seen_fields;
    int radial_first;
    int radial_second;
    double weight_first;
    double weight_second;
} OMXT2GExperimental;

void omx_t2g_experimental_init(OMXT2GExperimental *config);
OMXInputExtension omx_t2g_experimental_extension(OMXT2GExperimental *config);
OMXStatus omx_t2g_experimental_validate(const OMXT2GExperimental *config,
                                        const OMXInputOpenMX *input,
                                        char *error, size_t cap);

#ifdef __cplusplus
}
#endif
#endif
