/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_ERROR_H
#define OMX_ERROR_H

#ifdef __cplusplus
extern "C" {
#endif

/* Status values are stable return codes, not errno values. */
typedef enum {
    OMX_OK = 0,
    OMX_E_NULL,
    OMX_E_CAPACITY,
    OMX_E_OVERFLOW,
    OMX_E_RANGE,
    OMX_E_NONFINITE,
    OMX_E_GEOMETRY,
    OMX_E_WEIGHT,
    OMX_E_DUPLICATE,
    OMX_E_UNSUPPORTED,
    OMX_E_MEMORY
} OMXStatus;

const char *omx_status_string(OMXStatus status);

#ifdef __cplusplus
}
#endif
#endif
