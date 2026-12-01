/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_NATIVE_BUNDLE_H
#define OMX_P1G23_NATIVE_BUNDLE_H

#include "omx_p1g23_serial_driver.h"
#include "omx_p1g23_native_metadata.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Bind the already source-attested G2 input views and the native G3
 * metadata to the existing serial API. No source information is invented.
 * All ELEVEN FILE* must be distinct, freshly created private scratch.
 * Source verification of SHA, original KS gauge, symmetry U and centers
 * is a prerequisite imposed on the caller; this is not an attestation.
 *
 * Only after both writers return success are counters committed.
 * Failed/partial scratch must be discarded by the caller.
 */
typedef struct {
    const OMXP1G23SerialRequest *serial;
    const OMXP1G23NativeMetadata *metadata;
    size_t *completed_irr;
    size_t *completed_full;
} OMXP1G23BoundBundle;

OMXStatus omx_p1g23_run_bound_bundle(const OMXP1G23BoundBundle *request);

#ifdef __cplusplus
}
#endif
#endif
