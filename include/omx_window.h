/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_WINDOW_H
#define OMX_WINDOW_H

#include "omx_types.h"
#include "omx_input.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Adapter-defined JSON metadata; NOT an OpenMX native binary schema.
 * amn_band_start is zero-based in the original source KS spectrum.
 * windows[k].band_start is also zero-based in that same global spectrum.
 * The AMN file may only expose a subset, so the provenance must be explicit. */
typedef struct {
    size_t n_source_ks_band;
    size_t amn_band_start;
    size_t n_amn_band;
    size_t n_cwf;
    size_t n_k;
    OMXBandWindow *windows;
} OMXWindowMetadata;

/* This validates shape provenance, not physical KS gauge equivalence. */
OMXStatus omx_window_metadata_read_json(const char *path,
                                        OMXWindowMetadata *out,
                                        char *error, size_t cap);
OMXStatus omx_window_metadata_validate(const OMXWindowMetadata *meta,
                                       const OMXInputCWF *cwf,
                                       const OMXInputSCFOUT *scf,
                                       char *error, size_t cap);
void omx_window_metadata_free(OMXWindowMetadata *meta);

#ifdef __cplusplus
}
#endif
#endif
