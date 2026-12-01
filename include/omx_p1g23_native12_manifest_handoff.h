/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_NATIVE12_MANIFEST_HANDOFF_H
#define OMX_P1G23_NATIVE12_MANIFEST_HANDOFF_H

#include "omx_p1g23_native12_bundle.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Source-selected native k-loop IDs are read only from an existing,
 * SHA-checked PW source table and the previously approved native-batch-v2
 * manifests. The original KS/PM/physical source verifier is an additional
 * required gate, not a substitute for this map.
 *
 * No source gauge, coefficient, symmetry U, center or full-k map is
 * inferred from the selection. Ownership belongs to the caller.
 */
typedef struct {
    size_t *native_by_respack_irr;
    size_t n_respack_irr;
    size_t n_openmx_native;
} OMXP1G23Native12SourceSelection;

OMXStatus omx_p1g23_native12_selection_read(
    const char *pw_source_table,
    const char *const *batch_v2_manifests, size_t n_manifest,
    OMXP1G23Native12SourceSelection *result);

void omx_p1g23_native12_selection_free(
    OMXP1G23Native12SourceSelection *selection);

/*
 * Read-only handoff between selected manifest and already independently
 * populated source-attested native12 API. This does not write or publish
 * files and does not attest original KS/CWF physical gauge.
 * On failure native12 request and output streams remain untouched.
 */
OMXStatus omx_p1g23_native12_selection_match(
    const OMXP1G23Native12SourceSelection *selection,
    const OMXP1G23Native12Bundle *native12);

#ifdef __cplusplus
}
#endif
#endif
