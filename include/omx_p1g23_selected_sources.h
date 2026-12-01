/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_SELECTED_SOURCES_H
#define OMX_P1G23_SELECTED_SOURCES_H

#include "omx_p1g23_source_index.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Join an existing PW source table (irr native i j k nG sha256 path)
 * with previously defined native-batch v2 manifests. This does NOT
 * invent a fourth manifest or require all OpenMX source k-loops.
 *
 * All paths are borrowed. The parser validates each table PW file SHA
 * and exact coverage by native-k entries in the existing manifest files.
 * The caller must ALSO run the established native-batch verifier for
 * each input manifest to verify its original KS/PM/source files.
 *
 * The output array is only committed on success. No scientific output
 * is produced; this API is a metadata/coverage prerequisite, not a Gate.
 */
OMXStatus omx_p1g23_bind_existing_sources(
    const char *source_table,
    const char *const *native_batch_v2_manifests,
    size_t n_manifest,
    size_t *native_by_respack_irr,
    size_t native_capacity,
    size_t *n_respack_irr,
    size_t *n_openmx_native);

#ifdef __cplusplus
}
#endif
#endif
