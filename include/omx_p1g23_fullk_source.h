/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_FULLK_SOURCE_H
#define OMX_P1G23_FULLK_SOURCE_H

#include "omx_kmap.h"
#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Read previously source-attested RESPACK symmetry, source-native-k map
 * and per-full-k CWF U. Input shapes are caller-provided and variable;
 * no material or mesh is fixed in this adapter.
 *
 * The SHA-256 strings must be supplied from already approved independent
 * provenance records; parser checks all three files by digest before
 * trusting them. The source PW table must have separately passed
 * omx_p1g23_bind_existing_sources() (PW and native manifest union).
 *
 * This adapter validates reciprocal geometry and U unitarity. It does
 * not derive space-group operators, CWF orbital representations, center
 * phases, original KS/T, G lists, nor perform official Reader acceptance.
 */
typedef struct {
    const char *source_table;
    const char *symmetry_file, *map_file, *u_file;
    const char *symmetry_sha256, *map_sha256, *u_sha256;
    size_t mesh[3], n_irr, n_full, n_cwf;
} OMXP1G23FullKSourceInput;

/* Allocated arrays are owned by this structure; all pointers are invalid
 * after omx_p1g23_fullk_source_free().
 */
typedef struct {
    OMXKPointSet points;
    size_t n_cwf;
    OMXKSymmetry *operations;
    size_t n_operations;
    OMXKMapEntry *map;
    double complex *u_storage;
    const double complex **unitaries_by_full_k;
    size_t *openmx_native_by_irr;
    OMXKPoint *irr_points, *full_points;
    size_t *full_to_irr;
} OMXP1G23FullKSource;

OMXStatus omx_p1g23_fullk_source_read(
    const OMXP1G23FullKSourceInput *request, OMXP1G23FullKSource *result);

void omx_p1g23_fullk_source_free(OMXP1G23FullKSource *result);

#ifdef __cplusplus
}
#endif
#endif
