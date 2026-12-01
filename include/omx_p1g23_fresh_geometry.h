/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_FRESH_GEOMETRY_H
#define OMX_P1G23_FRESH_GEOMETRY_H
#include "omx_p1g23_native12_manifest_handoff.h"
#include "omx_p1g3_spglib_kmap.h"

/* Owner of geometry only. W90 is a set witness, not RESPACK record order.
 * The resulting view has no U, no CWF centers and is NOT writer-ready.
 * Spatial operation order is exactly the order of dat.symmetry. */
typedef struct {
    OMXP1G23FullKSource view;
    size_t *win_index_by_full;
} OMXP1G23FreshGeometry;

OMXStatus omx_p1g23_fresh_geometry_build(
    const OMXP1G23Native12SourceSelection *selection,
    const double (*native_k_frac)[3], size_t native_k_capacity,
    const OMXInputCWF *cwf, const OMXSpglibResult *spatial,
    int include_tr, OMXP1G23FreshGeometry *out);
void omx_p1g23_fresh_geometry_free(OMXP1G23FreshGeometry *out);
#endif
