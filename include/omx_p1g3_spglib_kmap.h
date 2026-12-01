/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G3_SPGLIB_KMAP_H
#define OMX_P1G3_SPGLIB_KMAP_H

#include "omx_p1g3_spglib.h"
#include "omx_p1g23_fullk_source.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Spatial operations come exclusively from validated spglib discovery;
 * time reversal is an explicit scalar/non-SOC caller decision. Operations
 * are sorted by physical rotation/translation (then TR), independent of
 * spglib enumeration. All k coordinates and native full-k order are supplied
 * by the caller, not generated or silently completed.
 *
 * An orbit must have exactly ONE irreducible representative, but several
 * little-group operations may map that representative to the same full k.
 * In the latter case the canonical first operation is deterministic.
 * No KS/CWF/U phases are calculated by this geometry-only interface.
 */
typedef struct {
    OMXKPointSet points;       /* borrows source and full k coordinate arrays */
    OMXKSymmetry *operations; /* owned spatial+optional TR operations */
    OMXKMapEntry *entries;    /* owned target order */
    size_t *full_to_irr;      /* owned source indices */
    size_t n_operations;
} OMXSpglibKMap;

OMXStatus omx_p1g3_spglib_build_kmap(
    const OMXSpglibResult *symmetry,
    const OMXKPoint *source_irr,size_t n_irr,
    const OMXKPoint *target_full,size_t n_full,
    int include_time_reversal,double tolerance,
    OMXSpglibKMap *result);

/*
 * A source-attested full-k dat.wan/U can only be reused when EVERY old
 * symmetry witness matches an operation from spglib physically (same R,
 * identical tau in the same origin/translation gauge and TR), including
 * BZ shift, source index and target k. Merely equivalent translations
 * modulo lattice vectors are NOT enough to preserve a pinned Bloch phase.
 * The resulting view borrows saved source/PW/U metadata and owns only the
 * new symmetry/map arrays. Never free view with source_free().
 */
typedef struct {
    OMXP1G23FullKSource view;
    OMXSpglibKMap mapping;
} OMXP1G3SpglibSourceOverlay;

OMXStatus omx_p1g3_spglib_rebind_fullk(
    const OMXSpglibResult *symmetry,
    const OMXP1G23FullKSource *authenticated_source,
    int include_time_reversal,double tolerance,
    OMXP1G3SpglibSourceOverlay *result);

void omx_p1g3_spglib_kmap_free(OMXSpglibKMap *result);
void omx_p1g3_spglib_overlay_free(OMXP1G3SpglibSourceOverlay *result);

#ifdef __cplusplus
}
#endif
#endif
