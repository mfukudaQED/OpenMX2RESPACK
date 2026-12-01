/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_SOURCE_INDEX_H
#define OMX_P1G23_SOURCE_INDEX_H

#include "omx_source_k.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Distinguish RESPACK irreducible-k order from the independent OpenMX
 * native k-loop domain. Both are externally authenticated; neither is
 * inferred from the other or from full-k coordinates.
 *
 * If native_by_respack_irr is NULL, the explicitly ordered source views
 * must already use identity IDs [0,n_respack_irr) (legacy small fixtures).
 * No implicit reassignment or sparse-source zero filling is allowed.
 */
typedef struct {
    const size_t *native_by_respack_irr;
    size_t mapping_capacity;
    size_t n_openmx_native;
} OMXP1G23SourceIndexMap;

/*
 * Reject missing, duplicated or out-of-domain OpenMX indices before
 * opening native scratch streams. The selected views must carry the same
 * native source IDs in RESPACK irreducible-k order.
 *
 * This is a structural index check, not source SHA/physical acceptance.
 */
OMXStatus omx_p1g23_source_index_validate(
    const OMXP1G23SourceIndexMap *mapping,
    const OMXP1G2SourceKView *source_views,
    size_t n_respack_irr);

#ifdef __cplusplus
}
#endif
#endif
