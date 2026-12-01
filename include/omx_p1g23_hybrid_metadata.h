/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_HYBRID_METADATA_H
#define OMX_P1G23_HYBRID_METADATA_H
#include "omx_p1g23_owned_worker.h"

/* Small global-index arrays, never KS eigenvectors or PW coefficients. */
OMXStatus omx_p1g23_metadata_alloc(size_t ni,size_t nf,size_t nb,size_t nc,
    OMXP1G23OwnedResult *out);
/* Validate ownership and values, then copy exactly the owned slots.
 * Caller must visit all ranks once, in order, with the root's map.
 * 'next' tracks contiguous irr coverage, including empty ranks.
 * Root's common centers and total energy must be set independently
 * from rank 0 before calling this routine for any rank. */
OMXStatus omx_p1g23_metadata_merge(OMXP1G23OwnedResult *root,
    const OMXP1G23OwnedResult *rank,const OMXKMapEntry *map,
    size_t begin,size_t end,size_t *next);
#endif
