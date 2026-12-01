/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G3_WAN_FULL_STREAM_H
#define OMX_P1G3_WAN_FULL_STREAM_H

#include "omx_p1g3_wan_expand.h"

#include <complex.h>
#include <stddef.h>
#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Load one source-irreducible-k PW coefficient block [nCWF][nG_source].
 * Its returned const pointer must remain valid until the next load.
 * This allows the caller to read PW source shards on demand without
 * materializing all native full-k coefficients in memory.
 */
typedef OMXStatus (*OMXP1G3LoadIrrPW)(
    size_t source_irr, const double complex **coefficients,
    size_t *capacity, void *context);

typedef struct {
    const OMXKPointSet *points;
    const OMXKSymmetry *operations;
    size_t n_operations;
    const OMXKMapEntry *map;
    size_t map_capacity;
    const OMXGList *irreducible_g;
    size_t irreducible_g_capacity;
    const OMXGList *full_g;
    size_t full_g_capacity;
    const double complex *const *unitaries_by_full_k;
    size_t unitary_count;
    size_t n_cwf;
    OMXP1G3LoadIrrPW load_source;
    void *source_context;
    FILE *private_empty_scratch;
    size_t *completed_records;
} OMXP1G3WANFullStream;

/*
 * Emit the official native dir-wan/dat.wan nCWF header and records in
 * EXACT input full-k order, G fastest, then verify all marker sizes/EOF.
 * Requires an explicit, validated full-k symmetry map, authenticated
 * source/target G lists and per-full-k CWF unitary matrices. No guessed
 * symmetry, gauge, guides, center phase, SOC or zero-filled missing k.
 *
 * Preflight checks every full-k/G bijection BEFORE writing. The FILE* must
 * be a brand-new EMPTY private scratch, never a published dat.wan path.
 * A late I/O/source/mixing failure can leave partial scratch bytes:
 * the caller MUST discard the entire temporary file and MUST NOT publish
 * it. completed_records is unchanged unless every record and readback PASS.
 *
 * Memory is O(max_nG*nCWF + max_nG + nFull), not O(nFull*nG*nCWF).
 */
OMXStatus omx_p1g3_stream_scalar_wan_full(
    const OMXP1G3WANFullStream *request);
/* Rank-owned contiguous range, no global header or independent readback. */
OMXStatus omx_p1g3_stream_scalar_wan_range(
    const OMXP1G3WANFullStream *request,size_t begin,size_t end);

#ifdef __cplusplus
}
#endif
#endif
