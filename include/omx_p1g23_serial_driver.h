/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_SERIAL_DRIVER_H
#define OMX_P1G23_SERIAL_DRIVER_H

#include "omx_p1g2_g_stream.h"
#include "omx_p1g23_source_index.h"
#include "omx_source_k.h"
#include "omx_p1g3_wan_full_stream.h"
#include "omx_p1g3_window_full_stream.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Optional isolated test producer. NULL calls the real G2 C11 G-tile core. */
typedef OMXStatus (*OMXP1G23TileProducer)(
    const OMXP1G2GWindowedRequest *request,
    OMXP1G2GStreamResult *result);

/*
 * Approved P1-G2/P1-G3 scalar, serial integration.
 *
 * Each source is a borrowed, source-Reader-validated G2 request. The
 * independent, outer run-manifest/SHA/physical Gate must have passed before
 * invoking this API. The source original KS bands and CWF T must share a
 * verified gauge; shadow KS is never spliced in by this driver.
 *
 * The external k/G metadata must be authenticated and ordered in the
 * official native convention. No guessed symmetry, center or band identity.
 * The same full-k map and CWF U feed both native WAN and UMAT writers.
 *
 * Outputs are caller-owned brand-new empty PRIVATE scratch streams only.
 * On ANY failure, caller MUST discard all six streams. This API never
 * publishes or overwrites science artifacts; no Slurm/MPI/OpenMP.
 *
 * The caller must separately handle dat.lattice, dat.sample-k,
 * dat.symmetry, dat.eigenvalue, dat.bandcalc, dat.wan-center, all SHA,
 * exact original Reader provenance, final official Reader, and publication.
 * This is an integrated stream driver, NOT a complete C3/C5/C6 Gate.
 */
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
    const OMXP1G2SourceKView *source_views;
    size_t source_view_count;
    const OMXP1G2GWindowedRequest *source_requests;
    size_t source_request_count;
    const OMXP1G3SourceWindow *source_windows;
    size_t source_window_count;
    size_t n_ks;
    size_t n_cwf;
    FILE *private_wfn;
    FILE *private_kg;
    FILE *private_nkm;
    FILE *private_wan;
    FILE *private_umat;
    FILE *private_nsnb;
    OMXP1G23TileProducer test_only_producer; /* NULL in production. */
    size_t *completed_irr;
    size_t *completed_full;
    /* Optional explicit OpenMX native index domain distinct from RESPACK. */
    OMXP1G23SourceIndexMap source_index;
} OMXP1G23SerialRequest;

/*
 * Streams physical PW tiles k-by-k. The one-k band-major buffer is
 * discarded before the next k; a private tmpfile holds only CWF PW
 * for the WAN expansion and is removed before return.
 */
OMXStatus omx_p1g23_serial_run(const OMXP1G23SerialRequest *request);

/* Rank-local contiguous interval. Global descriptor arrays may contain
 * unpopulated entries outside [begin,end). WFN omits the global spin header;
 * CWF spool is raw native-order complex128. Four distinct empty private
 * streams are required, including for empty ranks. No publication or merge.
 * The outer MPI driver must attest rank ownership, lengths and SHA, and
 * discard the entire shard on failure. */
OMXStatus omx_p1g23_emit_irr_range(const OMXP1G23SerialRequest *request,
    size_t begin,size_t end,const char *reviewed_manifest_sha256,
    FILE *private_cwf_spool,size_t *completed);

/* Root-side continuation after rank-local source_contract and physical gates.
 * Merge must validate every shard and emit the one global WFN spin header,
 * KG/NKM and raw CWF spool, with exact offsets in global irr order.
 * No source KS matrices are required on root. Source windows and full-k
 * U must already be authenticated results of the rank-local physical gates.
 * All six private streams must be discarded on any failure. */
typedef OMXStatus (*OMXP1G23MergeProducer)(
    const OMXP1G23SerialRequest *request,FILE *spool,
    size_t *offsets,size_t offsets_capacity,void *context);
OMXStatus omx_p1g23_serial_finish_merged(const OMXP1G23SerialRequest *request,
    OMXP1G23MergeProducer merge,void *context);

#ifdef __cplusplus
}
#endif
#endif
