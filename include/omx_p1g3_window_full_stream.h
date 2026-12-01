/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G3_WINDOW_FULL_STREAM_H
#define OMX_P1G3_WINDOW_FULL_STREAM_H

#include "omx_kmap.h"

#include <complex.h>
#include <stddef.h>
#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * A source-irreducible-k CWF rotation in the ORIGINAL source KS gauge.
 * The caller must establish the source run, band IDs, weighted polar,
 * projector, and SHA provenance (P1-G2). No source gauge is inferred here.
 * The borrowed matrix is row-major [n_window][n_cwf].
 */
typedef struct {
    size_t n_excluded;
    size_t n_window;
    const double complex *t_window_cwf;
    size_t t_capacity;
} OMXP1G3SourceWindow;

typedef OMXStatus (*OMXP1G3LoadSourceWindow)(
    size_t source_irr, OMXP1G3SourceWindow *window, void *context);

/*
 * Pair a source-native G2 window T with the validated G3 full-k mapping.
 * The per-full-k mixing U must be the SAME transform used by dat.wan.
 *
 * For full k and corresponding source s:
 *     T_full = (time_reversal ? conj(T_source) : T_source) * U_full
 *
 * Emit official RESPACK text dat.ns-nb and dat.umat to NEW, EMPTY, PRIVATE
 * streams. The caller must reject/discard BOTH streams after any error,
 * complete independent provenance/readback, and only then publish atomically.
 * A successful call does NOT establish an official Reader or physical Gate.
 */
typedef struct {
    const OMXKPointSet *points;
    const OMXKSymmetry *operations;
    size_t n_operations;
    const OMXKMapEntry *map;
    size_t map_capacity;
    const double complex *const *unitaries_by_full_k;
    size_t unitary_count;
    size_t n_ks;
    size_t n_cwf;
    OMXP1G3LoadSourceWindow load_source;
    void *source_context;
    FILE *private_empty_umat;
    FILE *private_empty_nsnb;
    size_t *completed_full_k;
} OMXP1G3WindowFullStream;

OMXStatus omx_p1g3_stream_scalar_window_full(
    const OMXP1G3WindowFullStream *request);
/* Rank-owned range; the global UMAT header is written once at merge. */
OMXStatus omx_p1g3_stream_scalar_window_range(
    const OMXP1G3WindowFullStream *request,size_t begin,size_t end);

#ifdef __cplusplus
}
#endif
#endif
