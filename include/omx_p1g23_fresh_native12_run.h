/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_FRESH_NATIVE12_RUN_H
#define OMX_P1G23_FRESH_NATIVE12_RUN_H

#include "omx_p1g23_fresh_source_view.h"
#include "omx_p1g23_native12_source_ready.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * One-call, scalar fresh-source OpenMX KS/CWF -> private RESPACK native12
 * conversion using ONLY existing approved Phase-1 C11 APIs.
 *
 * Inputs: independently SHA-/physics-attested SAME-RUN fresh SCF, original
 * per-native-k KS/CWF polar results, RESPACK-order source selection,
 * full-k map/CWF U, reciprocal G, metadata, and source-matched symmetry.
 * No SCF, eigenproblem, physical-source attestation, file parsing,
 * official RESPACK Reader, publishing, or MPI/OpenMP is performed here.
 *
 * fresh_inputs and bound_fresh have n_respack_irr entries in RESPACK order.
 * Every input has its own caller-owned selected/window/T scratch.
 * views, requests, and windows are caller-owned scratch of capacity or
 * more. bound_fresh and all scratch MUST start empty, remain at fixed
 * addresses, and must be discarded on failure. No view is copied or moved
 * after binding; the same original KS gauge reaches the native writer.
 *
 * All twelve FILE* are caller-owned, separate, newly empty private scratch.
 * metadata owns five of them. On ANY failure the caller MUST discard all
 * twelve streams, even when a writer has emitted partial data. Completion
 * counters stay unchanged on failure. This API never publishes files.
 */
typedef struct {
    const OMXP1G23FreshSourceViewInput *fresh_inputs;
    size_t n_respack_irr;
    OMXP1G23FreshSourceView *bound_fresh;
    const OMXP1G23FreshSourceView **ordered_fresh;
    OMXP1G2SourceKView *views;
    OMXP1G2GWindowedRequest *requests;
    OMXP1G3SourceWindow *windows;
    size_t scratch_capacity;

    const OMXP1G23Native12SourceSelection *selection;
    const OMXP1G23FullKSource *fullk;
    const OMXP1G23GBundle *g;
    const OMXP1G23NativeMetadata *metadata;
    const OMXSpglibResult *spatial;

    FILE *private_wfn, *private_kg, *private_nkm;
    FILE *private_wan, *private_umat, *private_nsnb;
    FILE *private_symmetry;
    int max_denominator;
    double translation_tolerance;
    size_t *completed_irr, *completed_full;

    /* Nonzero: calculate same-run Poly/Fermi CWF polar from original KS. */
    int compute_cwf_from_ks;
    /* NULL in production; existing isolated C11 fixture producer only. */
    OMXP1G23TileProducer test_only_producer;
} OMXP1G23FreshNative12Run;

OMXStatus omx_p1g23_run_fresh_native12(const OMXP1G23FreshNative12Run *request);

#ifdef __cplusplus
}
#endif
#endif
