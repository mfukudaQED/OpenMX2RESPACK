/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_FRESH_KS_OWNER_H
#define OMX_P1G23_FRESH_KS_OWNER_H

#include "omx_p1g23_fresh_source_view.h"
#include "omx_p1g2_fresh_hs_ks_manifest.h"
#include "omx_p1g23_ks_dispatch.h"
#ifdef OMX_PRODUCTION_BUILD
#include "omx_covariant.h"
#endif

/* Per-selected-k CLI storage, never a KS solver. The caller must attest
 * file hashes, native metadata and SAME-RUN producer identity independently.
 * The source session, producer SHA strings and PAOs remain borrowed.
 * S is reconstructed from SCFOUT, not independent S evidence.
 * On success keep this owner at its original address until conversion ends. */
typedef struct {
    OMXP1G2FreshKSAtK ks;
    OMXP1G2FreshSCFKSOutputs cwf;
    OMXP1G2FreshHSKSDiagnostics physical;
    OMXP1G2FreshKSCWFDiagnostics diagnostics;
    OMXBandWindow window;
    size_t accepted_k;
    OMXInputComplex *c, *s, *amn, *q, *phi, *h_cwf;
    double *energy, *weights;
    size_t *selected_ids, *window_ids;
    double complex *t;
    OMXP1G23FreshSourceViewInput view;
} OMXP1G23FreshKSOwner;

typedef struct {
    const OMXP1G2FreshSCFSession *session;
    const OMXP1G2FreshKSManifest *identity;
    const char *producer_scfout_sha256, *producer_ks_source_sha256;
    const char *evec_path, *eigen_path;
    int lapack_direct;
    const OMXInputComplex *cached_gamma_c; /* only actual Gamma ID */
    size_t native_id, n_cwf;
    const OMXInputPAO *species_pao;
    size_t n_species;
    const char *run_manifest_sha256;
    double pw_cutoff_ry;
    size_t tile_g, max_g_work_bytes;
    double s_match_tol, relative_residual_tol;
    OMXP1G23KSBackend backend;
    const OMXELPA2Source *expected_solver_source;
    const OMXP1G23GammaCache *gamma_cache;
    size_t solver_live_bytes, gamma_native_id;
#ifdef OMX_PRODUCTION_BUILD
    const OMXInputSCFOUT *covariant_raw;
    const OMXCrystal *covariant_crystal;
    const OMXBasis *covariant_basis;
    const OMXSpglibResult *covariant_group;
#endif
} OMXP1G23FreshKSOwnerRequest;

OMXStatus omx_p1g23_fresh_ks_owner_build(
    const OMXP1G23FreshKSOwnerRequest *request, OMXP1G23FreshKSOwner *out,
    char *error, size_t capacity);
void omx_p1g23_fresh_ks_owner_free(OMXP1G23FreshKSOwner *out);
#endif
