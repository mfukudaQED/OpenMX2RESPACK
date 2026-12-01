/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G23_KS_DISPATCH_H
#define OMX_P1G23_KS_DISPATCH_H
#include "omx_ks_lapack_optin.h"
#include "omx_ks_openmx_elpa2_optin.h"

/* Zero initialization preserves the legacy file-backed selection. */
typedef enum {
    OMX_P1G23_KS_FILE_V1 = 0,
    OMX_P1G23_KS_ZHEGVD_V2 = 1,
    OMX_P1G23_KS_OPENMX_ELPA2_V3 = 2
} OMXP1G23KSBackend;

typedef struct {
    OMXP1G23KSBackend backend;
    OMXELPA2Request full;
    size_t rank_limit_bytes, live_bytes;
} OMXP1G23KSDispatchRequest;

typedef struct {
    OMXP1G23KSBackend backend;
    OMXKSLapackDiagnostics lapack;
    OMXELPA2Diagnostics elpa2;
} OMXP1G23KSDispatchDiagnostics;

/* Checked conservative bound for explicit caller-owned KS arrays, including
 * Gamma cache, all rank-owned KS/CWF owners, and current H/S. */
OMXStatus omx_p1g23_solver_live_bytes(size_t n,size_t nc,size_t owners,size_t *out);
/* Only generated KS modes are legal here. No implicit fallback. */
OMXStatus omx_p1g23_ks_dispatch(const OMXP1G23KSDispatchRequest *,
                               OMXP1G23KSDispatchDiagnostics *);

/* Metadata for the root's accepted full Gamma E/C, not a second solution.
 * Mark valid only after a successful dispatch; transmit with E/C. */
typedef struct {
    int valid;
    OMXP1G23KSBackend backend;
    OMXELPA2Source source;
    size_t n_band;
    char manifest_sha256[65];
} OMXP1G23GammaCache;

OMXStatus omx_p1g23_gamma_cache_set(OMXP1G23GammaCache *,
    const OMXP1G23KSDispatchDiagnostics *, const char *, size_t);
OMXStatus omx_p1g23_gamma_cache_check(const OMXP1G23GammaCache *,
    OMXP1G23KSBackend, const OMXELPA2Source *, const char *, size_t);
#endif
