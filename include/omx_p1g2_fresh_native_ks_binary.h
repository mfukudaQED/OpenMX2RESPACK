/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G2_FRESH_NATIVE_KS_BINARY_H
#define OMX_P1G2_FRESH_NATIVE_KS_BINARY_H

#include "omx_input.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Read one separately SHA-attested NEW KS backend pair, using its
 * EXISTING on-disk numeric layout, without changing the backend:
 *
 *   evec.bin: band-major / AO-minor, pairs of little-endian float64
 *             (real,imag), n_band * n_ao * 16 bytes
 *   eigen_ha.bin: ascending float64 little-endian, n_band * 8 bytes
 *
 * Output c_ao_band is row-major [n_ao][n_band] (same OpenMX AO order)
 * and energy_ha has n_band entries, exactly as required by the
 * fresh-source H/S -> Poly/Fermi -> CWF API.
 *
 * This is a format/shape/finite preflight, NOT a proof of SHA provenance,
 * eigenvector orthogonality, physical KS gauge, band alignment or the
 * raw H C = S C E residual. The caller must pin both files via actual
 * SHA-256 and check their native k/source metadata before using them.
 * No files are written. All outputs remain unchanged on failure.
 */
typedef struct {
    const char *evec_path;
    const char *eigen_ha_path;
    size_t n_ao, n_band;
    OMXInputComplex *c_ao_band;
    size_t c_capacity;
    double *energy_ha;
    size_t energy_capacity;
} OMXP1G2FreshNativeKSFiles;

OMXStatus omx_p1g2_fresh_native_ks_read(
    const OMXP1G2FreshNativeKSFiles *request,
    char *error, size_t error_capacity);

#ifdef __cplusplus
}
#endif
#endif
