/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_G_CUTOFF_H
#define OMX_G_CUTOFF_H

#include "omx_input.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Native-k G sphere: |sum_j (k_j+G_j)*b_j|^2 <= Ecut_Ry.
 * b_j are the SCFOUT reciprocal vectors in inverse Bohr, so kinetic energy
 * in Rydbergs is |q|^2. The output order is lexicographic integer G and
 * is NOT the RESPACK/native symmetry/FFT record order (P1-G3).
 *
 * The API rejects invalid geometry, nonfinite k/Ecut, integer overflow and
 * insufficient capacity before writing any output. The selected count is
 * returned on success. The caller owns the output G array.
 */
typedef struct {
    const OMXInputSCFOUT *scf;
    double k_frac[3];
    double ecut_ry;
    OMXGIndex *g;
    size_t capacity;
    size_t *n_g;
} OMXGCutoffRequest;

OMXStatus omx_g_cutoff_native(const OMXGCutoffRequest *request);

/*
 * Visit accepted G vectors in identical lexicographic source-native order
 * without allocating the full G list. The callback may return an error to
 * abort. n_total is written only after a complete successful traversal;
 * callback side effects are never rolled back on failure. No full-k/TR/G
 * canonicalization or file output is performed.
 */
typedef OMXStatus (*OMXGCutoffVisit)(const OMXGIndex *g, void *context);
OMXStatus omx_g_cutoff_native_visit(
    const OMXGCutoffRequest *request, OMXGCutoffVisit visit,
    void *context, size_t *n_total);

#ifdef __cplusplus
}
#endif
#endif
