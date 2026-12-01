/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_KS_SUBSPACE_H
#define OMX_KS_SUBSPACE_H

#include "omx_ks.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * P1-G2 section 17.4: source-vs-solved scalar KS subspace alignment.
 * All arrays are caller-owned; capacities are element counts. Matrices are
 * row-major complex128, C=[n_ao][n_band], U=[n_band][n_band].
 * Band IDs are original source KS indices (zero-based), and both sequences
 * must match exactly. No implicit band permutation or missing KS band repair.
 *
 * group_offsets=[n_group+1] partitions ALL ordered bands into contiguous
 * degenerate groups, with offsets[0]=0 and offsets[n_group]=n_band.
 * Group boundaries are checked against BOTH input energy arrays. Adjacent
 * gaps within a group must be <0.9*degeneracy_tol_ha; outside groups must
 * be >1.1*degeneracy_tol_ha. The guard band fails closed.
 *
 * Window rows can be in any explicit source-band order. A degenerate group
 * must be wholly present or wholly absent from the window; partial inclusion
 * is rejected. U = C_solved^dagger S C_source is block diagonal. For all
 * window band rows, T_aligned = U_window T_source.
 *
 * This API verifies algebra and an assumed shared AO basis/S metric, not the
 * native file manifest, source k identity, H*C=S*C*E, or AMN provenance.
 * On failure all output buffers and diagnostics remain unchanged.
 */
typedef struct {
    size_t n_ao, n_band, n_cwf, n_window, n_group;
    const OMXInputComplex *s, *c_solved, *c_source;
    size_t s_capacity, solved_capacity, source_capacity;
    const double *energy_solved_ha, *energy_source_ha;
    size_t solved_energy_capacity, source_energy_capacity;
    const size_t *solved_band_ids0, *source_band_ids0;
    size_t solved_ids_capacity, source_ids_capacity;
    const size_t *group_offsets0;
    size_t group_offsets_capacity;
    const size_t *window_source_band_ids0;
    size_t window_ids_capacity;
    const OMXInputComplex *t_source;
    size_t t_source_capacity;
    OMXInputComplex *block_unitary; /* [n_band][n_band] */
    size_t unitary_capacity;
    OMXInputComplex *t_aligned;    /* [n_window][n_cwf] */
    size_t aligned_capacity;
    double energy_tol_ha, degeneracy_tol_ha, gauge_tol;
} OMXKSSubspaceGauge;

typedef struct {
    double max_s_orthogonality;
    double max_group_unitarity_error;
    double max_intergroup_overlap;
    double max_energy_mismatch_ha;
} OMXKSSubspaceDiagnostics;

/*
 * Infer complete shared source/solved degeneracy blocks without modifying
 * the caller's buffers on failure. Every gap must be <0.9*tol in both
 * spectra or >1.1*tol in both; ambiguous/split gaps are rejected.
 * No native k/source identity or physical window crossing is inferred.
 */
OMXStatus omx_ks_build_shared_groups(
    const double *source_energy_ha, size_t source_capacity,
    const double *solved_energy_ha, size_t solved_capacity,
    size_t n_band, double degeneracy_tol_ha,
    size_t *group_offsets0, size_t offsets_capacity,
    size_t *n_group);

OMXStatus omx_ks_align_cwf_subspace(
    const OMXKSSubspaceGauge *request, OMXKSSubspaceDiagnostics *diagnostics);

#ifdef __cplusplus
}
#endif
#endif
