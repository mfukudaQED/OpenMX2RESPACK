/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_KS_H
#define OMX_KS_H

#include "omx_input.h"
#include "omx_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Scalar, non-SOC P1-G2 reference solver for a supplied dense Hermitian
 * H(k)*C = S(k)*C*E. Matrices are row-major [n_ao][n_ao] and complex128
 * as explicit (real, imag) pairs. All input arrays are borrowed read-only;
 * output arrays are caller-owned, non-aliasing buffers. Lengths are elements.
 *
 * The caller must assemble H/S in the correct OpenMX Bloch convention and
 * provide energy in Ha. No implicit Hermitian repair is permitted: an
 * asymmetric input requires explicit allow_symmetrize=1 and is reported.
 * Tolerances must be chosen by the caller before inspecting outcomes.
 */
typedef struct {
    size_t n_ao;
    const OMXInputComplex *h, *s;
    size_t h_capacity, s_capacity;
    OMXInputComplex *c;             /* [n_ao][n_ao] columns: eigenvectors */
    size_t c_capacity;
    double *energy_ha;             /* Ascending, all n_ao eigenvalues */
    size_t energy_capacity;
    double hermitian_tol;          /* Max absolute matrix discrepancy */
    double jacobi_tol;             /* Off-diagonal relative convergence */
    double residual_tol;           /* Maximum relative raw H/S residual */
    double orth_tol;               /* Maximum |C^dagger S C - I| */
    size_t max_sweeps;
    int allow_symmetrize;
} OMXKSSolve;

typedef struct {
    double raw_h_hermiticity;
    double raw_s_hermiticity;
    double max_relative_residual;
    double max_s_orthogonality;
    size_t sweeps_used;
    int symmetrized;
} OMXKSDiagnostics;

/*
 * Pure C11 Cholesky and complex-Hermitian cyclic Jacobi reference kernel.
 * Returns OMX_E_GEOMETRY for non-Hermitian/indefinite S, OMX_E_RANGE
 * for failed convergence or failed residual/orthonormality checks.
 * No external LAPACK, MPI, OpenMP, SCFOUT assembly, or full-k mapping.
 */
OMXStatus omx_ks_solve(const OMXKSSolve *request,
                       OMXKSDiagnostics *diagnostics);

/*
 * Explicit same-gauge gate for a trusted source KS eigenvector matrix,
 * NOT for AMN alone. Solve and source columns must use the same AO basis,
 * order, units and S metric. This conservative first version rejects any
 * degeneracy (including energies outside the selected CWF window).
 *
 * On verified nondegenerate phase-only correspondence, construct
 * T_for_solved[n,a] = <C_solved_n|S|C_source_n> T_source[n,a]
 * for the requested original-KS-index window. This can be fed to
 * omx_pw_project_tile() without applying source-gauge T directly to the
 * newly diagonalized C. No source eigenvectors => no gauge acceptance.
 */
typedef struct {
    size_t n_ao, n_band, n_cwf;
    OMXBandWindow window;
    const OMXInputComplex *s, *c_solved, *c_source;
    size_t s_capacity, solved_capacity, source_capacity;
    const double *energy_solved_ha, *energy_source_ha;
    size_t solved_energy_capacity, source_energy_capacity;
    const OMXInputComplex *t_source; /* [n_window_band][n_cwf] */
    size_t t_source_capacity;
    OMXInputComplex *t_aligned;      /* [n_window_band][n_cwf] */
    size_t t_aligned_capacity;
    double energy_tol_ha;
    double gauge_tol;
    double degeneracy_tol_ha;
} OMXKSCWFGauge;

OMXStatus omx_ks_align_cwf_phase_gauge(const OMXKSCWFGauge *request,
                                       double *max_overlap_error);

#ifdef __cplusplus
}
#endif
#endif
