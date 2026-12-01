/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G2_FRESH_HS_KS_MANIFEST_H
#define OMX_P1G2_FRESH_HS_KS_MANIFEST_H

#include "omx_bloch.h"
#include "omx_p1g2_fresh_scf_ks_source.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * In-memory view of a NEW calculation's SHA-attested source manifest.
 * The calling input producer MUST calculate these three SHA-256 digests
 * from the actual new input/SCFOUT/KS files. The validator checks identity,
 * dimensions, k coverage and the raw H/S-to-KS physics numerically; it does
 * not hash files or substitute old SCF/PM/KS/RESPACK data.
 *
 * This contract is supplementary to the existing schema-v2 manifest, not
 * a new on-disk manifest syntax or a change to the parallel KS backend.
 */
typedef struct {
    int contract_version;  /* 1, independent of public schema version 2 */
    const char *fresh_dat_sha256;
    const char *fresh_scfout_sha256;
    const char *fresh_ks_source_sha256;
    size_t n_ao, n_band, n_k;
    double chemical_potential_ha;
} OMXP1G2FreshKSManifest;

typedef struct {
    const OMXP1G2FreshKSManifest *manifest;
    const OMXP1G2FreshSCFSession *session;
    const OMXP1G2FreshKSAtK *ks_at_k;
    size_t n_cwf;
    const OMXP1G2FreshSCFKSOutputs *outputs;
    /*
     * Explicit new preflight tolerances, not substitutes for any C0-C8
     * Gate: max entrywise S difference and relative HC-SCE residual.
     */
    double s_match_tol, relative_residual_tol;
} OMXP1G2FreshHSKSBind;

typedef struct {
    double max_s_difference;
    double max_relative_residual;
    double max_h_hermiticity, max_s_hermiticity;
    size_t k_index, n_band_checked;
    double chemical_potential_ha;
} OMXP1G2FreshHSKSDiagnostics;

/* No published result or diagnostic is modified on rejection. */
OMXStatus omx_p1g2_fresh_hs_ks_bind(
    const OMXP1G2FreshHSKSBind *request,
    OMXP1G2FreshHSKSDiagnostics *diagnostics);

/* Production opt-in: separate raw H/S anti-Hermitian limit (<=1e-8)
 * from the original S identity and residual tolerances. */
OMXStatus omx_p1g2_fresh_hs_ks_bind_separate(
    const OMXP1G2FreshHSKSBind *request,double hermitian_tol,
    OMXP1G2FreshHSKSDiagnostics *diagnostics);

/* Sufficient residual bound, sections 17.10.6 and 20.2.
 * Matrix lower bounds use max absolute real/imaginary entry components.
 * The diagnostic is separate from legacy max_relative_residual.
 * Diagnostics may be returned on rejection; CWF outputs are not published. */
typedef struct {
    long double h_norm_lower, s_norm_lower;
    long double max_design_upper, max_strict_residual;
    size_t worst_design_band0, worst_strict_band0;
    size_t strict_exceed_count, n_band_checked;
    int norm_bound_inconclusive;
} OMXP1G2TransportResidualDiagnostics;

/* Column-major C uses the LP64 complex pair representation. */
OMXStatus omx_ks_design_residuals(const OMXInputComplex *h,const OMXInputComplex *s,
    const void *c,const double *e,size_t n,size_t nb,int column_major,int hermitian,
    double tol,OMXP1G2TransportResidualDiagnostics *out);

OMXStatus omx_p1g2_fresh_hs_ks_bind_transport(
    const OMXP1G2FreshHSKSBind *request,double hermitian_tol,
    OMXP1G2TransportResidualDiagnostics *diagnostics);

#ifdef __cplusplus
}
#endif
#endif
