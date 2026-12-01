/*
 * Copyright (C) 2026 Masahiro Fukuda
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#ifndef OMX_P1G2_FRESH_SCF_KS_SOURCE_H
#define OMX_P1G2_FRESH_SCF_KS_SOURCE_H

#include "omx_p1g2_fresh_window.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Read-only, solver-independent contract for ONE newly generated OpenMX
 * scalar (nonmagnetic, no SOC) SCFOUT and its SAME-SOURCE KS results.
 *
 * The caller MUST first verify input/PAO/SCFOUT source identity, extract
 * Γ KS and all per-k KS from the NEW run (not prior scientific results),
 * verify the AO ordering and Bloch convention, and attest the three SHA
 * strings. These are identity claims, NOT cryptographic hashing by this
 * pure C11 function. Source SCFOUT d_vec[0] is the ONLY origin of μ.
 *
 * Γ/KS backend both carry the identical new-run SCF SHA and a KS-source
 * gauge/band-order SHA, even when individual eigenvector phases differ.
 * The expected k coordinates are the authenticated native source order.
 * The frontend is generic in atoms, AO/bands, CWF and k mesh.
 * Caller owns every input and output buffer for the entire call.
 *
 * This is a per-k bridge; it does NOT run SCF, build H(k)/S(k), solve
 * eigenproblems, audit the actual new-source SHA, or export PW/RESPACK.
 * All arrays are row-major OMXInputComplex in OpenMX AO order.
 */
typedef struct {
    const OMXInputOpenMX *input;
    const OMXInputSCFOUT *fresh_scfout;
    const char *fresh_dat_sha256;
    const char *fresh_scfout_sha256;
    const char *fresh_ks_source_sha256; /* original AO/gauge/band mapping */
    const double (*source_k_frac)[3];  /* native list, n_k entries */
    size_t n_k, k_capacity;
    const double *gamma_energy_ha;    /* ordered nBand, at Γ */
    size_t n_gamma_band, gamma_capacity;
    double gamma_k_frac[3];          /* precisely Γ, not another k */
    const OMXInputComplex *ao_guides; /* from SAME source AO/PAO order */
    size_t guide_capacity;
    double fermi_kbt0_ev, fermi_kbt1_ev, fermi_bound;
} OMXP1G2FreshSCFSession;

typedef struct {
    const char *fresh_scfout_sha256;
    const char *fresh_ks_source_sha256;
    size_t native_k_index, n_ao, n_band;
    double k_frac[3];
    const OMXInputComplex *raw_s, *ks_c;
    size_t raw_s_capacity, ks_capacity;
    const double *energy_ha;
    size_t energy_capacity;
} OMXP1G2FreshKSAtK;

/*
 * Outputs are filled only upon TOTAL success; in particular, old weights,
 * AMN, Q, CWF, Hamiltonian, source-k index, selected window, and diagnostic
 * fields are unchanged on any error. Output buffers must not alias inputs.
 */
typedef struct {
    double *window_weights;
    size_t weights_capacity;
    OMXInputComplex *weighted_amn, *polar_q, *cwf_ao, *h_cwf;
    size_t amn_capacity, q_capacity, cwf_capacity, h_capacity;
    OMXBandWindow *accepted_window;
    size_t *accepted_native_k_index;
    OMXP1G2FreshKSCWFDiagnostics *diagnostics;
} OMXP1G2FreshSCFKSOutputs;

OMXStatus omx_p1g2_fresh_scf_ks_to_cwf(
    const OMXP1G2FreshSCFSession *session,
    const OMXP1G2FreshKSAtK *ks_at_k,
    size_t n_cwf,
    const OMXP1G2FreshSCFKSOutputs *outputs);

#ifdef __cplusplus
}
#endif
#endif
